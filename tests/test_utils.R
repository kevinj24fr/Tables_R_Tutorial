# Run from the project root: Rscript tests/test_utils.R
library(testthat)
suppressMessages(library(dplyr))
source("R/utils.R")

raw <- suppressWarnings(load_clinical_data("Data/ClinicalData.xlsx"))
imputed <- suppressMessages(impute_clinical_list(raw, m = 2))

test_that("survival outcomes are never imputed", {
  observed <- raw[!is.na(raw$OS) & !is.na(raw$Censor), ]
  for (d in imputed) {
    expect_equal(d$Patient_ID, observed$CGGA_ID)
    expect_equal(d$OS, observed$OS)
    expect_equal(d$Censor, observed$Censor)
  }
})

test_that("covariates are complete after imputation and observed values are kept", {
  d <- imputed[[1]]
  expect_false(anyNA(d))
  src <- raw[match(d$Patient_ID, raw$CGGA_ID), ]
  for (v in c("Grade", "IDH_mutation_status", "MGMTp_methylation_status", "Chemo_status")) {
    seen <- !is.na(src[[v]])
    expect_equal(as.character(d[[v]][seen]), as.character(src[[v]][seen]))
  }
})

test_that("glioma type follows the IDH and 1p/19q rules", {
  type <- classify_glioma(c("Wildtype", "Mutant", "Mutant", "Mutant", NA),
                          c("Non-codel", "Codel", "Non-codel", NA, "Codel"))
  expect_equal(as.character(type),
               c("IDH-wildtype", "Oligodendroglioma", "Astrocytoma, IDH-mutant", NA, NA))
})

test_that("c_index gives a good risk score a value above 0.5", {
  expect_equal(c_index(1:10, rep(1, 10), 10:1), 1)
  expect_equal(c_index(1:10, rep(1, 10), 1:10), 0)
})

test_that("normalized expression is not mistaken for counts", {
  expect_true(is_count_matrix(matrix(0:5, 2)))
  expect_false(is_count_matrix(matrix(c(0.5, 1, 2, 3), 2)))
})

test_that("clinical and expression data are aligned", {
  rna <- load_rnaseq_data("Data/CGGA.mRNAseq_325.RSEM.20200506.txt")
  expect_false(is_count_matrix(rna))
  combined <- integrate_data(imputed[[1]], rna)
  expect_equal(combined$clinical$Patient_ID, colnames(combined$log_expr))
  gene <- rownames(combined$log_expr)[1]
  expect_equal(unname(combined$log_expr[gene, ]),
               unname(log2(unlist(rna[gene, colnames(combined$log_expr)]) + 1)))
})

test_that("cox_table reports each coefficient under its own name", {
  fit <- survival::coxph(survival::Surv(OS, Censor) ~ Grade, data = imputed[[1]])
  tab <- cox_table(fit)
  expect_equal(tab$Term, c("GradeWHO III", "GradeWHO IV"))
  expect_equal(tab$HR, unname(exp(coef(fit))))
})

test_that("cox_score_test matches coxph", {
  set.seed(1)
  z <- matrix(rnorm(600), 100, dimnames = list(NULL, letters[1:6]))
  time <- ceiling(rexp(100) * 10); event <- rbinom(100, 1, 0.7)   # with ties
  s <- cox_score_test(z, time, event)
  for (g in 1:6) {
    fit <- survival::coxph(survival::Surv(time, event) ~ z[, g], ties = "breslow")
    expect_equal(unname(s[g]^2), unname(fit$score), tolerance = 1e-6)
    expect_equal(sign(unname(s[g])), sign(unname(coef(fit))))
  }
})

test_that("ridge_cox matches the ridge penalty in coxph, also for large gene sets", {
  set.seed(2)
  for (p in c(1, 5, 150)) {
    z <- matrix(rnorm(200 * p), 200)
    time <- ceiling(20 * rexp(200, exp(z[, 1] * 0.5))); event <- rbinom(200, 1, 0.8)   # with ties
    b <- ridge_cox(z, time, event, prior_sd = 0.25)
    ref <- survival::coxph(survival::Surv(time, event) ~ survival::ridge(z, theta = 16, scale = FALSE),
                           ties = "breslow", control = survival::coxph.control(eps = 1e-11, iter.max = 100))
    expect_equal(b, unname(coef(ref)), tolerance = 1e-4)
    expect_true(any(b != 0))
  }
})

test_that("CARE files are complete and use the stage recorded in GEO", {
  s <- read.csv("Data/CARE/care_samples.csv", check.names = FALSE)
  expect_equal(c(nrow(s), length(unique(s$Patient))), c(121, 59))
  expect_equal(sum(s[-(1:4)]), 429305)
  expect_equal(sum(s$Malignant), 246408)
  expect_equal(sum(s$Timepoint == "T1" & s$Stage != "Primary"), 3)
  pb <- readRDS("Data/CARE/care_pseudobulk.rds")
  expect_true(is_count_matrix(pb$Malignant))
  expect_equal(colnames(pb$Malignant), s$ID)
})
