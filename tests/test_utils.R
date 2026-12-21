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
