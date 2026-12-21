#' ---
#' title: "Lesson 42: Thousands of Cells, Few Patients"
#' ---
#'
#' What changes in glioblastoma between the primary tumor and the first
#' recurrence? The CARE study profiled 429,305 nuclei from 59 patients. Nuclei
#' from one tumor are not independent, so the patient is the statistical unit.
#'
#' Cell types are those assigned by the authors of the study. The small files in
#' Data/CARE are derived from the public counts with R/prepare_care.R.

source("R/utils.R")
suppressPackageStartupMessages(load_required_packages(c("dplyr", "ggplot2", "limma", "DESeq2", "Matrix")))
set.seed(42)
ensure_plots_dir()
MIN_NUCLEI <- 100       # malignant nuclei per tumor, for expression analyses
N_FLIP <- 500

# --- 1. Check the design before the analysis ----
samples <- read.csv("Data/CARE/care_samples.csv", check.names = FALSE)
types <- setdiff(names(samples), c("ID", "Patient", "Timepoint", "Stage"))
cat("Nuclei:", sum(samples[types]), " Tumors:", nrow(samples), " Patients:", length(unique(samples$Patient)), "\n")
cat("\n--- Timepoint is not the same as stage ---\n"); print(table(samples$Timepoint, samples$Stage))
first <- samples[samples$Stage == "Primary", ]; second <- samples[samples$Stage == "1st Recurrent", ]
patients <- intersect(first$Patient, second$Patient)
P <- first[match(patients, first$Patient), ]; R <- second[match(patients, second$Patient), ]
cat("Patients with a primary tumor and a first recurrence:", length(patients), "\n")

# --- 2. Cell composition ----
fraction <- function(d) as.matrix(d[types]) / rowSums(d[types])
change <- fraction(R) - fraction(P)
# Wrong: every nucleus counts as an independent observation
naive_p <- function(a, b) sapply(types, function(k) {
  n <- c(sum(a[types]), sum(b[types])); x <- c(sum(a[[k]]), sum(b[[k]]))
  suppressWarnings(prop.test(x, n)$p.value)
})
# Right: one difference per patient
patient_p <- function(d) apply(d, 2, function(v) suppressWarnings(wilcox.test(v)$p.value))
composition <- data.frame(Type = types, Primary = colMeans(fraction(P)), Recurrence = colMeans(fraction(R)),
                          Median_change = apply(change, 2, median), Patients_up = colSums(change > 0),
                          p_nuclei = naive_p(P, R), p_patients = patient_p(change), row.names = NULL)
composition$FDR_patients <- p.adjust(composition$p_patients, "BH")
cat("\n--- Composition, primary versus first recurrence ---\n"); print(composition, digits = 2, row.names = FALSE)
cat("Cell types with p < 0.05: counting nuclei", sum(composition$p_nuclei < 0.05), "of", length(types),
    "; counting patients (FDR < 0.05)", sum(composition$FDR_patients < 0.05), "\n")

# --- 3. Negative control: swap the two tumors at random within patients ----
# There is no systematic difference left, so 5% of tests should have p < 0.05.
flips <- replicate(N_FLIP, {
  s <- runif(length(patients)) < 0.5
  a <- P; b <- R; a[s, types] <- R[s, types]; b[s, types] <- P[s, types]
  c(nuclei = mean(naive_p(a, b) < 0.05), patients = mean(patient_p(change * ifelse(s, -1, 1)) < 0.05))
})
cat("\n--- False positive rate with swapped labels, expected 5% ---\n")
print(round(100 * rowMeans(flips), 1))

# --- 4. Expression in malignant cells ----
# Pseudobulk: add up the counts of all malignant nuclei of a tumor, then compare
# the two tumors of each patient.
pseudobulk <- readRDS("Data/CARE/care_pseudobulk.rds")
enough <- P$Malignant >= MIN_NUCLEI & R$Malignant >= MIN_NUCLEI
pid <- patients[enough]
ids <- c(P$ID[enough], R$ID[enough])
stage <- rep(0:1, each = length(pid))
counts <- pseudobulk$Malignant[, ids]
counts <- counts[rowSums(counts >= 10) >= length(pid) / 2, ]
stopifnot(is_count_matrix(counts))
size <- DESeq2::estimateSizeFactorsForMatrix(counts)
log_cpm <- log2(t((t(counts) + 0.5) / (size * exp(mean(log(colSums(counts)))) + 1)) * 1e6)
n_pat <- length(pid)
log_ratio <- log_cpm[, n_pat + seq_len(n_pat)] - log_cpm[, seq_len(n_pat)]   # recurrence minus primary
# One number per patient and gene. `sign` = -1 swaps the two tumors of a patient.
paired_de <- function(sign = rep(1, n_pat), rows = rownames(counts)) {
  fit <- limma::lmFit(sweep(log_ratio[rows, ], 2, sign, "*"), matrix(1, n_pat, 1, dimnames = list(NULL, "change")))
  fit <- limma::eBayes(fit, trend = rowMeans(log_cpm[rows, ]))
  limma::topTable(fit, coef = "change", number = Inf, sort.by = "none")
}
de <- paired_de()
cat(sprintf("\nMalignant pseudobulk: %d patients, %d genes. FDR < 0.05: %d (%d up, %d down at recurrence)\n", length(pid), nrow(counts),
            sum(de$adj.P.Val < 0.05), sum(de$adj.P.Val < 0.05 & de$logFC > 0), sum(de$adj.P.Val < 0.05 & de$logFC < 0)))
print(head(de[order(de$P.Value), c("logFC", "P.Value", "adj.P.Val")], 8), digits = 2)

# The same question with nuclei as units: 100 nuclei per tumor, 2,000 genes
nuclei <- readRDS("Data/CARE/care_malignant_nuclei.rds")
keep <- nuclei$tumor %in% ids
log_x <- nuclei$counts[, keep] %*% Matrix::Diagonal(x = 1e4 / nuclei$library_size[keep])
log_x@x <- log1p(log_x@x); tumor <- nuclei$tumor[keep]
stopifnot(all(table(tumor) == 100), length(unique(tumor)) == length(ids))
nuclei_p <- function(group) {                      # Welch t-test for every gene
  s <- function(i) { m <- Matrix::rowMeans(log_x[, i]); list(m = m, v = (Matrix::rowMeans(log_x[, i]^2) - m^2) / sum(i)) }
  a <- s(group == 0); b <- s(group == 1)
  2 * pnorm(-abs((b$m - a$m) / sqrt(a$v + b$v)))
}
genes <- intersect(rownames(log_x), rownames(counts))
p_nuc <- nuclei_p(stage[match(tumor, ids)])[genes]
cat(sprintf("\nSame %d genes, FDR < 0.05: counting nuclei %d, counting patients %d\n", length(genes),
            sum(p.adjust(p_nuc, "BH") < 0.05), sum(p.adjust(de[genes, "P.Value"], "BH") < 0.05)))
null_de <- t(replicate(100, {
  s <- runif(n_pat) < 0.5; fake <- ifelse(rep(s, 2), 1 - stage, stage)
  p <- cbind(nuclei = nuclei_p(fake[match(tumor, ids)])[genes], patients = paired_de(ifelse(s, -1, 1), genes)$P.Value)
  c(colMeans(p < 0.05), found = colSums(apply(p, 2, p.adjust, "BH") < 0.05))
}))
cat("\n--- Swapped labels, 100 repeats: share of genes with p < 0.05 (expected 5%), genes at FDR < 0.05 (expected about 0) ---\n")
print(rbind(Mean = colMeans(null_de), Median = apply(null_de, 2, median)), digits = 3)

# --- 5. How much does each tumor differ from the others? ----
# Share of the variance between nuclei that is explained by the tumor of origin
by_tumor <- Matrix::sparse.model.matrix(~ 0 + factor(tumor, ids)) / 100
between <- apply(as.matrix(log_x %*% by_tumor), 1, var); total <- Matrix::rowMeans(log_x^2) - Matrix::rowMeans(log_x)^2
icc <- pmax(0, between - (total - between) / 100) / total
cat(sprintf("\nVariance explained by tumor of origin: median gene %.3f, top 5%% of genes above %.2f\n", median(icc), quantile(icc, 0.95)))
cat(sprintf("With 100 nuclei per tumor, a median gene has the information of %.0f independent nuclei per tumor\n", 100 / (1 + 99 * median(icc))))

# --- 6. Figures ----
long <- do.call(rbind, lapply(types, function(k) data.frame(Type = k, Change = 100 * change[, k])))
long$Type <- factor(long$Type, types[order(composition$Median_change)])
p1 <- ggplot(long, aes(Change, Type)) + geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.35, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  stat_summary(fun = median, geom = "point", color = "firebrick", size = 3) +
  labs(title = "Cell Composition from Primary to First Recurrence", subtitle = sprintf("Each point: one of %d patients. Red: median", length(patients)),
       x = "Change in percentage points", y = NULL) + clinical_theme()
save_plot_both(p1, "Lesson42_Composition_Change", width = 8, height = 5)
fp <- rbind(data.frame(Test = "Cell composition", Unit = c("Nucleus", "Patient"), Rate = rowMeans(flips)),
            data.frame(Test = "Gene expression", Unit = c("Nucleus", "Patient"), Rate = colMeans(null_de)[1:2]))
p2 <- ggplot(fp, aes(Unit, 100 * Rate, fill = Unit)) + geom_col(width = 0.6) + facet_wrap(~ Test) + geom_hline(yintercept = 5, linetype = "dashed") +
  geom_text(aes(label = sprintf("%.0f%%", 100 * Rate)), vjust = -0.4) + scale_fill_manual(values = c(Nucleus = "firebrick", Patient = "steelblue"), guide = "none") +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "False Positives When Nothing Differs", subtitle = "Primary and recurrent tumors swapped at random. Dashed: the expected 5%",
       x = "Statistical unit", y = "Tests with p < 0.05 (%)") + clinical_theme()
save_plot_both(p2, "Lesson42_False_Positives", width = 8, height = 4.5)

# --- Exercises ----
# 1. Use T1 and T2 instead of the recorded stage. Which patients are mislabeled, and what changes?
# 2. Repeat section 4 for macrophages (`pseudobulk$TAM`).
# 3. Express the oligodendrocyte fraction as a share of the non-malignant cells only. Does the conclusion hold?
