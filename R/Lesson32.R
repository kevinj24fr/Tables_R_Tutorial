# ===============================================================
# LESSON 32: CELL TYPE DECONVOLUTION FROM BULK RNA-SEQ
# ===============================================================
#
# OBJECTIVE:
# To learn how to estimate the cellular composition of tumor samples
# from bulk RNA-seq data using computational deconvolution.
#
# WHY THIS MATTERS:
# Bulk RNA-seq measures the average expression across ALL cells in a sample.
# But tumors are heterogeneous mixtures of:
# - Cancer cells (various subtypes)
# - Immune cells (T cells, macrophages, etc.)
# - Stromal cells (fibroblasts, endothelial cells)
#
# Deconvolution estimates the PROPORTIONS of each cell type, enabling:
# - Immune infiltration analysis (hot vs cold tumors)
# - Stromal contamination assessment
# - Prognostic stratification by microenvironment
# - Understanding treatment response
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "survminer", "ggplot2", "dplyr", "pheatmap", "corrplot"))

# For deconvolution, we'll use the MCPcounter method
# It's robust and doesn't require a reference matrix
if (!require("MCPcounter", quietly = TRUE)) {
  if (!require("devtools", quietly = TRUE)) install.packages("devtools")
  devtools::install_github("ebecht/MCPcounter", ref = "master",
                           subdir = "Source", quiet = TRUE)
}
library(MCPcounter)

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
clinical_data <- impute_clinical_data(raw_clinical)
rnaseq_data <- load_rnaseq_data("Data/CGGA.mRNAseq_325.RSEM.20200506.txt")
combined <- integrate_data(clinical_data, rnaseq_data)

# MCPcounter expects log-scale normalized expression
log_expr <- combined$log_expr

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 32: Cell Type Deconvolution from Bulk RNA-seq\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: THE DECONVOLUTION CONCEPT
# ===============================================================
cat("--- SECTION 1: Understanding Deconvolution ---\n\n")

cat("The problem:\n")
cat("- Bulk RNA-seq measures total RNA from a tissue sample\n")
cat("- The signal is a MIXTURE of all cell types present\n")
cat("- A 'highly expressed' gene might be:\n")
cat("  - Truly upregulated in tumor cells, OR\n")
cat("  - Normal expression but from abundant immune cells\n\n")

cat("The solution - deconvolution:\n")
cat("- Use cell-type-specific gene signatures\n")
cat("- Estimate what proportion of each cell type is present\n")
cat("- Enables 'virtual flow cytometry' from RNA-seq\n\n")

cat("MCPcounter estimates abundance scores for:\n")
cat("- T cells, CD8 T cells, Cytotoxic lymphocytes\n")
cat("- B lineage, NK cells\n")
cat("- Monocytic lineage\n")
cat("- Myeloid dendritic cells\n")
cat("- Neutrophils\n")
cat("- Endothelial cells, Fibroblasts\n\n")

# ===============================================================
# SECTION 2: RUN DECONVOLUTION
# ===============================================================
cat("--- SECTION 2: Running MCPcounter Deconvolution ---\n\n")

# Run MCPcounter
# The function expects genes as rows and samples as columns
mcp_results <- MCPcounter.estimate(
  log_expr,
  featuresType = "HUGO_symbols"
)

cat("Deconvolution complete.\n")
cat("Estimated", nrow(mcp_results), "cell populations across", ncol(mcp_results), "samples\n\n")

# Convert to data frame for analysis
mcp_df <- as.data.frame(t(mcp_results))
mcp_df$Patient_ID <- rownames(mcp_df)

# Merge with clinical data
analysis_df <- merge(combined$clinical, mcp_df, by = "Patient_ID")
# "T cells" becomes "T.cells", matching make.names() in the loops below.
# Without this, every cell type with a space in its name is silently skipped.
names(analysis_df) <- make.names(names(analysis_df))
stopifnot(all(make.names(rownames(mcp_results)) %in% names(analysis_df)))

cat("Cell populations estimated:\n")
print(rownames(mcp_results))
cat("\n")

# ===============================================================
# SECTION 3: EXPLORE CELL TYPE DISTRIBUTIONS
# ===============================================================
cat("--- SECTION 3: Cell Type Abundance Distributions ---\n\n")

# Summary statistics
cell_types <- rownames(mcp_results)

cat("Summary of cell type abundance scores:\n\n")
summary_stats <- data.frame(
  Cell_Type = cell_types,
  Mean = round(rowMeans(mcp_results), 2),
  SD = round(apply(mcp_results, 1, sd), 2),
  Min = round(apply(mcp_results, 1, min), 2),
  Max = round(apply(mcp_results, 1, max), 2)
)
print(summary_stats, row.names = FALSE)

# Heatmap of cell type abundances
# Subset to show variation
scaled_mcp <- t(scale(t(mcp_results)))

p_heat <- pheatmap(
  scaled_mcp,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "Cell Type Abundance Across Samples (Z-scored)",
  silent = TRUE
)

save_plot_both(p_heat, "Lesson32_Cell_Type_Heatmap", width = 10, height = 6)
cat("\nHeatmap saved.\n\n")

# ===============================================================
# SECTION 4: CELL TYPES BY CLINICAL GROUPS
# ===============================================================
cat("--- SECTION 4: Cell Types by Clinical Features ---\n\n")

# Compare cell types by IDH status
cat("Cell type differences by IDH status:\n\n")

idh_results <- data.frame(
  Cell_Type = character(),
  IDH_Mutant_Mean = numeric(),
  IDH_WT_Mean = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for (ct in cell_types) {
  clean_ct <- make.names(ct)
  if (clean_ct %in% names(analysis_df)) {
    mut <- analysis_df[[clean_ct]][analysis_df$IDH_mutation_status == "Mutant"]
    wt <- analysis_df[[clean_ct]][analysis_df$IDH_mutation_status == "Wildtype"]

    test <- wilcox.test(mut, wt)
    idh_results <- rbind(idh_results, data.frame(
      Cell_Type = ct,
      IDH_Mutant_Mean = round(mean(mut, na.rm = TRUE), 2),
      IDH_WT_Mean = round(mean(wt, na.rm = TRUE), 2),
      P_value = test$p.value
    ))
  }
}

idh_results$P_adj <- p.adjust(idh_results$P_value, method = "BH")
idh_results <- idh_results[order(idh_results$P_adj), ]

print(idh_results, row.names = FALSE)

sig_ct <- idh_results[idh_results$P_adj < 0.05, ]
cat("\nHigher in IDH-wildtype (FDR < 0.05):",
    paste(sig_ct$Cell_Type[sig_ct$IDH_WT_Mean > sig_ct$IDH_Mutant_Mean], collapse = ", "), "\n")
cat("Higher in IDH-mutant (FDR < 0.05):",
    paste(sig_ct$Cell_Type[sig_ct$IDH_WT_Mean < sig_ct$IDH_Mutant_Mean], collapse = ", "), "\n")
cat("These are marker-gene scores. They are not cell counts.\n\n")

# Box plot of top differential cell type
top_ct <- make.names(idh_results$Cell_Type[1])
if (top_ct %in% names(analysis_df)) {
  p_box <- ggplot(analysis_df, aes(x = IDH_mutation_status, y = .data[[top_ct]], fill = IDH_mutation_status)) +
    geom_boxplot(alpha = 0.7) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
    theme_minimal() +
    labs(
      title = paste(idh_results$Cell_Type[1], "by IDH Status"),
      subtitle = paste("FDR-adjusted p =", format(idh_results$P_adj[1], digits = 3)),
      x = "IDH Status",
      y = "MCPcounter Score"
    ) +
    theme(legend.position = "none")

  print(p_box)
  save_plot_both(p_box, "Lesson32_Top_Cell_Type_by_IDH")
}

# ===============================================================
# SECTION 5: CELL TYPES AS PROGNOSTIC BIOMARKERS
# ===============================================================
cat("--- SECTION 5: Cell Types and Survival ---\n\n")

# Test each cell type for survival association
surv_results <- data.frame(
  Cell_Type = character(),
  HR = numeric(),
  HR_lower = numeric(),
  HR_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

surv_obj <- Surv(time = analysis_df$OS, event = analysis_df$Censor)

for (ct in cell_types) {
  clean_ct <- make.names(ct)
  if (clean_ct %in% names(analysis_df)) {
    # Standardize for interpretable HR
    analysis_df$ct_scaled <- scale(analysis_df[[clean_ct]])[, 1]

    fit <- tryCatch({
      coxph(surv_obj ~ ct_scaled, data = analysis_df)
    }, error = function(e) NULL)

    if (!is.null(fit)) {
      s <- summary(fit)
      surv_results <- rbind(surv_results, data.frame(
        Cell_Type = ct,
        HR = round(s$conf.int[1, 1], 2),
        HR_lower = round(s$conf.int[1, 3], 2),
        HR_upper = round(s$conf.int[1, 4], 2),
        P_value = s$coefficients[1, 5]
      ))
    }
  }
}

surv_results$P_adj <- p.adjust(surv_results$P_value, method = "BH")
surv_results <- surv_results[order(surv_results$P_adj), ]

cat("Cell types associated with survival (HR per 1 SD increase):\n\n")
print(surv_results, row.names = FALSE)

# KM plot for top prognostic cell type
top_prog_ct <- make.names(surv_results$Cell_Type[1])
if (top_prog_ct %in% names(analysis_df)) {
  median_val <- median(analysis_df[[top_prog_ct]], na.rm = TRUE)
  analysis_df$ct_group <- factor(
    ifelse(analysis_df[[top_prog_ct]] > median_val, "High", "Low"),
    levels = c("Low", "High")
  )

  fit_km <- survfit(Surv(OS, Censor) ~ ct_group, data = analysis_df)

  p_km <- ggsurvplot(
    fit_km,
    data = analysis_df,
    pval = TRUE,
    risk.table = TRUE,
    legend.title = surv_results$Cell_Type[1],
    legend.labs = c("Low", "High"),
    palette = c("forestgreen", "firebrick"),
    title = paste("Survival by", surv_results$Cell_Type[1], "Infiltration"),
    xlab = "Time (days)"
  )

  print(p_km)
  ensure_plots_dir()
  pdf("plots/Lesson32_Cell_Type_Survival.pdf", width = 9, height = 7)
  print(p_km)
  dev.off()
}

# ===============================================================
# SECTION 6: IMMUNE SCORE CORRELATION
# ===============================================================
cat("\n--- SECTION 6: Cell Type Correlations ---\n\n")

# Correlation between cell types
ct_cors <- cor(mcp_df[, cell_types], use = "pairwise.complete.obs")

# Plot correlation matrix
pdf("plots/Lesson32_Cell_Type_Correlations.pdf", width = 8, height = 8)
corrplot(ct_cors, method = "color", type = "upper",
         addCoef.col = "black", number.cex = 0.6,
         tl.col = "black", tl.srt = 45,
         title = "Cell Type Correlation Matrix",
         mar = c(0, 0, 2, 0))
dev.off()

cat("Correlation matrix saved.\n")
cat("Highly correlated cell types suggest shared biology or co-infiltration.\n\n")

# ===============================================================
# SECTION 7: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 32 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. Bulk RNA-seq is a mixture of cell types\n")
cat("   - Expression reflects tumor + immune + stromal cells\n")
cat("   - Deconvolution 'unmixes' the signal\n\n")

cat("2. MCPcounter scores cell populations from marker genes\n")
cat("   - Uses marker gene signatures\n")
cat("   - No reference matrix required\n")
cat("   - Compare a score across samples, not across cell types\n\n")

cat("3. Cell composition varies by tumor type\n")
cat("   - See the IDH comparison table above\n")
cat("   - This reflects biological differences in tumor-immune interaction\n\n")

cat("4. Cell types can be prognostic\n")
cat("   - Certain immune populations predict survival\n")
cat("   - These are associations, not evidence of treatment response\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Describe the microenvironment of a bulk cohort\n")
cat("- Check whether a gene signature reflects cell composition\n")
cat("- Generate hypotheses about tumor-immune interactions\n")
cat("- Complement single-cell data with larger bulk cohorts\n\n")

# Save deconvolution results
save(mcp_results, analysis_df, file = "Data/Lesson32_deconvolution.RData")
cat("Deconvolution results saved to Data/Lesson32_deconvolution.RData\n")
