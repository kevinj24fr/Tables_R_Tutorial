# ===============================================================
# LESSON 27: SCORING SAMPLES FOR KNOWN GENE SIGNATURES (ssGSEA)
# ===============================================================
#
# OBJECTIVE:
# To learn how to score individual patient samples against established
# gene signatures using single-sample Gene Set Enrichment Analysis (ssGSEA).
# This is fundamental for translating published molecular findings to your data.
#
# WHY THIS MATTERS:
# Published studies define gene signatures (e.g., "inflammatory response",
# "cell cycle", "mesenchymal GBM subtype"). Rather than re-discovering these,
# you can score YOUR patients against these established signatures and ask:
# - Which patients have high inflammatory activity?
# - Does signature X predict survival in my cohort?
# - Do my treatment groups differ in pathway activity?
#
# This is the bridge between discovery science and clinical application.
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("GSVA", "GSEABase", "msigdbr", "survival", "survminer", "ggplot2", "dplyr", "pheatmap"))

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
clinical_data <- impute_clinical_data(raw_clinical)
rnaseq_data <- load_rnaseq_data("Data/CGGA.mRNAseq_325.RSEM.20200506.txt")
combined <- integrate_data(clinical_data, rnaseq_data)

expr_matrix <- combined$log_expr
clinical_df <- combined$clinical

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 27: Scoring Samples for Known Gene Signatures\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: OBTAIN GENE SETS FROM MSigDB
# ===============================================================
# MSigDB (Molecular Signatures Database) is the standard repository
# for curated gene sets. We'll use the Hallmark collection - 50 well-
# defined biological states and processes.

cat("--- SECTION 1: Loading Hallmark Gene Sets from MSigDB ---\n\n")

# Get human Hallmark gene sets
hallmark_sets <- msigdbr(species = "Homo sapiens", collection = "H")

# Convert to list format required by GSVA
hallmark_list <- split(hallmark_sets$gene_symbol, hallmark_sets$gs_name)

cat("Loaded", length(hallmark_list), "Hallmark gene sets\n")
cat("Examples:\n")
print(head(names(hallmark_list), 10))

# Check gene overlap with our expression data
genes_in_data <- rownames(expr_matrix)
coverage <- sapply(hallmark_list, function(gs) {
  sum(gs %in% genes_in_data) / length(gs)
})
cat("\nGene set coverage in our data (median):", round(median(coverage) * 100, 1), "%\n")

# ===============================================================
# SECTION 2: RUN ssGSEA
# ===============================================================
# ssGSEA computes an enrichment score for each gene set in each sample.
# Unlike standard GSEA (which compares groups), ssGSEA gives you a
# per-patient score - essential for clinical applications.

cat("\n--- SECTION 2: Running ssGSEA ---\n")
cat("(This may take 1-2 minutes...)\n\n")

# Run ssGSEA
# Note: GSVA package now uses parameter objects
ssgsea_param <- ssgseaParam(
  exprData = expr_matrix,
  geneSets = hallmark_list
)
ssgsea_scores <- gsva(ssgsea_param, verbose = FALSE)

cat("ssGSEA complete.\n")
cat("Result dimensions:", nrow(ssgsea_scores), "signatures x", ncol(ssgsea_scores), "samples\n")

# ===============================================================
# SECTION 3: EXPLORE SIGNATURE SCORES
# ===============================================================
cat("\n--- SECTION 3: Exploring Signature Distributions ---\n\n")

# Convert to data frame for analysis
scores_df <- as.data.frame(t(ssgsea_scores))
scores_df$Patient_ID <- rownames(scores_df)

# Merge with clinical data
analysis_df <- merge(clinical_df, scores_df, by = "Patient_ID")

# Look at a few key signatures
key_signatures <- c(
  "HALLMARK_HYPOXIA",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
)

cat("Summary of key signature scores:\n\n")
for (sig in key_signatures) {
  if (sig %in% names(analysis_df)) {
    cat(gsub("HALLMARK_", "", sig), ":\n")
    cat("  Mean:", round(mean(analysis_df[[sig]], na.rm = TRUE), 3),
        " SD:", round(sd(analysis_df[[sig]], na.rm = TRUE), 3),
        " Range:", round(min(analysis_df[[sig]], na.rm = TRUE), 3), "to",
        round(max(analysis_df[[sig]], na.rm = TRUE), 3), "\n")
  }
}

# ===============================================================
# SECTION 4: SIGNATURE DIFFERENCES BY CLINICAL GROUPS
# ===============================================================
cat("\n--- SECTION 4: Signature Differences by IDH Status ---\n\n")

# Compare signature scores between IDH-mutant and IDH-wildtype
if ("IDH_mutation_status" %in% names(analysis_df)) {

  idh_comparison <- data.frame(
    Signature = character(),
    IDH_Mutant_Mean = numeric(),
    IDH_WT_Mean = numeric(),
    P_value = numeric(),
    stringsAsFactors = FALSE
  )

  for (sig in names(hallmark_list)) {
    if (sig %in% names(analysis_df)) {
      mut <- analysis_df[[sig]][analysis_df$IDH_mutation_status == "Mutant"]
      wt <- analysis_df[[sig]][analysis_df$IDH_mutation_status == "Wildtype"]

      if (length(mut) > 5 && length(wt) > 5) {
        test <- wilcox.test(mut, wt)
        idh_comparison <- rbind(idh_comparison, data.frame(
          Signature = gsub("HALLMARK_", "", sig),
          IDH_Mutant_Mean = mean(mut, na.rm = TRUE),
          IDH_WT_Mean = mean(wt, na.rm = TRUE),
          P_value = test$p.value
        ))
      }
    }
  }

  # Adjust for multiple testing
  idh_comparison$P_adj <- p.adjust(idh_comparison$P_value, method = "BH")
  idh_comparison <- idh_comparison[order(idh_comparison$P_adj), ]

  cat("Top 10 signatures differing by IDH status:\n\n")
  print(head(idh_comparison, 10), row.names = FALSE)

  # Plot top differentially active signature
  top_sig_name <- paste0("HALLMARK_", idh_comparison$Signature[1])

  p_box <- ggplot(analysis_df, aes(x = IDH_mutation_status, y = .data[[top_sig_name]], fill = IDH_mutation_status)) +
    geom_boxplot(alpha = 0.7) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
    theme_minimal() +
    labs(
      title = paste("Top Differentially Active Signature:", idh_comparison$Signature[1]),
      subtitle = paste("FDR-adjusted p =", format(idh_comparison$P_adj[1], digits = 3)),
      x = "IDH Status",
      y = "ssGSEA Enrichment Score"
    ) +
    theme(legend.position = "none")

  print(p_box)
  save_plot_both(p_box, "Lesson27_Signature_by_IDH")
}

# ===============================================================
# SECTION 5: SIGNATURE AS PROGNOSTIC BIOMARKER
# ===============================================================
cat("\n--- SECTION 5: Testing Signatures as Prognostic Biomarkers ---\n\n")

# Screen all signatures for survival association
surv_results <- data.frame(
  Signature = character(),
  HR = numeric(),
  HR_lower = numeric(),
  HR_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

surv_obj <- Surv(time = analysis_df$OS, event = analysis_df$Censor)

for (sig in names(hallmark_list)) {
  if (sig %in% names(analysis_df)) {
    # Standardize the score for interpretable HR
    analysis_df$sig_scaled <- scale(analysis_df[[sig]])[, 1]

    fit <- tryCatch({
      coxph(surv_obj ~ sig_scaled, data = analysis_df)
    }, error = function(e) NULL)

    if (!is.null(fit)) {
      s <- summary(fit)
      surv_results <- rbind(surv_results, data.frame(
        Signature = gsub("HALLMARK_", "", sig),
        HR = s$conf.int[1, 1],
        HR_lower = s$conf.int[1, 3],
        HR_upper = s$conf.int[1, 4],
        P_value = s$coefficients[1, 5]
      ))
    }
  }
}

surv_results$P_adj <- p.adjust(surv_results$P_value, method = "BH")
surv_results <- surv_results[order(surv_results$P_adj), ]

cat("Top 10 prognostic signatures (HR per 1 SD increase):\n\n")
print(head(surv_results, 10), row.names = FALSE)

# KM plot for top prognostic signature
top_prog_sig <- paste0("HALLMARK_", surv_results$Signature[1])
analysis_df$top_sig_group <- ifelse(
  analysis_df[[top_prog_sig]] > median(analysis_df[[top_prog_sig]], na.rm = TRUE),
  "High", "Low"
)
analysis_df$top_sig_group <- factor(analysis_df$top_sig_group, levels = c("Low", "High"))

fit_km <- survfit(Surv(OS, Censor) ~ top_sig_group, data = analysis_df)

p_km <- ggsurvplot(
  fit_km,
  data = analysis_df,
  pval = TRUE,
  risk.table = TRUE,
  legend.title = surv_results$Signature[1],
  legend.labs = c("Low Score", "High Score"),
  palette = c("forestgreen", "firebrick"),
  title = paste("Survival by", surv_results$Signature[1], "Signature"),
  xlab = "Time (days)"
)

print(p_km)
ensure_plots_dir()
pdf("plots/Lesson27_Signature_Survival.pdf", width = 9, height = 7)
print(p_km)
dev.off()

# ===============================================================
# SECTION 6: SIGNATURE CORRELATION HEATMAP
# ===============================================================
cat("\n--- SECTION 6: Signature Correlation Structure ---\n\n")

# Compute correlation between all signatures
sig_cors <- cor(scores_df[, names(hallmark_list)], use = "pairwise.complete.obs")

# Heatmap of signature correlations
p_heat <- pheatmap(
  sig_cors,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  breaks = seq(-1, 1, length.out = 101),
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Correlation Between Hallmark Signatures",
  silent = TRUE
)

save_plot_both(p_heat, "Lesson27_Signature_Correlations", width = 10, height = 10)

cat("Heatmap saved. Note: Signatures cluster into biological themes.\n")
cat("Correlated signatures often represent related biological processes.\n")

# ===============================================================
# SECTION 7: SUMMARY
# ===============================================================
cat("\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 27 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. ssGSEA converts expression data into pathway activity scores\n")
cat("   - Each patient gets a score for each gene set\n")
cat("   - These scores are comparable across patients\n\n")
cat("2. Signature scores can be used like any other clinical variable:\n")
cat("   - Compare between groups (IDH, Grade, etc.)\n")
cat("   - Test as prognostic biomarkers\n")
cat("   - Include in multivariable models\n\n")
cat("3. The Hallmark collection provides well-defined biological processes\n")
cat("   - 50 signatures covering key cancer hallmarks\n")
cat("   - Reduces 20,000 genes to interpretable biology\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Published gene signatures can be applied to YOUR patients\n")
cat("- Enables comparison with other studies using same signatures\n")
cat("- Foundation for personalized pathway-based treatment decisions\n\n")

# Save scores for use in later lessons
save(ssgsea_scores, analysis_df, file = "Data/Lesson27_ssGSEA_scores.RData")
cat("Signature scores saved to Data/Lesson27_ssGSEA_scores.RData\n")
