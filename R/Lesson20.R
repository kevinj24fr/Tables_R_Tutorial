# ===============================================================
# LESSON 20: DISCOVERING NOVEL PROGNOSTIC GENES
# ===============================================================
#
# OBJECTIVE:
# To move from broad, exploratory analysis to specific gene discovery.
# This lesson will perform two key analyses:
# 1. Differential Expression: To find genes that characterize the
#    fundamental molecular subtypes (IDH-mutant vs. wildtype).
# 2. Genome-Wide Survival Analysis: To find novel genes whose
#    expression levels are associated with patient survival.
# ===============================================================

# SECTION 0: SETUP ---------------------------------------------
source("R/utils.R")
# We add `survminer` for plotting and `progress` for long loops.
load_required_packages(c("dplyr", "ggplot2", "readxl", "limma", "DESeq2", "survival", "survminer", "progress"))
cat("--- LESSON 20: Discovering Novel Prognostic Genes ---\n")

# ===============================================================
# SECTION 1: LOAD AND PREPARE DATA ------------------------------
# We repeat the data loading and integration from Lesson 19.
# ===============================================================
raw_clinical_data <- load_clinical_data(file.path("Data", "ClinicalData.xlsx"))
clinical_data <- impute_clinical_data(raw_clinical_data) # Use imputed data
rnaseq_data <- load_rnaseq_data(file.path("Data", "CGGA.mRNAseq_325.RSEM.20200506.txt"))
combined_data <- integrate_data(clinical_data, rnaseq_data)

clinical_df <- combined_data$clinical
log_expr <- combined_data$log_expr

# Know what you are measuring BEFORE choosing a test. DESeq2 and edgeR model
# read counts (whole numbers). This file holds normalized values instead.
cat("Is this matrix made of read counts?", is_count_matrix(combined_data$expr), "\n")

cat("--- Clinical and RNA-seq data successfully integrated. ---\n")

# ===============================================================
# SECTION 2: DIFFERENTIAL EXPRESSION ANALYSIS (IDH STATUS) ----
# ===============================================================
cat("--- Performing Differential Expression Analysis (IDH status)... ---\n")

# These are normalized expression values, so we use limma-trend on the log2
# scale. Positive logFC = higher in IDH-wildtype.
res_df <- de_idh_limma(log_expr, clinical_df)

# --- Volcano Plot ---
# This plot shows the statistical significance (p-value) vs. the
# magnitude of change (log2 fold change) for every gene.
res_df$significant <- ifelse(res_df$adj.P.Val < 0.01 & abs(res_df$logFC) > 2, "Yes", "No")
p_volcano <- ggplot(res_df, aes(x = logFC, y = -log10(P.Value), color = significant)) +
  geom_point(alpha = 0.4, size = 1.5) +
  scale_color_manual(values = c("grey", "red")) +
  theme_minimal() +
  labs(title = "Volcano Plot: IDH-Wildtype vs. IDH-Mutant",
       x = "Log2 Fold Change", y = "-log10(p-value)")
print(p_volcano)
save_plot_both(p_volcano, "Lesson20_Volcano_Plot_IDH")

# ===============================================================
# SECTION 2B: REPLICATION WITH DESEQ2 ON REAL READ COUNTS -------
# The independent CGGA mRNAseq_693 cohort is available as read counts, so here
# DESeq2 is the right tool. A gene that changes in the same direction in a
# second cohort is far more convincing than a small p-value in one cohort.
# This section takes a few minutes and is skipped if the files are missing.
# ===============================================================
counts_path <- file.path("Data", "Validation_Cohort", "CGGA.mRNAseq_693.Read_Counts-genes.20220620.txt")
clin_path <- file.path("Data", "Validation_Cohort", "CGGA.mRNAseq_693_clinical.20200506.txt")

if (file.exists(counts_path) && file.exists(clin_path)) {
  counts <- as.matrix(read.delim(counts_path, row.names = 1, check.names = FALSE))
  stopifnot(is_count_matrix(counts))

  val_clin <- read.delim(clin_path, check.names = FALSE)
  val_clin <- val_clin[val_clin$IDH_mutation_status %in% c("Mutant", "Wildtype"), ]
  ids <- intersect(val_clin$CGGA_ID, colnames(counts))
  val_clin <- val_clin[match(ids, val_clin$CGGA_ID), ]
  counts <- counts[, ids]
  counts <- counts[rowSums(counts >= 10) >= 0.1 * ncol(counts), ]
  storage.mode(counts) <- "integer"

  dds <- DESeqDataSetFromMatrix(
    counts, data.frame(IDH = factor(val_clin$IDH_mutation_status)), design = ~ IDH
  )
  dds <- DESeq(dds, quiet = TRUE)
  val_res <- as.data.frame(results(dds, contrast = c("IDH", "Wildtype", "Mutant")))

  # Do the discoveries from the 325 cohort replicate in the 693 cohort?
  hits <- rownames(res_df)[res_df$significant == "Yes"]
  tested <- intersect(hits, rownames(val_res))
  replicated <- !is.na(val_res[tested, "padj"]) & val_res[tested, "padj"] < 0.05 &
    sign(val_res[tested, "log2FoldChange"]) == sign(res_df[tested, "logFC"])
  cat("Discovery hits (325 cohort, limma):", length(hits), "\n")
  cat("Also measured in the 693 cohort:", length(tested), "\n")
  cat("Replicated (same direction, FDR < 0.05, DESeq2):", sum(replicated), "\n")

  shared <- intersect(rownames(res_df), rownames(val_res))
  rep_df <- data.frame(discovery = res_df[shared, "logFC"],
                       replication = val_res[shared, "log2FoldChange"])
  p_rep <- ggplot(rep_df, aes(x = discovery, y = replication)) +
    geom_point(alpha = 0.2, size = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    theme_minimal() +
    labs(title = "IDH-Wildtype vs. IDH-Mutant: Two Independent Cohorts",
         x = "Log2 fold change, CGGA 325 (limma)",
         y = "Log2 fold change, CGGA 693 (DESeq2)")
  save_plot_both(p_rep, "Lesson20_Replication_693")
} else {
  cat("Validation cohort not found: skipping the DESeq2 replication (see Data/README.md).\n")
}
cat("--- Volcano plot saved to 'plots' directory. ---\n")

# ===============================================================
# SECTION 3: GENOME-WIDE UNIVARIABLE SURVIVAL ANALYSIS ----------
# This is a computationally intensive step where we fit a Cox model
# for each gene to find genes associated with survival.
# ===============================================================
cat("--- Performing genome-wide survival analysis... (This may take a few minutes) ---\n")
# Only patients with an observed survival outcome are included.
surv_obj <- Surv(time = clinical_df$OS, event = clinical_df$Censor)

# Initialize a data frame to store results.
survival_results <- data.frame(
  gene = character(),
  hazard_ratio = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

# Set up a progress bar.
pb <- progress_bar$new(total = nrow(log_expr))

# Loop through each gene.
for (i in 1:nrow(log_expr)) {
  gene_name <- rownames(log_expr)[i]
  gene_expression <- log_expr[i, ]
  
  # --- Robustness Check ---
  # Skip genes with low variance to avoid model fitting errors.
  if (var(gene_expression) < 0.1) {
    pb$tick()
    next # Skip to the next iteration
  }
  
  # Fit the Cox model.
  fit <- tryCatch(coxph(surv_obj ~ gene_expression), error = function(e) NULL)
  
  if (!is.null(fit)) {
    summary_fit <- summary(fit)
    survival_results <- rbind(survival_results, data.frame(
      gene = gene_name,
      hazard_ratio = summary_fit$conf.int[1, "exp(coef)"],
      p_value = summary_fit$waldtest["pvalue"]
    ))
  }
  pb$tick() # Update progress bar
}

# --- NEW: Correct for Multiple Testing ---
# When running thousands of tests, many p-values will be small by chance.
# We must adjust them to control the False Discovery Rate (FDR).
survival_results$p_adj <- p.adjust(survival_results$p_value, method = "BH")

# --- Identify and Visualize the Top Prognostic Gene ---
# Find the gene with the most significant ADJUSTED p-value.
top_gene <- survival_results[which.min(survival_results$p_adj), ]
cat(paste("\n--- Top prognostic gene identified (after FDR correction):", top_gene$gene, "---\n"))

# Create a Kaplan-Meier plot for this top gene.
# Stratify patients into "High" vs "Low" expression based on the median.
top_gene_expression <- log_expr[top_gene$gene, ]
expression_group <- ifelse(top_gene_expression > median(top_gene_expression), "High", "Low")
km_data <- data.frame(OS = clinical_df$OS, Censor = clinical_df$Censor, group = expression_group)
fit_km <- survfit(Surv(OS, Censor) ~ group, data = km_data)

# Use survminer to create a publication-ready KM plot.
p_km_top_gene <- ggsurvplot(fit_km, data = km_data, pval = TRUE, risk.table = TRUE, legend = "top",
                            title = paste("Survival by", top_gene$gene, "Expression"),
                            legend.labs = c("High", "Low"))
print(p_km_top_gene)
# Custom saving for ggsurvplot object
pdf(file.path("plots", paste0("Lesson20_KM_Plot_", top_gene$gene, ".pdf")), width = 8, height = 6)
print(p_km_top_gene)
dev.off()
cat("--- KM plot for top gene saved to 'plots' directory. ---\n")

# ===============================================================
# PRACTICE TASKS ----------------------------------------------
# ===============================================================
# 1. Look at the volcano plot. Are there more genes upregulated in
#    IDH-wildtype or IDH-mutant tumors?
#
# 2. Examine the Kaplan-Meier plot for the top prognostic gene. Is high
#    expression of this gene associated with better or worse survival?
#
# 3. Modify the survival analysis loop to adjust for a clinical variable,
#    like 'Grade', in the Cox model. Does the top prognostic gene change?
#    Hint: `coxph(surv_obj ~ gene_expression + clinical_data$Grade)`
