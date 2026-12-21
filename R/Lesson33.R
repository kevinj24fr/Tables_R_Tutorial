# ===============================================================
# LESSON 33: WEIGHTED GENE CO-EXPRESSION NETWORK ANALYSIS (WGCNA)
# ===============================================================
#
# OBJECTIVE:
# To learn how to identify co-expressed gene modules and correlate
# them with clinical traits using WGCNA.
#
# WHY THIS MATTERS:
# So far, we've analyzed genes one at a time (differential expression,
# survival). But genes don't act alone - they function in NETWORKS.
# WGCNA finds groups of genes that are co-expressed (turn on/off together),
# suggesting they share function or regulation.
#
# This approach:
# - Reduces 20,000 genes to ~10-30 meaningful modules
# - Identifies "hub genes" that drive each module
# - Correlates modules with clinical traits
# - Reveals biology that single-gene analysis misses
#
# WGCNA is THE standard method for co-expression analysis in biology.
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("WGCNA", "survival", "survminer", "ggplot2", "dplyr", "pheatmap"))

# WGCNA settings
options(stringsAsFactors = FALSE)
# Forked threads can hang on macOS, so this lesson runs single-threaded.
# On Linux you can use enableWGCNAThreads() for more speed.
disableWGCNAThreads()

# Fix cor function conflict
cor <- WGCNA::cor

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
clinical_data <- impute_clinical_data(raw_clinical)
rnaseq_data <- load_rnaseq_data("Data/CGGA.mRNAseq_325.RSEM.20200506.txt")
combined <- integrate_data(clinical_data, rnaseq_data)

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 33: Weighted Gene Co-expression Network Analysis\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: DATA PREPARATION FOR WGCNA
# ===============================================================
cat("--- SECTION 1: Preparing Data for WGCNA ---\n\n")

# WGCNA needs:
# - Rows = samples, Columns = genes (transposed from usual)
# - Log-transformed, normalized expression
# - Filtered to remove low-variance genes (speed + noise reduction)

expr_matrix <- combined$log_expr

# Filter to most variable genes (top 5000) for speed
# In practice, you might use more, but 5000 is sufficient for learning
gene_vars <- apply(expr_matrix, 1, var)
top_genes <- names(sort(gene_vars, decreasing = TRUE))[1:5000]
expr_filtered <- expr_matrix[top_genes, ]

# Transpose: samples as rows, genes as columns
datExpr <- t(expr_filtered)

cat("Expression matrix prepared:\n")
cat("Samples:", nrow(datExpr), "\n")
cat("Genes:", ncol(datExpr), "\n\n")

# Check for outlier samples
cat("Checking for sample outliers...\n")
sampleTree <- hclust(dist(datExpr), method = "average")
pdf("plots/Lesson33_Sample_Clustering.pdf", width = 12, height = 6)
plot(sampleTree, main = "Sample Clustering to Detect Outliers",
     xlab = "", sub = "", cex = 0.5)
dev.off()
cat("Sample dendrogram saved.\n\n")

# ===============================================================
# SECTION 2: CHOOSE SOFT-THRESHOLDING POWER
# ===============================================================
cat("--- SECTION 2: Choosing Soft-Thresholding Power ---\n\n")

cat("The 'soft power' determines how strongly we weight co-expression.\n")
cat("We choose the lowest power that achieves scale-free topology.\n\n")

# Calculate soft threshold candidates
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 0)

# Find the optimal power (first to reach R^2 > 0.85)
optimal_power <- sft$powerEstimate
if (is.na(optimal_power)) optimal_power <- 6  # Default if auto-selection fails

cat("Soft-thresholding power analysis:\n")
print(sft$fitIndices[, c(1, 2, 5)])
cat("\nSelected power:", optimal_power, "\n\n")

# Plot scale-free topology fit
pdf("plots/Lesson33_Scale_Free_Topology.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))

# Plot 1: Scale-free fit vs power
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit (signed R^2)",
     main = "Scale Independence",
     type = "n")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, col = "red")
abline(h = 0.85, col = "red")

# Plot 2: Mean connectivity vs power
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity",
     main = "Mean Connectivity",
     type = "n")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, col = "red")

par(mfrow = c(1, 1))
dev.off()
cat("Scale-free topology plot saved.\n\n")

# ===============================================================
# SECTION 3: BUILD THE NETWORK AND IDENTIFY MODULES
# ===============================================================
cat("--- SECTION 3: Building Co-expression Network ---\n\n")
cat("(This may take 2-3 minutes...)\n\n")

# One-step network construction and module detection
net <- blockwiseModules(
  datExpr,
  power = optimal_power,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 0
)

# Convert numeric labels to colors
moduleColors <- labels2colors(net$colors)

cat("Network construction complete.\n")
cat("Number of modules:", length(unique(moduleColors)) - 1, "(excluding grey)\n")
cat("\nModule sizes:\n")
print(table(moduleColors))

# Plot dendrogram with module colors
pdf("plots/Lesson33_Gene_Dendrogram.pdf", width = 12, height = 6)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene Dendrogram and Module Colors")
dev.off()
cat("Gene dendrogram saved.\n\n")

# ===============================================================
# SECTION 4: CORRELATE MODULES WITH CLINICAL TRAITS
# ===============================================================
cat("--- SECTION 4: Module-Trait Correlations ---\n\n")

# Prepare clinical traits as numeric
traits <- combined$clinical
traits$IDH_numeric <- as.numeric(traits$IDH_mutation_status == "Wildtype")
traits$MGMT_numeric <- as.numeric(traits$MGMTp_methylation_status == "un-methylated")
traits$Grade_numeric <- as.numeric(traits$Grade)

# Subset to samples in expression data (should match)
traits <- traits[traits$Patient_ID %in% rownames(datExpr), ]
traits <- traits[match(rownames(datExpr), traits$Patient_ID), ]

# Select numeric traits for correlation
traitData <- data.frame(
  Age = traits$Age,
  OS = traits$OS,
  IDH_Wildtype = traits$IDH_numeric,
  MGMT_Unmethylated = traits$MGMT_numeric,
  Grade = traits$Grade_numeric
)

# Calculate module eigengenes (first PC of each module)
MEs <- moduleEigengenes(datExpr, moduleColors)$eigengenes

# Calculate correlations between modules and traits
moduleTraitCor <- cor(MEs, traitData, use = "pairwise.complete.obs")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

cat("Module-trait correlations calculated.\n\n")

# Heatmap of module-trait correlations
# Create text matrix for p-values
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

pdf("plots/Lesson33_Module_Trait_Heatmap.pdf", width = 8, height = 10)
labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = names(traitData),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.5,
  zlim = c(-1, 1),
  main = "Module-Trait Correlations"
)
dev.off()
cat("Module-trait heatmap saved.\n\n")

# Identify modules significantly associated with survival (OS)
os_cors <- moduleTraitCor[, "OS"]
os_pvals <- moduleTraitPvalue[, "OS"]
sig_modules <- names(os_cors)[os_pvals < 0.05]

cat("Modules significantly correlated with OS (p < 0.05):\n")
for (mod in sig_modules) {
  cat("  ", mod, ": r =", round(os_cors[mod], 3), ", p =", format(os_pvals[mod], digits = 3), "\n")
}
cat("\n")

# ===============================================================
# SECTION 5: IDENTIFY HUB GENES
# ===============================================================
cat("--- SECTION 5: Finding Hub Genes ---\n\n")

# Hub genes are central to their module
# We use module membership (kME) - correlation of gene with module eigengene

# Get module membership for all genes
geneModuleMembership <- cor(datExpr, MEs, use = "pairwise.complete.obs")
MMPvalue <- corPvalueStudent(as.matrix(geneModuleMembership), nrow(datExpr))

# Focus on module most correlated with survival
if (length(sig_modules) > 0) {
  top_module_name <- sig_modules[which.max(abs(os_cors[sig_modules]))]
  top_module_color <- gsub("ME", "", top_module_name)

  cat("Top survival-associated module:", top_module_color, "\n")
  cat("Correlation with OS: r =", round(os_cors[top_module_name], 3), "\n\n")

  # Get genes in this module
  # moduleColors is a named vector with gene names as names
  module_genes <- colnames(datExpr)[moduleColors == top_module_color]
  cat("Number of genes in module:", length(module_genes), "\n")

  # Get module membership for these genes
  kME <- geneModuleMembership[module_genes, top_module_name]
  kME_df <- data.frame(Gene = module_genes, kME = kME)
  kME_df <- kME_df[order(-abs(kME_df$kME)), ]

  cat("\nTop 20 hub genes (highest module membership):\n\n")
  print(head(kME_df, 20), row.names = FALSE)

  # Save hub genes
  hub_genes <- head(kME_df$Gene, 50)
  save(hub_genes, kME_df, file = "Data/Lesson33_hub_genes.RData")
  cat("\nHub genes saved to Data/Lesson33_hub_genes.RData\n")
}

# ===============================================================
# SECTION 6: SURVIVAL ANALYSIS OF TOP MODULE
# ===============================================================
cat("\n--- SECTION 6: Module Eigengene as Prognostic Biomarker ---\n\n")

if (length(sig_modules) > 0) {
  # Use the module eigengene as a biomarker
  traits$ME_score <- MEs[[top_module_name]]

  # Dichotomize for KM plot
  traits$ME_group <- factor(
    ifelse(traits$ME_score > median(traits$ME_score, na.rm = TRUE), "High", "Low"),
    levels = c("Low", "High")
  )

  # Kaplan-Meier
  fit_km <- survfit(Surv(OS, Censor) ~ ME_group, data = traits)

  p_km <- ggsurvplot(
    fit_km,
    data = traits,
    pval = TRUE,
    risk.table = TRUE,
    legend.title = paste(top_module_color, "Module"),
    legend.labs = c("Low", "High"),
    palette = c("forestgreen", "firebrick"),
    title = paste("Survival by", top_module_color, "Module Eigengene"),
    xlab = "Time (days)"
  )

  print(p_km)
  ensure_plots_dir()
  pdf("plots/Lesson33_Module_Survival.pdf", width = 9, height = 7)
  print(p_km)
  dev.off()

  # Cox model
  cox_me <- coxph(Surv(OS, Censor) ~ ME_score, data = traits)
  cat("\nCox regression for module eigengene:\n")
  print(summary(cox_me))
}

# ===============================================================
# SECTION 7: SUMMARY
# ===============================================================
cat("\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 33 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. Genes work in networks, not isolation\n")
cat("   - Co-expressed genes likely share function\n")
cat("   - WGCNA finds these co-expression modules\n\n")

cat("2. Modules can be correlated with clinical traits\n")
cat("   - Each module gets a single 'eigengene' score\n")
cat("   - Correlate with survival, grade, molecular status\n")
cat("   - Identify biologically relevant gene sets\n\n")

cat("3. Hub genes drive module behavior\n")
cat("   - High module membership = central to network\n")
cat("   - Hub genes are candidate therapeutic targets\n")
cat("   - Often more reproducible than single-gene findings\n\n")

cat("4. WGCNA reduces dimensionality meaningfully\n")
cat("   - 20,000 genes → ~10-30 modules\n")
cat("   - Each module represents a biological process\n")
cat("   - More interpretable than gene lists\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Identify pathway-level biomarkers\n")
cat("- Find therapeutic targets (hub genes)\n")
cat("- Understand disease biology\n")
cat("- Generate hypotheses for functional validation\n\n")

# Save full results
save(net, moduleColors, MEs, moduleTraitCor, moduleTraitPvalue,
     file = "Data/Lesson33_WGCNA_results.RData")
cat("WGCNA results saved to Data/Lesson33_WGCNA_results.RData\n")
