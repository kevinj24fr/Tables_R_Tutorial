# ===============================================================
# LESSON 36: RANDOM SURVIVAL FOREST
# ===============================================================
#
# OBJECTIVE:
# To learn how to build and evaluate a Random Survival Forest (RSF) -
# a machine learning approach to survival analysis that can capture
# complex, non-linear relationships without pre-specifying them.
#
# WHY THIS MATTERS:
# Cox regression assumes:
# - Linear effects of continuous predictors
# - Proportional hazards
# - No interactions unless specified
#
# Random Survival Forest:
# - Automatically finds non-linear relationships
# - Captures interactions without specification
# - Often better prediction in complex datasets
# - But less interpretable than Cox
#
# This lesson compares RSF to Cox on both development and validation data.
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "randomForestSRC", "survminer", "ggplot2", "dplyr", "pROC"))

# Load development cohort
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
dev_data <- impute_clinical_data(raw_clinical)

# Load validation cohort
val_clinical <- read.delim(validation_file("CGGA.mRNAseq_693_clinical.20200506.txt"),
                           sep = "\t", stringsAsFactors = FALSE)
names(val_clinical) <- gsub("Censor.*", "Censor", names(val_clinical))
names(val_clinical) <- gsub("Radio_status.*", "Radio_status", names(val_clinical))
names(val_clinical) <- gsub("Chemo_status.*", "Chemo_status", names(val_clinical))
val_clinical$Age <- as.numeric(val_clinical$Age)
val_clinical$OS <- as.numeric(val_clinical$OS)
val_clinical$Censor <- as.numeric(val_clinical$Censor)
val_clinical$Grade <- factor(val_clinical$Grade)
val_clinical$IDH_mutation_status <- factor(val_clinical$IDH_mutation_status)
val_clinical$MGMTp_methylation_status <- factor(val_clinical$MGMTp_methylation_status)
val_data <- val_clinical[complete.cases(val_clinical[, c("OS", "Censor", "Age", "Grade",
                                                          "IDH_mutation_status", "MGMTp_methylation_status")]), ]

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 36: Random Survival Forest\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("Development cohort:", nrow(dev_data), "patients\n")
cat("Validation cohort:", nrow(val_data), "patients\n\n")

# ===============================================================
# SECTION 1: COX MODEL (BASELINE)
# ===============================================================
cat("--- SECTION 1: Cox Regression Baseline ---\n\n")

# Fit Cox model
predictors <- c("Age", "Grade", "IDH_mutation_status", "MGMTp_methylation_status")
fml <- as.formula(paste("Surv(OS, Censor) ~", paste(predictors, collapse = " + ")))

cox_model <- coxph(fml, data = dev_data)

cat("Cox model:\n")
print(summary(cox_model))

# C-index on development data
cox_cindex_dev <- summary(cox_model)$concordance[1]
cat("\nCox C-index (development):", round(cox_cindex_dev, 3), "\n")

# ===============================================================
# SECTION 2: RANDOM SURVIVAL FOREST
# ===============================================================
cat("\n--- SECTION 2: Building Random Survival Forest ---\n\n")

cat("Key RSF parameters:\n")
cat("- ntree: Number of trees (more = more stable, slower)\n")
cat("- mtry: Variables tried at each split (default = sqrt(p))\n")
cat("- nodesize: Minimum node size (smaller = more flexible)\n")
cat("- nsplit: Candidate splits per variable\n\n")

# Build RSF
set.seed(42)
rsf_model <- rfsrc(
  Surv(OS, Censor) ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status,
  data = dev_data,
  ntree = 500,
  mtry = 2,
  nodesize = 10,
  importance = TRUE,
  seed = 42
)

cat("RSF model summary:\n")
print(rsf_model)

# ===============================================================
# SECTION 3: VARIABLE IMPORTANCE
# ===============================================================
cat("\n--- SECTION 3: Variable Importance ---\n\n")

# Extract importance
vimp <- rsf_model$importance

cat("Variable Importance (VIMP):\n")
vimp_df <- data.frame(
  Variable = names(vimp),
  Importance = vimp
)
vimp_df <- vimp_df[order(-vimp_df$Importance), ]
print(vimp_df, row.names = FALSE)

# Plot importance
p_vimp <- ggplot(vimp_df, aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_col(fill = "steelblue", alpha = 0.8) +
  coord_flip() +
  labs(
    title = "Random Survival Forest: Variable Importance",
    subtitle = "Higher values = more predictive",
    x = "",
    y = "VIMP (Permutation Importance)"
  ) +
  theme_minimal()

print(p_vimp)
save_plot_both(p_vimp, "Lesson36_RSF_Variable_Importance")

# ===============================================================
# SECTION 4: COMPARE DISCRIMINATION
# ===============================================================
cat("\n--- SECTION 4: Comparing RSF vs Cox ---\n\n")

# RSF predictions (ensemble mortality - higher = worse prognosis)
# Use out-of-bag predictions: in-bag ones come from trees that saw the patient.
rsf_pred_dev <- rsf_model$predicted.oob

# Cox predictions
cox_pred_dev <- predict(cox_model, type = "lp")

# C-index comparison on development data
# Note: reverse=TRUE because higher predicted mortality/lp means higher hazard (worse prognosis)
surv_dev <- Surv(dev_data$OS, dev_data$Censor)
rsf_cindex_dev <- survival::concordance(surv_dev ~ rsf_pred_dev, reverse = TRUE)$concordance

cat("C-index on Development Data:\n")
cat("  Cox:", round(cox_cindex_dev, 3), "\n")
cat("  RSF:", round(rsf_cindex_dev, 3), "\n\n")

# ===============================================================
# SECTION 5: EXTERNAL VALIDATION
# ===============================================================
cat("--- SECTION 5: External Validation ---\n\n")

# Ensure factor levels match
val_data$Grade <- factor(val_data$Grade, levels = levels(dev_data$Grade))
val_data$IDH_mutation_status <- factor(val_data$IDH_mutation_status,
                                        levels = levels(dev_data$IDH_mutation_status))
val_data$MGMTp_methylation_status <- factor(val_data$MGMTp_methylation_status,
                                             levels = levels(dev_data$MGMTp_methylation_status))

# Remove any with new factor levels
val_data_clean <- val_data[!is.na(val_data$Grade) &
                            !is.na(val_data$IDH_mutation_status) &
                            !is.na(val_data$MGMTp_methylation_status), ]

cat("Validation patients with matching factor levels:", nrow(val_data_clean), "\n\n")

# Cox predictions on validation
cox_pred_val <- predict(cox_model, newdata = val_data_clean, type = "lp")

# RSF predictions on validation
rsf_pred_val <- predict(rsf_model, newdata = val_data_clean)$predicted

# C-index on validation (reverse=TRUE for hazard-type predictions)
surv_val <- Surv(val_data_clean$OS, val_data_clean$Censor)
cox_cindex_val <- survival::concordance(surv_val ~ cox_pred_val, reverse = TRUE)$concordance
rsf_cindex_val <- survival::concordance(surv_val ~ rsf_pred_val, reverse = TRUE)$concordance

cat("C-index on External Validation:\n")
cat("  Cox:", round(cox_cindex_val, 3), "\n")
cat("  RSF:", round(rsf_cindex_val, 3), "\n\n")

# Summary table
comparison_table <- data.frame(
  Model = c("Cox Regression", "Random Survival Forest"),
  Development = c(round(cox_cindex_dev, 3), round(rsf_cindex_dev, 3)),
  Validation = c(round(cox_cindex_val, 3), round(rsf_cindex_val, 3)),
  Drop = c(
    round(cox_cindex_dev - cox_cindex_val, 3),
    round(rsf_cindex_dev - rsf_cindex_val, 3)
  )
)

cat("Performance Comparison:\n\n")
print(comparison_table, row.names = FALSE)

cat("\nInterpretation:\n")
cat("- 'Drop' shows how much performance decreased in validation\n")
cat("- Smaller drop = better generalization\n")
cat("- RSF may overfit more if drop is larger\n\n")

# ===============================================================
# SECTION 6: RISK STRATIFICATION
# ===============================================================
cat("--- SECTION 6: Risk Stratification Comparison ---\n\n")

# Add RSF predictions to validation data
val_data_clean$rsf_risk <- rsf_pred_val
val_data_clean$cox_risk <- cox_pred_val

# Create risk groups based on RSF
val_data_clean$rsf_group <- cut(val_data_clean$rsf_risk,
                                 breaks = quantile(val_data_clean$rsf_risk, probs = c(0, 0.33, 0.67, 1), na.rm = TRUE),
                                 labels = c("Low", "Medium", "High"),
                                 include.lowest = TRUE)

# KM plot for RSF risk groups
fit_rsf <- survfit(Surv(OS, Censor) ~ rsf_group, data = val_data_clean)

p_km_rsf <- ggsurvplot(
  fit_rsf,
  data = val_data_clean,
  pval = TRUE,
  risk.table = TRUE,
  legend.title = "RSF Risk Group",
  palette = c("forestgreen", "gold", "firebrick"),
  title = "External Validation: Survival by RSF Risk Group",
  xlab = "Time (days)"
)

print(p_km_rsf)
ensure_plots_dir()
pdf("plots/Lesson36_KM_RSF_Risk_Groups.pdf", width = 9, height = 7)
print(p_km_rsf)
dev.off()

# ===============================================================
# SECTION 7: PARTIAL DEPENDENCE PLOTS
# ===============================================================
cat("\n--- SECTION 7: Partial Dependence (Effect Shapes) ---\n\n")

cat("Partial dependence plots show how each variable affects survival.\n")
cat("Unlike Cox (linear effects), RSF can show non-linear relationships.\n\n")

# Plot partial dependence for Age
pdf("plots/Lesson36_RSF_Partial_Dependence.pdf", width = 10, height = 8)
par(mfrow = c(2, 2))

plot.variable(rsf_model, partial = TRUE, xvar.names = "Age",
              main = "Partial Dependence: Age")
plot.variable(rsf_model, partial = TRUE, xvar.names = "Grade",
              main = "Partial Dependence: Grade")

par(mfrow = c(1, 1))
dev.off()

cat("Partial dependence plots saved.\n")
cat("Look for non-linear effects that Cox would miss.\n\n")

# ===============================================================
# SECTION 8: WHEN TO USE RSF VS COX
# ===============================================================
cat("--- SECTION 8: RSF vs Cox - When to Use Each ---\n\n")

cat("Use COX REGRESSION when:\n")
cat("  - Interpretability is paramount (clinical guidelines, explanation to patients)\n")
cat("  - You need hazard ratios for specific variables\n")
cat("  - Sample size is small (RSF needs more data)\n")
cat("  - You want to test specific hypotheses\n")
cat("  - Model needs to be implemented without specialized software\n\n")

cat("Use RANDOM SURVIVAL FOREST when:\n")
cat("  - Prediction accuracy is the primary goal\n")
cat("  - You suspect complex interactions\n")
cat("  - Proportional hazards assumption is violated\n")
cat("  - You have many predictors (p >> n)\n")
cat("  - Non-linear effects are expected\n\n")

cat("In practice:\n")
cat("  - Fit both and compare\n")
cat("  - If performance is similar, prefer Cox (simpler, interpretable)\n")
cat("  - If RSF is much better, it suggests Cox missed something\n")
cat("  - External validation is key for both\n\n")

# ===============================================================
# SECTION 9: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 36 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. RSF is a non-parametric survival method\n")
cat("   - No proportional hazards assumption\n")
cat("   - Automatically captures interactions and non-linearity\n")
cat("   - Ensemble of survival trees\n\n")

cat("2. Variable importance differs from Cox coefficients\n")
cat("   - VIMP = drop in accuracy when variable is permuted\n")
cat("   - Not directly comparable to hazard ratios\n")
cat("   - Shows predictive value, not causal effect\n\n")

cat("3. RSF may overfit more than Cox\n")
cat("   - Flexible models can memorize training data\n")
cat("   - External validation is essential\n")
cat("   - Compare performance drop between train and validation\n\n")

cat("4. Both methods have their place\n")
cat("   - Cox: interpretable, hypothesis-driven\n")
cat("   - RSF: flexible, prediction-focused\n")
cat("   - Neither is universally better\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- RSF increasingly used in prognostic model competitions\n")
cat("- Can improve prediction when Cox assumptions are violated\n")
cat("- Variable importance guides biomarker discovery\n")
cat("- Always validate externally regardless of method\n\n")

cat("This comparison:\n")
cat("  Cox: Dev =", round(cox_cindex_dev, 3), ", Val =", round(cox_cindex_val, 3), "\n")
cat("  RSF: Dev =", round(rsf_cindex_dev, 3), ", Val =", round(rsf_cindex_val, 3), "\n")

# Save models for later use
save(cox_model, rsf_model, file = "Data/Lesson36_models.RData")
cat("\nModels saved to Data/Lesson36_models.RData\n")
