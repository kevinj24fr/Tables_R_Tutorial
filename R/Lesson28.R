# ===============================================================
# LESSON 28: TIME-DEPENDENT AUC FOR PROGNOSTIC MODEL EVALUATION
# ===============================================================
#
# OBJECTIVE:
# To learn how to properly evaluate prognostic models using time-dependent
# ROC curves and AUC, rather than relying solely on Kaplan-Meier separation.
#
# WHY THIS MATTERS:
# In previous lessons, we evaluated models by looking at whether KM curves
# separate and whether the log-rank p-value is significant. But this doesn't
# tell you HOW WELL the model discriminates - a p-value of 0.001 could come
# from a model with AUC of 0.65 or 0.85.
#
# Time-dependent AUC answers: "At time t, how well does my model discriminate
# between patients who will have an event vs. those who won't?"
#
# This is the standard metric for prognostic model evaluation in clinical research.
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "timeROC", "survminer", "ggplot2", "dplyr", "pROC"))

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
clinical_data <- impute_clinical_data(raw_clinical)

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 28: Time-Dependent AUC for Prognostic Models\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: BUILD A PROGNOSTIC MODEL
# ===============================================================
cat("--- SECTION 1: Building Prognostic Model ---\n\n")

# Build a Cox model with key clinical predictors
predictors <- c("Age", "Grade", "IDH_mutation_status", "MGMTp_methylation_status")
available_predictors <- intersect(predictors, names(clinical_data))

fml <- as.formula(paste("Surv(OS, Censor) ~", paste(available_predictors, collapse = " + ")))
cox_model <- coxph(fml, data = clinical_data)

cat("Cox model summary:\n")
print(summary(cox_model))

# Get linear predictor (risk score) for each patient
clinical_data$risk_score <- predict(cox_model, type = "lp")

cat("\nRisk score distribution:\n")
cat("Mean:", round(mean(clinical_data$risk_score), 3), "\n")
cat("SD:", round(sd(clinical_data$risk_score), 3), "\n")
cat("Range:", round(min(clinical_data$risk_score), 3), "to",
    round(max(clinical_data$risk_score), 3), "\n")

# ===============================================================
# SECTION 2: THE PROBLEM WITH STANDARD ROC
# ===============================================================
cat("\n--- SECTION 2: Why Standard ROC Doesn't Work for Survival ---\n\n")

cat("In standard binary classification:\n")
cat("- Outcome is known for everyone (disease yes/no)\n")
cat("- ROC measures how well scores separate cases from controls\n\n")

cat("In survival analysis:\n")
cat("- Outcome DEPENDS ON TIME (dead at 1 year? 3 years? 5 years?)\n")
cat("- Some patients are censored (we don't know their final outcome)\n")
cat("- A patient 'alive' at 1 year might be dead at 3 years\n\n")

cat("Solution: Time-dependent ROC curves\n")
cat("- Compute AUC at specific time points (e.g., 1yr, 3yr, 5yr)\n")
cat("- Properly handle censoring\n")
cat("- Answer: 'How well does my model predict survival AT THIS TIME POINT?'\n\n")

# ===============================================================
# SECTION 3: COMPUTE TIME-DEPENDENT AUC
# ===============================================================
cat("--- SECTION 3: Computing Time-Dependent AUC ---\n\n")

# Define time points of interest (in days)
# 1 year, 2 years, 3 years, 5 years
time_points <- c(365, 730, 1095, 1825)
time_labels <- c("1 year", "2 years", "3 years", "5 years")

# Compute time-dependent ROC using timeROC package
# Method: "ipcw" = Inverse Probability of Censoring Weighting (recommended)
roc_results <- timeROC(
  T = clinical_data$OS,
  delta = clinical_data$Censor,
  marker = clinical_data$risk_score,
  cause = 1,  # Event of interest
  times = time_points,
  iid = TRUE,  # Compute standard errors
  ROC = TRUE   # Store ROC curves
)

cat("Time-dependent AUC results:\n\n")
auc_table <- data.frame(
  Time = time_labels,
  Days = time_points,
  AUC = round(roc_results$AUC, 3),
  SE = round(roc_results$inference$vect_sd_1, 3)
)
auc_table$CI_lower <- round(auc_table$AUC - 1.96 * auc_table$SE, 3)
auc_table$CI_upper <- round(auc_table$AUC + 1.96 * auc_table$SE, 3)

print(auc_table, row.names = FALSE)

cat("\nInterpretation:\n")
cat("- AUC = 0.5: Model is no better than random\n")
cat("- AUC = 0.7: Acceptable discrimination\n")
cat("- AUC = 0.8: Good discrimination\n")
cat("- AUC > 0.85: Excellent discrimination\n\n")

# ===============================================================
# SECTION 4: VISUALIZE TIME-DEPENDENT ROC CURVES
# ===============================================================
cat("--- SECTION 4: Plotting ROC Curves ---\n\n")

# Create a combined plot of ROC curves at different time points
colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3")

# Plot ROC curves
ensure_plots_dir()
pdf("plots/Lesson28_Time_Dependent_ROC.pdf", width = 8, height = 7)

plot(roc_results, time = time_points[1], col = colors[1], lwd = 2,
     title = "Time-Dependent ROC Curves for Clinical Model")

for (i in 2:length(time_points)) {
  plot(roc_results, time = time_points[i], col = colors[i], lwd = 2, add = TRUE)
}

legend("bottomright",
       legend = paste0(time_labels, " (AUC = ", round(roc_results$AUC, 2), ")"),
       col = colors, lwd = 2, bty = "n")

dev.off()
cat("ROC curve plot saved to plots/Lesson28_Time_Dependent_ROC.pdf\n\n")

# ===============================================================
# SECTION 5: AUC OVER TIME (AUC TRAJECTORY)
# ===============================================================
cat("--- SECTION 5: AUC Trajectory Over Time ---\n\n")

# Compute AUC at many time points to see the trajectory
fine_times <- seq(180, 2000, by = 90)  # Every 3 months from 6 months to ~5.5 years

roc_trajectory <- timeROC(
  T = clinical_data$OS,
  delta = clinical_data$Censor,
  marker = clinical_data$risk_score,
  cause = 1,
  times = fine_times,
  iid = TRUE,
  ROC = FALSE  # Don't need full ROC curves, just AUC
)

# Create trajectory plot
trajectory_df <- data.frame(
  Time_days = fine_times,
  Time_years = fine_times / 365,
  AUC = roc_trajectory$AUC,
  SE = roc_trajectory$inference$vect_sd_1
)
trajectory_df$CI_lower <- trajectory_df$AUC - 1.96 * trajectory_df$SE
trajectory_df$CI_upper <- trajectory_df$AUC + 1.96 * trajectory_df$SE

p_trajectory <- ggplot(trajectory_df, aes(x = Time_years, y = AUC)) +
  geom_ribbon(aes(ymin = CI_lower, ymax = CI_upper), alpha = 0.2, fill = "steelblue") +
  geom_line(color = "steelblue", linewidth = 1.2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = 0.7, linetype = "dotted", color = "gray50") +
  scale_y_continuous(limits = c(0.5, 1), breaks = seq(0.5, 1, 0.1)) +
  labs(
    title = "Prognostic Model Discrimination Over Time",
    subtitle = "Time-dependent AUC with 95% confidence interval",
    x = "Time (years)",
    y = "AUC"
  ) +
  theme_minimal() +
  annotate("text", x = max(trajectory_df$Time_years) * 0.9, y = 0.52,
           label = "Random", color = "gray50", size = 3) +
  annotate("text", x = max(trajectory_df$Time_years) * 0.9, y = 0.72,
           label = "Acceptable", color = "gray50", size = 3)

print(p_trajectory)
save_plot_both(p_trajectory, "Lesson28_AUC_Trajectory")

cat("Key observation: AUC often changes over time.\n")
cat("- Early AUC may differ from late AUC\n")
cat("- Models may predict short-term survival better than long-term (or vice versa)\n")
cat("- This is clinically important for treatment planning\n\n")

# ===============================================================
# SECTION 6: COMPARE MODELS
# ===============================================================
cat("--- SECTION 6: Comparing Different Prognostic Models ---\n\n")

# Model 1: Clinical only (already computed)
# Model 2: Age only
# Model 3: IDH only

# Age-only model
clinical_data$age_score <- scale(clinical_data$Age)[, 1]

# IDH-only model (binary)
clinical_data$idh_score <- as.numeric(clinical_data$IDH_mutation_status == "Wildtype")

# Compute time-dependent AUC for each model at key time points
compare_times <- c(365, 1095)  # 1 year and 3 years

roc_clinical <- timeROC(T = clinical_data$OS, delta = clinical_data$Censor,
                        marker = clinical_data$risk_score, cause = 1,
                        times = compare_times, iid = TRUE, ROC = FALSE)

roc_age <- timeROC(T = clinical_data$OS, delta = clinical_data$Censor,
                   marker = clinical_data$age_score, cause = 1,
                   times = compare_times, iid = TRUE, ROC = FALSE)

roc_idh <- timeROC(T = clinical_data$OS, delta = clinical_data$Censor,
                   marker = clinical_data$idh_score, cause = 1,
                   times = compare_times, iid = TRUE, ROC = FALSE)

comparison_table <- data.frame(
  Model = c("Full Clinical Model", "Age Only", "IDH Status Only"),
  AUC_1yr = round(c(roc_clinical$AUC[1], roc_age$AUC[1], roc_idh$AUC[1]), 3),
  AUC_3yr = round(c(roc_clinical$AUC[2], roc_age$AUC[2], roc_idh$AUC[2]), 3)
)

cat("Model comparison:\n\n")
print(comparison_table, row.names = FALSE)

cat("\nStatistical comparison (Full vs Age-only at 3 years):\n")
# Compare AUCs using the compare function
auc_diff <- compare(roc_clinical, roc_age, adjusted = TRUE)
cat("Difference in AUC:", round(roc_clinical$AUC[2] - roc_age$AUC[2], 3), "\n")
cat("P-value:", format(auc_diff$p_values_AUC[2], digits = 3), "\n\n")

# ===============================================================
# SECTION 7: CONCORDANCE INDEX (C-INDEX)
# ===============================================================
cat("--- SECTION 7: Harrell's Concordance Index ---\n\n")

cat("The C-index is a global measure of discrimination:\n")
cat("- Probability that predictions are concordant with outcomes\n")
cat("- Ranges from 0.5 (random) to 1 (perfect)\n")
cat("- Similar interpretation to AUC, but for censored data\n\n")

# C-index is provided by coxph
c_index <- summary(cox_model)$concordance

cat("C-index for full clinical model:\n")
cat("Concordance:", round(c_index[1], 3), "\n")
cat("SE:", round(c_index[2], 3), "\n")
cat("95% CI:", round(c_index[1] - 1.96 * c_index[2], 3), "-",
    round(c_index[1] + 1.96 * c_index[2], 3), "\n\n")

cat("Note: C-index gives ONE number for the whole follow-up period.\n")
cat("Time-dependent AUC shows HOW discrimination changes over time.\n")
cat("Both are useful; report both in publications.\n\n")

# ===============================================================
# SECTION 8: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 28 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. KM curves and p-values don't tell you HOW WELL a model discriminates\n")
cat("   - A significant p-value could come from AUC of 0.65 or 0.85\n")
cat("   - Always report discrimination metrics\n\n")

cat("2. Time-dependent AUC is the proper metric for prognostic models\n")
cat("   - Handles censoring correctly\n")
cat("   - Shows discrimination at specific time horizons\n")
cat("   - Clinical decision-making is often time-specific\n\n")

cat("3. AUC changes over time\n")
cat("   - Short-term and long-term prediction may differ\n")
cat("   - Plot the AUC trajectory, don't just report one number\n\n")

cat("4. Compare models using AUC, not just p-values\n")
cat("   - Two models can both be 'significant' but have very different AUCs\n")
cat("   - Statistical tests exist for comparing AUCs\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Answers: 'If I use this model, how often will I correctly rank patients?'\n")
cat("- Essential for regulatory approval of prognostic biomarkers\n")
cat("- Reviewers expect time-dependent AUC in prognostic model papers\n\n")

cat("This model's performance: AUC =", round(roc_results$AUC[2], 2), "at 3 years\n")
cat("(C-index =", round(c_index[1], 2), "overall)\n")
