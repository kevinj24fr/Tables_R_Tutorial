# ===============================================================
# LESSON 29: CALIBRATION - PREDICTED VS OBSERVED SURVIVAL
# ===============================================================
#
# OBJECTIVE:
# To learn how to assess whether a prognostic model's predicted
# probabilities match the observed outcomes (calibration).
#
# WHY THIS MATTERS:
# Discrimination (AUC) tells you: "Can the model rank patients correctly?"
# Calibration tells you: "Are the predicted probabilities accurate?"
#
# A model can have perfect discrimination but terrible calibration:
# - If you predict 80% survival and observe 40%, that's bad calibration
# - Even though you might still rank patients correctly
#
# For clinical use, you need BOTH:
# - Discrimination: to identify high-risk patients
# - Calibration: to give patients accurate probability estimates
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "rms", "ggplot2", "dplyr"))

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
clinical_data <- impute_clinical_data(raw_clinical)

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 29: Calibration of Prognostic Models\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: DISCRIMINATION VS CALIBRATION
# ===============================================================
cat("--- SECTION 1: Understanding Calibration ---\n\n")

cat("DISCRIMINATION answers: 'Can I rank patients by risk?'\n")
cat("- Measured by AUC, C-index\n")
cat("- A model with AUC=0.85 correctly orders 85% of patient pairs\n\n")

cat("CALIBRATION answers: 'Are predicted probabilities accurate?'\n")
cat("- If I predict 30% survival, do ~30% of such patients actually survive?\n")
cat("- A miscalibrated model might systematically over/under-predict\n\n")

cat("Clinical example:\n")
cat("- You tell a patient: 'Your 3-year survival probability is 60%'\n")
cat("- If calibration is poor, the true probability might be 30% or 90%\n")
cat("- This directly affects treatment decisions and patient counseling\n\n")

# ===============================================================
# SECTION 2: BUILD MODEL USING RMS PACKAGE
# ===============================================================
cat("--- SECTION 2: Building Model with rms Package ---\n\n")

# The rms package provides better tools for calibration assessment
# First, set up the data distribution for rms
dd <- datadist(clinical_data)
options(datadist = "dd")

# Build Cox model using cph (rms version of coxph)
# rms requires explicit handling of the survival object
cph_model <- cph(
  Surv(OS, Censor) ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status,
  data = clinical_data,
  x = TRUE,  # Store design matrix (needed for validation)
  y = TRUE,  # Store response (needed for validation)
  surv = TRUE  # Store survival estimates (needed for calibration)
)

cat("Cox model (rms):\n")
print(cph_model)

# ===============================================================
# SECTION 3: CALIBRATION PLOT
# ===============================================================
cat("\n--- SECTION 3: Calibration Plot ---\n\n")

# Calibration at specific time points
# We'll assess calibration at 2 years (730 days)
cal_time <- 730

cat("Assessing calibration at", cal_time, "days (2 years)\n\n")

# The calibrate function uses bootstrap resampling to assess calibration
# u = time point, b = number of bootstrap samples
set.seed(123)
cal <- calibrate(cph_model, u = cal_time, B = 200)

cat("Calibration statistics:\n")
print(cal)

# Plot calibration
ensure_plots_dir()
pdf("plots/Lesson29_Calibration_Plot.pdf", width = 8, height = 8)

plot(cal,
     main = paste("Calibration at", cal_time/365, "Years"),
     xlab = "Predicted 2-Year Survival Probability",
     ylab = "Observed 2-Year Survival Probability",
     subtitles = FALSE)

# Add reference line (perfect calibration)
abline(0, 1, lty = 2, col = "gray50")

# Add legend
legend("bottomright",
       legend = c("Apparent", "Bias-corrected", "Ideal"),
       col = c("black", "black", "gray50"),
       lty = c(1, 1, 2),
       pch = c(NA, 16, NA),
       bty = "n")

dev.off()

cat("\nCalibration plot saved to plots/Lesson29_Calibration_Plot.pdf\n\n")

cat("Interpreting the calibration plot:\n")
cat("- X-axis: What the model predicts (e.g., 60% survival)\n")
cat("- Y-axis: What actually happens (observed survival in that group)\n")
cat("- Diagonal line: Perfect calibration (predicted = observed)\n")
cat("- Points above diagonal: Model under-predicts survival (pessimistic)\n")
cat("- Points below diagonal: Model over-predicts survival (optimistic)\n\n")

# ===============================================================
# SECTION 4: CALIBRATION AT MULTIPLE TIME POINTS
# ===============================================================
cat("--- SECTION 4: Calibration Across Time Points ---\n\n")

# Check calibration at 1, 2, and 3 years using rms calibrate
time_points <- c(365, 730, 1095)
time_labels <- c("1 year", "2 years", "3 years")

cat("Running bootstrap calibration at multiple time points...\n")
cat("(Mean |error| shown for each time point)\n\n")

for (i in seq_along(time_points)) {
  cat(time_labels[i], "(", time_points[i], "days):\n", sep = "")
  cal_i <- calibrate(cph_model, u = time_points[i], B = 100)
  cat("\n")
}

cat("Interpretation:\n")
cat("- Mean |error|: Average absolute difference between predicted and observed\n")
cat("- Lower is better (0 = perfect calibration)\n")
cat("- Errors < 0.05 (5%) are generally acceptable\n")
cat("- Errors > 0.10 (10%) suggest recalibration may be needed\n\n")

# ===============================================================
# SECTION 5: CALIBRATION IN SUBGROUPS
# ===============================================================
cat("--- SECTION 5: Calibration in Clinical Subgroups ---\n\n")

cat("Models may be well-calibrated overall but miscalibrated in subgroups.\n")
cat("Always check calibration in key clinical subgroups.\n\n")

# Get predictions at 2 years
# newdata is essential: without it, survest() returns one curve for an average
# patient and every subgroup receives the same prediction.
surv_pred_2yr <- as.numeric(survest(cph_model, newdata = clinical_data, times = 730)$surv)
clinical_data$pred_2yr <- surv_pred_2yr

# Check calibration by Grade
grade_cal <- clinical_data %>%
  group_by(Grade) %>%
  summarise(
    n = n(),
    Mean_Predicted = mean(pred_2yr, na.rm = TRUE),
    # Observed 2-year survival
    Observed = {
      fit <- survfit(Surv(OS, Censor) ~ 1, data = pick(OS, Censor))
      summary(fit, times = 730)$surv
    },
    .groups = "drop"
  ) %>%
  mutate(Difference = round(Observed - Mean_Predicted, 3))

cat("Calibration by WHO Grade (2-year survival):\n\n")
print(as.data.frame(grade_cal), row.names = FALSE)

# Check calibration by IDH status
idh_cal <- clinical_data %>%
  group_by(IDH_mutation_status) %>%
  summarise(
    n = n(),
    Mean_Predicted = mean(pred_2yr, na.rm = TRUE),
    Observed = {
      fit <- survfit(Surv(OS, Censor) ~ 1, data = pick(OS, Censor))
      summary(fit, times = 730)$surv
    },
    .groups = "drop"
  ) %>%
  mutate(Difference = round(Observed - Mean_Predicted, 3))

cat("\nCalibration by IDH Status (2-year survival):\n\n")
print(as.data.frame(idh_cal), row.names = FALSE)

cat("\nInterpretation:\n")
cat("- Positive difference: Model underestimates survival (pessimistic)\n")
cat("- Negative difference: Model overestimates survival (optimistic)\n")
cat("- Large differences in subgroups may require model recalibration\n\n")

# ===============================================================
# SECTION 6: OPTIMISM-CORRECTED CALIBRATION
# ===============================================================
cat("--- SECTION 6: Why Apparent Calibration is Optimistic ---\n\n")

cat("When you assess calibration on the SAME data used to fit the model,\n")
cat("you get 'apparent' calibration - which is optimistically biased.\n\n")

cat("The calibrate() function uses bootstrap to estimate this optimism:\n")
cat("1. Fit model to bootstrap sample\n")
cat("2. Assess calibration on bootstrap sample (apparent)\n")
cat("3. Assess same model on original data (test)\n")
cat("4. Optimism = apparent - test\n")
cat("5. Corrected = original apparent - optimism\n\n")

cat("From our calibration above, the bias-corrected curve shows\n")
cat("how the model would perform on new, independent data.\n\n")

# ===============================================================
# SECTION 7: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 29 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. Calibration complements discrimination\n")
cat("   - AUC tells you about ranking ability\n")
cat("   - Calibration tells you about probability accuracy\n")
cat("   - For clinical use, you need BOTH\n\n")

cat("2. Calibration plots show predicted vs observed\n")
cat("   - Diagonal line = perfect calibration\n")
cat("   - Deviations indicate systematic bias\n\n")

cat("3. Calibration should be assessed:\n")
cat("   - At clinically relevant time points\n")
cat("   - In important subgroups\n")
cat("   - With optimism correction (bootstrap)\n\n")

cat("4. Poor calibration can be fixed:\n")
cat("   - Recalibration adjusts predictions to match observed rates\n")
cat("   - Often needed when applying models to new populations\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Patients and physicians need ACCURATE probability estimates\n")
cat("- 'Your model has AUC 0.85' doesn't help a patient understand their prognosis\n")
cat("- '60% survival at 2 years' is actionable - but only if calibrated\n")
cat("- Always report calibration alongside discrimination\n\n")
