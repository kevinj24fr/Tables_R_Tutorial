# ===============================================================
# LESSON 30: BOOTSTRAP INTERNAL VALIDATION
# ===============================================================
#
# OBJECTIVE:
# To learn how to obtain optimism-corrected performance estimates
# using bootstrap resampling - a more sophisticated alternative to
# simple train/test splits.
#
# WHY THIS MATTERS:
# In Lesson 18, we used a 70/30 train-test split. But:
# - With fewer than 300 complete cases, the test set has under 100 patients
# - Results vary substantially depending on which patients end up in test set
# - We're "wasting" 30% of our data for training
#
# Bootstrap validation solves these problems:
# - Uses ALL data for model development
# - Provides stable, optimism-corrected estimates
# - Gives confidence intervals for performance metrics
# - The gold standard for internal validation in clinical prediction models
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "rms", "ggplot2", "dplyr"))

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
# Use complete cases for train/test work. Imputing before the split would let
# information from test patients shape the training data.
clinical_data <- as.data.frame(filter_complete_cases(raw_clinical, c("OS", "Censor", "Age", "Gender", "Grade",
  "IDH_mutation_status", "MGMTp_methylation_status")))

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 30: Bootstrap Internal Validation\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: THE PROBLEM WITH TRAIN-TEST SPLITS
# ===============================================================
cat("--- SECTION 1: Limitations of Train-Test Splits ---\n\n")

cat("In Lesson 18, we used a 70/30 split:\n")
cat("- Training:", floor(0.7 * nrow(clinical_data)), "patients\n")
cat("- Testing:", nrow(clinical_data) - floor(0.7 * nrow(clinical_data)), "patients\n\n")

cat("Problems with this approach:\n")
cat("1. Small test set → unstable performance estimates\n")
cat("2. Results depend on random seed (different split = different results)\n")
cat("3. We 'waste' 30% of data - not used for model fitting\n")
cat("4. Single split doesn't capture variability in performance\n\n")

# Demonstrate instability
cat("Demonstration: C-index varies with different random splits\n\n")

predictors <- c("Age", "Grade", "IDH_mutation_status", "MGMTp_methylation_status")
fml <- as.formula(paste("Surv(OS, Censor) ~", paste(predictors, collapse = " + ")))

c_indices <- numeric(20)
for (i in 1:20) {
  set.seed(i)
  train_idx <- sample(1:nrow(clinical_data), size = 0.7 * nrow(clinical_data))
  train <- clinical_data[train_idx, ]
  test <- clinical_data[-train_idx, ]

  model <- coxph(fml, data = train)
  # Predict on test set
  lp <- predict(model, newdata = test, type = "lp")
  # Calculate C-index on test set
  # c_index() treats a higher score as higher risk (see R/utils.R)
  c_indices[i] <- c_index(test$OS, test$Censor, lp)
}

cat("C-index across 20 different random splits:\n")
cat("Mean:", round(mean(c_indices), 3), "\n")
cat("SD:", round(sd(c_indices), 3), "\n")
cat("Range:", round(min(c_indices), 3), "-", round(max(c_indices), 3), "\n")
cat("Spread:", round(max(c_indices) - min(c_indices), 3), "\n\n")

cat("This ~", round((max(c_indices) - min(c_indices)) * 100), "% variation is purely due to which patients\n")
cat("happened to end up in the test set - not a property of the model!\n\n")

# ===============================================================
# SECTION 2: HOW BOOTSTRAP VALIDATION WORKS
# ===============================================================
cat("--- SECTION 2: The Bootstrap Validation Algorithm ---\n\n")

cat("Bootstrap validation steps:\n\n")
cat("For each of B bootstrap iterations (typically 200-500):\n")
cat("  1. Draw a bootstrap sample (n patients WITH replacement)\n")
cat("  2. Fit the model to the bootstrap sample\n")
cat("  3. Evaluate performance on bootstrap sample (apparent performance)\n")
cat("  4. Evaluate SAME model on original data (test performance)\n")
cat("  5. Optimism = apparent - test\n\n")
cat("Final: Corrected = Original apparent - Average(Optimism)\n\n")

cat("Why this works:\n")
cat("- Bootstrap sample mimics 'training data' (has some overlap with original)\n")
cat("- Original data mimics 'new patients' for the bootstrap model\n")
cat("- Quantifies how much apparent performance overestimates true performance\n")
cat("- Uses ALL data efficiently\n\n")

# ===============================================================
# SECTION 3: BOOTSTRAP VALIDATION WITH RMS
# ===============================================================
cat("--- SECTION 3: Running Bootstrap Validation ---\n\n")

# Set up rms data distribution
dd <- datadist(clinical_data)
options(datadist = "dd")

# Fit model using rms
cph_model <- cph(
  Surv(OS, Censor) ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status,
  data = clinical_data,
  x = TRUE,
  y = TRUE,
  surv = TRUE
)

cat("Original model:\n")
print(cph_model)

# Run bootstrap validation
cat("\nRunning bootstrap validation (B=200)...\n")
cat("(This may take a minute)\n\n")

set.seed(42)
val <- validate(cph_model, B = 200)

cat("Bootstrap validation results:\n\n")
print(val)

cat("\nKey metrics explained:\n")
cat("- Dxy: Somers' D (= 2*(C-index - 0.5))\n")
cat("- R2: Explained variation\n")
cat("- Slope: Calibration slope (1 = perfect)\n")
cat("- index.orig: Apparent performance (on training data)\n")
cat("- training: Mean performance on bootstrap samples\n")
cat("- test: Mean performance on original data (from bootstrap models)\n")
cat("- optimism: training - test (how much we overfit)\n")
cat("- index.corrected: index.orig - optimism (honest estimate)\n\n")

# ===============================================================
# SECTION 4: INTERPRET THE RESULTS
# ===============================================================
cat("--- SECTION 4: Interpreting Bootstrap Results ---\n\n")

# Extract key values
dxy_orig <- val["Dxy", "index.orig"]
dxy_corrected <- val["Dxy", "index.corrected"]
optimism <- val["Dxy", "optimism"]

c_orig <- (dxy_orig / 2) + 0.5
c_corrected <- (dxy_corrected / 2) + 0.5

cat("C-index interpretation:\n")
cat("- Apparent C-index:", round(c_orig, 3), "\n")
cat("- Optimism:", round(optimism / 2, 3), "\n")
cat("- Corrected C-index:", round(c_corrected, 3), "\n\n")

cat("The optimism of", round(optimism / 2 * 100, 1), "% means our apparent performance\n")
cat("overestimates by this amount due to fitting and evaluating on same data.\n\n")

# Calibration slope
slope_orig <- val["Slope", "index.orig"]
slope_corrected <- val["Slope", "index.corrected"]

cat("Calibration slope interpretation:\n")
cat("- Apparent slope:", round(slope_orig, 3), "(always 1.0 on training data)\n")
cat("- Corrected slope:", round(slope_corrected, 3), "\n")
cat("- A slope <1 means predictions are too extreme (need shrinkage)\n\n")

# ===============================================================
# SECTION 5: COMPARE TO TRAIN-TEST SPLIT
# ===============================================================
cat("--- SECTION 5: Bootstrap vs Train-Test Split ---\n\n")

comparison <- data.frame(
  Method = c("Single 70/30 split", "20 random splits (mean±SD)", "Bootstrap (optimism-corrected)"),
  C_index = c(
    round(c_indices[1], 3),
    paste0(round(mean(c_indices), 3), "±", round(sd(c_indices), 3)),
    round(c_corrected, 3)
  )
)

cat("Performance estimates by validation method:\n\n")
print(comparison, row.names = FALSE)

cat("\nKey observations:\n")
cat("1. Single split is arbitrary - could have been", round(min(c_indices), 3), "or", round(max(c_indices), 3), "\n")
cat("2. Bootstrap gives a stable, reproducible estimate\n")
cat("3. Bootstrap estimate often close to mean of many splits\n")
cat("4. Bootstrap also gives calibration slope (shrinkage needed)\n\n")

# ===============================================================
# SECTION 6: VISUALIZE BOOTSTRAP DISTRIBUTION
# ===============================================================
cat("--- SECTION 6: Bootstrap Distribution of Performance ---\n\n")

# Re-run to get individual bootstrap estimates for visualization
set.seed(42)
boot_cindex <- numeric(200)

for (i in 1:200) {
  # Bootstrap sample
  boot_idx <- sample(1:nrow(clinical_data), replace = TRUE)
  boot_data <- clinical_data[boot_idx, ]

  # Fit to bootstrap sample
  boot_model <- tryCatch({
    coxph(fml, data = boot_data)
  }, error = function(e) NULL)

  if (!is.null(boot_model)) {
    # Evaluate on original data (mimics new data)
    lp_orig <- predict(boot_model, newdata = clinical_data, type = "lp")
    boot_cindex[i] <- c_index(clinical_data$OS, clinical_data$Censor, lp_orig)
  }
}

# Plot distribution
boot_df <- data.frame(C_index = boot_cindex[boot_cindex > 0])

p_boot <- ggplot(boot_df, aes(x = C_index)) +
  geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7, color = "white") +
  geom_vline(xintercept = c_corrected, color = "red", linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = c_orig, color = "darkgreen", linetype = "dotted", linewidth = 1) +
  annotate("text", x = c_corrected - 0.01, y = Inf, label = "Corrected", vjust = 2, color = "red") +
  annotate("text", x = c_orig + 0.01, y = Inf, label = "Apparent", vjust = 2, color = "darkgreen") +
  labs(
    title = "Bootstrap Distribution of Test Set C-index",
    subtitle = "Each bar represents performance of a bootstrap model on original data",
    x = "C-index",
    y = "Count"
  ) +
  theme_minimal()

print(p_boot)
save_plot_both(p_boot, "Lesson30_Bootstrap_Distribution")

cat("Plot saved. The distribution shows the variability in performance\n")
cat("we'd expect if we repeatedly fit this model to similar samples.\n\n")

# ===============================================================
# SECTION 7: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 30 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. Train-test splits are unstable\n")
cat("   - Small test sets → high variability\n")
cat("   - Results depend on random seed\n")
cat("   - 'Wastes' data that could improve the model\n\n")

cat("2. Bootstrap validation is the gold standard\n")
cat("   - Uses all data efficiently\n")
cat("   - Provides optimism-corrected estimates\n")
cat("   - Quantifies overfitting directly\n\n")

cat("3. The rms package makes this easy\n")
cat("   - validate() function handles everything\n")
cat("   - Returns discrimination AND calibration metrics\n")
cat("   - Standard in clinical prediction modeling\n\n")

cat("4. Always report optimism-corrected performance\n")
cat("   - Apparent performance is biased\n")
cat("   - Corrected estimates are more honest\n")
cat("   - Reviewers expect this in clinical papers\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Internal validation is required before clinical use\n")
cat("- Bootstrap is accepted by TRIPOD guidelines for prediction models\n")
cat("- The calibration slope tells you if shrinkage is needed\n")
cat("- External validation (new data) is still the ultimate test\n\n")

cat("This model's corrected C-index:", round(c_corrected, 3), "\n")
cat("Calibration slope:", round(slope_corrected, 3), "\n")
