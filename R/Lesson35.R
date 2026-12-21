# ===============================================================
# LESSON 35: DECISION CURVE ANALYSIS - CLINICAL UTILITY
# ===============================================================
#
# OBJECTIVE:
# To learn how to assess the clinical utility of a prognostic model
# using Decision Curve Analysis (DCA). This goes beyond discrimination
# (AUC) to answer: "Would using this model help patients?"
#
# WHY THIS MATTERS:
# A model can have high AUC but still not be useful clinically.
# DCA answers the question every clinician asks: "If I use this model
# to make treatment decisions, will my patients be better off?"
#
# DCA compares your model against:
# - Treat all patients (assume everyone is high risk)
# - Treat no patients (assume everyone is low risk)
# - The model's selective treatment approach
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "rms", "dcurves", "ggplot2", "dplyr"))

# Install dcurves if needed
if (!require("dcurves", quietly = TRUE)) {
  install.packages("dcurves", repos = "https://cloud.r-project.org")
  library(dcurves)
}

# Load development cohort
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
dev_data <- impute_clinical_data(raw_clinical)

# Load validation cohort
val_clinical <- read.delim("Data/Validation_Cohort/CGGA.mRNAseq_693_clinical.20200506.txt",
                           sep = "\t", stringsAsFactors = FALSE)
names(val_clinical) <- gsub("Censor.*", "Censor", names(val_clinical))
val_clinical$Age <- as.numeric(val_clinical$Age)
val_clinical$OS <- as.numeric(val_clinical$OS)
val_clinical$Censor <- as.numeric(val_clinical$Censor)
val_clinical$Grade <- factor(val_clinical$Grade)
val_clinical$IDH_mutation_status <- factor(val_clinical$IDH_mutation_status)
val_clinical$MGMTp_methylation_status <- factor(val_clinical$MGMTp_methylation_status)
val_data <- val_clinical[complete.cases(val_clinical[, c("OS", "Censor", "Age", "Grade",
                                                          "IDH_mutation_status", "MGMTp_methylation_status")]), ]

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 35: Decision Curve Analysis\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: THE CONCEPT OF NET BENEFIT
# ===============================================================
cat("--- SECTION 1: Understanding Decision Curves ---\n\n")

cat("The clinical question:\n")
cat("'Should I give aggressive treatment to this patient?'\n\n")

cat("Two extreme strategies:\n")
cat("1. TREAT ALL: Give aggressive treatment to everyone\n")
cat("   - Catches all high-risk patients\n")
cat("   - But overtreats low-risk patients (unnecessary toxicity)\n\n")
cat("2. TREAT NONE: Don't give aggressive treatment to anyone\n")
cat("   - No overtreatment\n")
cat("   - But misses all high-risk patients\n\n")

cat("The model-based strategy:\n")
cat("3. Use the prognostic model to select patients for treatment\n")
cat("   - Treat only those above a threshold probability\n")
cat("   - Balance: catch high-risk patients, spare low-risk ones\n\n")

cat("Net Benefit quantifies this tradeoff:\n")
cat("Net Benefit = (True Positives/N) - (False Positives/N) * w\n")
cat("where w = threshold / (1 - threshold)\n\n")

# ===============================================================
# SECTION 2: BUILD PROGNOSTIC MODELS
# ===============================================================
cat("--- SECTION 2: Building Models for Comparison ---\n\n")

# Create binary outcome: death within 2 years
dev_data$death_2yr <- ifelse(dev_data$OS <= 730 & dev_data$Censor == 1, 1,
                              ifelse(dev_data$OS > 730, 0, NA))

# Remove patients censored before 2 years (unknown outcome)
dca_data <- dev_data[!is.na(dev_data$death_2yr), ]
cat("Patients with known 2-year status:", nrow(dca_data), "\n\n")

# Model 1: Full clinical model
model_full <- glm(death_2yr ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status,
                  data = dca_data, family = binomial)

# Model 2: Simple model (Grade only)
model_simple <- glm(death_2yr ~ Grade, data = dca_data, family = binomial)

# Model 3: IDH only
model_idh <- glm(death_2yr ~ IDH_mutation_status, data = dca_data, family = binomial)

# Add predicted probabilities
dca_data$pred_full <- predict(model_full, type = "response")
dca_data$pred_simple <- predict(model_simple, type = "response")
dca_data$pred_idh <- predict(model_idh, type = "response")

cat("Model comparison (AUC for 2-year mortality):\n")
library(pROC)
auc_full <- auc(roc(dca_data$death_2yr, dca_data$pred_full, quiet = TRUE))
auc_simple <- auc(roc(dca_data$death_2yr, dca_data$pred_simple, quiet = TRUE))
auc_idh <- auc(roc(dca_data$death_2yr, dca_data$pred_idh, quiet = TRUE))

cat("Full model AUC:", round(auc_full, 3), "\n")
cat("Grade-only AUC:", round(auc_simple, 3), "\n")
cat("IDH-only AUC:", round(auc_idh, 3), "\n\n")

# ===============================================================
# SECTION 3: DECISION CURVE ANALYSIS
# ===============================================================
cat("--- SECTION 3: Decision Curve Analysis ---\n\n")

# Run DCA
dca_result <- dca(
  death_2yr ~ pred_full + pred_simple + pred_idh,
  data = dca_data,
  thresholds = seq(0.1, 0.9, by = 0.01),
  label = list(
    pred_full = "Full Clinical Model",
    pred_simple = "Grade Only",
    pred_idh = "IDH Only"
  )
)

# Plot decision curve
p_dca <- plot(dca_result, smooth = TRUE) +
  labs(
    title = "Decision Curve Analysis: 2-Year Mortality Prediction",
    subtitle = "Net benefit across treatment threshold probabilities",
    x = "Threshold Probability",
    y = "Net Benefit"
  ) +
  theme_minimal()

print(p_dca)
save_plot_both(p_dca, "Lesson35_Decision_Curve", width = 10, height = 7)

cat("Decision curve saved.\n\n")

# ===============================================================
# SECTION 4: INTERPRET THE DECISION CURVE
# ===============================================================
cat("--- SECTION 4: Interpreting the Decision Curve ---\n\n")

cat("Reading the decision curve:\n\n")
cat("X-axis: Threshold probability for treatment decision\n")
cat("  - If patient's risk > threshold → recommend aggressive treatment\n")
cat("  - Clinical question: 'At what risk level do I intervene?'\n\n")

cat("Y-axis: Net Benefit\n")
cat("  - Higher is better\n")
cat("  - Accounts for both correct and incorrect decisions\n\n")

cat("The curves:\n")
cat("  - 'All': Net benefit if you treat everyone\n")
cat("  - 'None': Net benefit if you treat no one (always 0)\n")
cat("  - Model curves: Net benefit using each model\n\n")

cat("Key interpretation:\n")
cat("  - A model is useful if its curve is ABOVE both 'All' and 'None'\n")
cat("  - The model with the highest curve at your threshold is best\n")
cat("  - If model curve = 'All' curve, the model adds nothing\n\n")

# ===============================================================
# SECTION 5: NET BENEFIT AT SPECIFIC THRESHOLDS
# ===============================================================
cat("--- SECTION 5: Net Benefit at Clinical Thresholds ---\n\n")

# Extract net benefit at specific thresholds using dca$dca tibble
nb_data <- dca_result$dca

# Common clinical thresholds
thresholds_of_interest <- c(0.3, 0.5, 0.7)

cat("Net benefit comparison at key thresholds:\n\n")

for (thresh in thresholds_of_interest) {
  cat("Threshold =", thresh, "(treat if risk >", thresh * 100, "%)\n")

  nb_at_thresh <- nb_data[abs(nb_data$threshold - thresh) < 0.01, ]

  for (model in unique(nb_at_thresh$label)) {
    nb <- nb_at_thresh$net_benefit[nb_at_thresh$label == model][1]
    cat("  ", model, ": Net benefit =", round(nb, 4), "\n")
  }
  cat("\n")
}

# ===============================================================
# SECTION 6: EXTERNAL VALIDATION DCA
# ===============================================================
cat("--- SECTION 6: Decision Curve in Validation Cohort ---\n\n")

# Prepare validation data
val_data$Grade <- factor(val_data$Grade, levels = levels(dca_data$Grade))
val_data$IDH_mutation_status <- factor(val_data$IDH_mutation_status,
                                        levels = levels(dca_data$IDH_mutation_status))
val_data$MGMTp_methylation_status <- factor(val_data$MGMTp_methylation_status,
                                             levels = levels(dca_data$MGMTp_methylation_status))

# Create 2-year outcome
val_data$death_2yr <- ifelse(val_data$OS <= 730 & val_data$Censor == 1, 1,
                              ifelse(val_data$OS > 730, 0, NA))
val_dca <- val_data[!is.na(val_data$death_2yr), ]

cat("Validation patients with known 2-year status:", nrow(val_dca), "\n\n")

# Apply development models to validation data
val_dca$pred_full <- predict(model_full, newdata = val_dca, type = "response")
val_dca$pred_simple <- predict(model_simple, newdata = val_dca, type = "response")

# Run DCA on validation
dca_val <- dca(
  death_2yr ~ pred_full + pred_simple,
  data = val_dca,
  thresholds = seq(0.1, 0.9, by = 0.01),
  label = list(
    pred_full = "Full Clinical Model",
    pred_simple = "Grade Only"
  )
)

p_dca_val <- plot(dca_val, smooth = TRUE) +
  labs(
    title = "Decision Curve: External Validation (n = " %>% paste0(nrow(val_dca), ")"),
    subtitle = "Net benefit in independent cohort",
    x = "Threshold Probability",
    y = "Net Benefit"
  ) +
  theme_minimal()

print(p_dca_val)
save_plot_both(p_dca_val, "Lesson35_Decision_Curve_Validation", width = 10, height = 7)

# ===============================================================
# SECTION 7: CLINICAL INTERPRETATION
# ===============================================================
cat("\n--- SECTION 7: Clinical Interpretation ---\n\n")

cat("Example clinical scenario:\n\n")
cat("You're deciding whether to give a patient aggressive chemotherapy.\n")
cat("The treatment has significant side effects but may prolong survival.\n\n")

cat("If your threshold is 50% (treat if >50% chance of death in 2 years):\n")
cat("- Using 'Treat All': You give chemo to everyone, including low-risk patients\n")
cat("- Using the model: You selectively treat high-risk patients\n")
cat("- Net benefit difference = patients helped by using the model\n\n")

cat("The decision curve shows:\n")
cat("- At what thresholds is the model useful?\n")
cat("- How much benefit does it provide over treat-all/treat-none?\n")
cat("- Does the benefit persist in external validation?\n\n")

# ===============================================================
# SECTION 8: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 35 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. AUC tells you about ranking, not clinical utility\n")
cat("   - A model with AUC 0.75 might not help decision-making\n")
cat("   - DCA directly measures decision-making value\n\n")

cat("2. Net benefit depends on threshold\n")
cat("   - Different clinical contexts have different thresholds\n")
cat("   - A model might be useful at some thresholds but not others\n\n")

cat("3. Compare against treat-all and treat-none\n")
cat("   - Model must beat BOTH to be clinically useful\n")
cat("   - If model = treat-all, it's just predicting 'everyone is high risk'\n\n")

cat("4. Validate DCA externally\n")
cat("   - Clinical utility should generalize to new patients\n")
cat("   - Report DCA in both development and validation cohorts\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Answers: 'Should I use this model in my clinic?'\n")
cat("- Required by TRIPOD guidelines for prediction model reporting\n")
cat("- Increasingly expected in high-impact clinical journals\n")
cat("- Directly relevant to shared decision-making with patients\n\n")
