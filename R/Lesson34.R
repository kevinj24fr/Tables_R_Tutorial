# ===============================================================
# LESSON 34: NOMOGRAM - VISUAL RISK PREDICTION TOOL
# ===============================================================
#
# OBJECTIVE:
# To learn how to create a nomogram - a visual representation of a
# prognostic model that allows clinicians to calculate patient risk
# by hand. Includes external validation on an independent cohort.
#
# WHY THIS MATTERS:
# Nomograms are the standard way to present prognostic models in
# clinical papers. They translate abstract model coefficients into
# an intuitive visual tool that clinicians can use at the bedside.
#
# A nomogram shows:
# - Points assigned to each predictor value
# - Total points → predicted probability
# - No computer needed for risk calculation
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "rms", "survminer", "ggplot2", "dplyr"))

# Load development cohort
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
dev_data <- impute_clinical_data(raw_clinical)

# Load validation cohort (693 patients)
val_clinical <- read.delim(validation_file("CGGA.mRNAseq_693_clinical.20200506.txt"),
                           sep = "\t", stringsAsFactors = FALSE)

# Standardize column names in validation data
names(val_clinical) <- gsub("Censor.*", "Censor", names(val_clinical))
names(val_clinical) <- gsub("Radio_status.*", "Radio_status", names(val_clinical))
names(val_clinical) <- gsub("Chemo_status.*", "Chemo_status", names(val_clinical))

# Convert to proper types
val_clinical$Age <- as.numeric(val_clinical$Age)
val_clinical$OS <- as.numeric(val_clinical$OS)
val_clinical$Censor <- as.numeric(val_clinical$Censor)
val_clinical$Grade <- factor(val_clinical$Grade)
val_clinical$IDH_mutation_status <- factor(val_clinical$IDH_mutation_status)
val_clinical$MGMTp_methylation_status <- factor(val_clinical$MGMTp_methylation_status)

# Remove patients with missing key variables
val_data <- val_clinical[complete.cases(val_clinical[, c("OS", "Censor", "Age", "Grade",
                                                          "IDH_mutation_status", "MGMTp_methylation_status")]), ]

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 34: Nomogram for Prognostic Prediction\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("Development cohort:", nrow(dev_data), "patients\n")
cat("Validation cohort:", nrow(val_data), "patients\n\n")

# ===============================================================
# SECTION 1: BUILD THE PROGNOSTIC MODEL
# ===============================================================
cat("--- SECTION 1: Building Prognostic Model ---\n\n")

# Set up rms data distribution
dd <- datadist(dev_data)
options(datadist = "dd")

# Build Cox model using cph (required for nomogram)
cph_model <- cph(
  Surv(OS, Censor) ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status,
  data = dev_data,
  x = TRUE,
  y = TRUE,
  surv = TRUE,
  time.inc = 730  # 2-year survival
)

cat("Cox model (development cohort):\n")
print(cph_model)

# ===============================================================
# SECTION 2: CREATE THE NOMOGRAM
# ===============================================================
cat("\n--- SECTION 2: Creating Nomogram ---\n\n")

# Define survival function for nomogram
surv_func <- Survival(cph_model)

# Create nomogram
# fun = survival probability at specified times
# funlabel = label for the probability scale
nom <- nomogram(
  cph_model,
  fun = list(
    function(x) surv_func(365, x),   # 1-year survival
    function(x) surv_func(730, x),   # 2-year survival
    function(x) surv_func(1095, x)   # 3-year survival
  ),
  funlabel = c("1-Year Survival", "2-Year Survival", "3-Year Survival"),
  lp = TRUE,  # Show linear predictor
  maxscale = 100  # Points scale 0-100
)

cat("Nomogram created.\n\n")

# Plot and save nomogram
ensure_plots_dir()
pdf("plots/Lesson34_Nomogram.pdf", width = 10, height = 8)
plot(nom, xfrac = 0.3, cex.axis = 0.8, cex.var = 1,
     main = "Prognostic Nomogram for Glioma Survival")
dev.off()

# Also save as PNG
png("plots/Lesson34_Nomogram.png", width = 1200, height = 900, res = 120)
plot(nom, xfrac = 0.3, cex.axis = 0.8, cex.var = 1,
     main = "Prognostic Nomogram for Glioma Survival")
dev.off()

cat("Nomogram saved to plots/Lesson34_Nomogram.pdf\n\n")

cat("How to use the nomogram:\n")
cat("1. Find each predictor value on its axis\n")
cat("2. Draw a line up to the 'Points' axis\n")
cat("3. Sum all points to get 'Total Points'\n")
cat("4. Draw a line down from Total Points to survival probability\n\n")

# ===============================================================
# SECTION 3: INTERNAL VALIDATION
# ===============================================================
cat("--- SECTION 3: Internal Validation (Bootstrap) ---\n\n")

set.seed(42)
val_internal <- validate(cph_model, B = 200)

cat("Bootstrap validation (n = 200):\n")
print(val_internal)

# Extract C-index
dxy_corrected <- val_internal["Dxy", "index.corrected"]
c_index_internal <- (dxy_corrected / 2) + 0.5

cat("\nOptimism-corrected C-index:", round(c_index_internal, 3), "\n")

# Calibration
cat("\nCalibration at 2 years:\n")
cal_internal <- calibrate(cph_model, u = 730, B = 200)
print(cal_internal)

# Plot calibration
pdf("plots/Lesson34_Calibration_Internal.pdf", width = 7, height = 7)
plot(cal_internal, main = "Internal Calibration (2-Year Survival)")
dev.off()

# ===============================================================
# SECTION 4: EXTERNAL VALIDATION
# ===============================================================
cat("\n--- SECTION 4: External Validation (n =", nrow(val_data), ") ---\n\n")

# Apply model to validation cohort
# First need to ensure factor levels match
val_data$Grade <- factor(val_data$Grade, levels = levels(dev_data$Grade))
val_data$IDH_mutation_status <- factor(val_data$IDH_mutation_status,
                                        levels = levels(dev_data$IDH_mutation_status))
val_data$MGMTp_methylation_status <- factor(val_data$MGMTp_methylation_status,
                                             levels = levels(dev_data$MGMTp_methylation_status))

# Predict linear predictor in validation cohort
val_data$lp <- predict(cph_model, newdata = val_data, type = "lp")

# Calculate C-index in validation cohort
# Note: reverse=TRUE because higher lp means higher hazard (worse prognosis)
surv_val <- Surv(val_data$OS, val_data$Censor)
c_index_external <- survival::concordance(surv_val ~ val_data$lp, reverse = TRUE)$concordance

cat("External validation C-index:", round(c_index_external, 3), "\n\n")

# Calibration in validation cohort
# Divide into risk groups and compare predicted vs observed
val_data$risk_group <- cut(val_data$lp,
                            breaks = quantile(val_data$lp, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE),
                            labels = c("Q1 (Low)", "Q2", "Q3", "Q4 (High)"),
                            include.lowest = TRUE)

cat("Survival by risk quartile (external validation):\n")
fit_val <- survfit(Surv(OS, Censor) ~ risk_group, data = val_data)
print(fit_val, print.rmean = TRUE)

# KM plot for validation cohort
p_km_val <- ggsurvplot(
  fit_val,
  data = val_data,
  pval = TRUE,
  risk.table = TRUE,
  legend.title = "Risk Group",
  palette = c("forestgreen", "gold", "orange", "firebrick"),
  title = "External Validation: Survival by Nomogram Risk Quartile",
  xlab = "Time (days)"
)

print(p_km_val)
pdf("plots/Lesson34_KM_External_Validation.pdf", width = 9, height = 7)
print(p_km_val)
dev.off()

# ===============================================================
# SECTION 5: COMPARE INTERNAL VS EXTERNAL PERFORMANCE
# ===============================================================
cat("\n--- SECTION 5: Performance Summary ---\n\n")

performance_table <- data.frame(
  Metric = c("C-index", "Sample Size"),
  Development = c(round(c_index_internal, 3), nrow(dev_data)),
  External_Validation = c(round(c_index_external, 3), nrow(val_data))
)

cat("Model Performance:\n\n")
print(performance_table, row.names = FALSE)

cat("\nInterpretation:\n")
if (c_index_external >= c_index_internal - 0.05) {
  cat("- External C-index is similar to internal → model generalizes well\n")
} else {
  cat("- External C-index dropped → some overfitting or population differences\n")
}

# ===============================================================
# SECTION 5B: DOES 1p/19q IMPROVE THE MODEL?
# ===============================================================
# The WHO 2021 classification separates oligodendroglioma (IDH-mutant, 1p/19q
# codeleted) from IDH-mutant astrocytoma. Replacing IDH status with this
# three-level type should help. We test that in BOTH cohorts, on the same
# complete cases for both models.
cat("\n--- SECTION 5B: Adding 1p/19q Codeletion ---\n\n")

codel_col <- grep("1p19q", names(val_data), value = TRUE)
val_data$Glioma_type <- classify_glioma(val_data$IDH_mutation_status,
                                        ifelse(val_data[[codel_col]] %in% c("Codel", "Non-codel"),
                                               val_data[[codel_col]], NA))
type_vars <- c("OS", "Censor", "Age", "Grade", "Glioma_type", "MGMTp_methylation_status")
dev_cc <- as.data.frame(filter_complete_cases(raw_clinical, type_vars))
val_cc <- filter_complete_cases(val_data, type_vars)

m_idh <- coxph(Surv(OS, Censor) ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status, data = dev_cc)
m_type <- coxph(Surv(OS, Censor) ~ Age + Grade + Glioma_type + MGMTp_methylation_status, data = dev_cc)
cat("Likelihood ratio test in the development cohort:\n")
print(anova(m_idh, m_type))

type_table <- data.frame(
  Model = c("IDH status", "IDH + 1p/19q type"),
  Development_C = round(c(c_index(dev_cc$OS, dev_cc$Censor, predict(m_idh, type = "lp")),
                          c_index(dev_cc$OS, dev_cc$Censor, predict(m_type, type = "lp"))), 3),
  External_C = round(c(c_index(val_cc$OS, val_cc$Censor, predict(m_idh, val_cc, type = "lp")),
                       c_index(val_cc$OS, val_cc$Censor, predict(m_type, val_cc, type = "lp"))), 3)
)
print(type_table, row.names = FALSE)
cat("\nA tiny p-value in development is not the same as better prediction in new patients.\n")
cat("1p/19q is still required to classify the tumor; that is a separate question from the C-index.\n")

# ===============================================================
# SECTION 6: SUMMARY
# ===============================================================
cat("\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 34 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. Nomograms translate models into visual tools\n")
cat("   - Points assigned to each predictor\n")
cat("   - Sum points → predicted survival probability\n")
cat("   - No computer needed at bedside\n\n")

cat("2. Internal validation quantifies optimism\n")
cat("   - Bootstrap gives honest performance estimates\n")
cat("   - Calibration shows if predictions are accurate\n\n")

cat("3. External validation is the gold standard\n")
cat("   - Tests generalizability to new patients\n")
cat("   - C-index drop indicates population differences or overfitting\n")
cat("   - Essential before clinical implementation\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Nomograms are standard in clinical oncology papers\n")
cat("- AJCC staging increasingly includes nomogram-based tools\n")
cat("- Enables personalized risk communication with patients\n")
cat("- External validation required for clinical adoption\n\n")

cat("This model:\n")
cat("- Internal C-index:", round(c_index_internal, 3), "\n")
cat("- External C-index:", round(c_index_external, 3), "\n")
