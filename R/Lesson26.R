# Lesson 26: Clinical and Prognostic Characterization of Transcriptomic Subtypes
#
# OBJECTIVE:
# To integrate the transcriptomic subtypes discovered in Lesson 24 with clinical data.
# This lesson will assess the prognostic significance of the subtypes and explore their
# association with key clinical variables.
#
# REQUIRED PACKAGES:
# - survival: For survival analysis (Kaplan-Meier, Cox models).
# - survminer: For visualizing survival curves.
# - ggplot2: For creating association plots.
# - gtsummary: For creating publication-quality summary tables.
#
# DATA INPUT:
# - Main clinical data from 'Data/ClinicalData.xlsx'.
# - Transcriptomic subtype assignments from 'Data/transcriptomic_subtypes.RData' (generated in Lesson 24).
#
# OUTPUT:
# - Kaplan-Meier plot comparing survival across subtypes (saved to 'plots/').
# - Forest plot of a multivariable Cox model (saved to 'plots/').
# - A summary 'Table 1' comparing clinical features across subtypes (printed to console).

# --- 1. SETUP ---

# Clear environment
rm(list = ls())

# Load required packages
source("R/utils.R")
load_required_packages(c("survival", "survminer", "ggplot2", "gtsummary"))

# Load clinical data
clinical_data <- load_clinical_data("Data/ClinicalData.xlsx")

# Load transcriptomic subtype data (ASSUMPTION: generated from Lesson 24)
subtype_file <- "Data/transcriptomic_subtypes.RData"
if (file.exists(subtype_file)) {
  load(subtype_file) # This should load a 'subtypes' object
} else {
  stop("Subtype data file not found. Please run Lesson 24 first to generate it.")
}

# Ensure the plots directory exists
ensure_plots_dir()

# --- 2. DATA INTEGRATION ---

# Merge with clinical data
# The clinical data uses 'CGGA_ID' as the sample identifier
# Detect the ID column in subtypes data (could be 'CGGA_ID', 'SampleID', or 'Sample')
id_col_options <- c("CGGA_ID", "SampleID", "Sample")
subtype_id_col <- intersect(id_col_options, names(subtypes))[1]

if (is.na(subtype_id_col)) {
  stop("Could not find sample ID column in subtypes data. Expected one of: ", paste(id_col_options, collapse = ", "))
}

# Rename for consistent merge
if (subtype_id_col != "CGGA_ID") {
  subtypes$CGGA_ID <- subtypes[[subtype_id_col]]
}

integrated_data <- merge(clinical_data, subtypes, by = "CGGA_ID")

# A subtype with a handful of patients cannot support a survival curve or a
# hazard ratio. Report its size, then leave it out of the comparison.
print(table(integrated_data$Subtype))
subtype_n <- table(integrated_data$Subtype)
integrated_data <- integrated_data[integrated_data$Subtype %in% names(subtype_n)[subtype_n >= 10], ]

# Use the largest subtype as the reference group.
integrated_data$Subtype <- factor(integrated_data$Subtype)
integrated_data$Subtype <- relevel(integrated_data$Subtype, ref = names(which.max(table(integrated_data$Subtype))))

cat("Data integration complete.\n")
cat("Number of patients with both clinical and subtype data: ", nrow(integrated_data), "\n")


# --- 3. PROGNOSTIC SIGNIFICANCE (SURVIVAL ANALYSIS) ---

cat("\n--- Performing Survival Analysis ---\n")

# Filter for necessary columns and complete cases
survival_data <- filter_complete_cases(integrated_data, c("OS", "Censor", "Subtype"))
survival_data <- droplevels(survival_data)

# Fit Kaplan-Meier model
surv_object <- Surv(time = survival_data$OS, event = survival_data$Censor)
fit_km <- survfit(surv_object ~ Subtype, data = survival_data)

# Calculate p-value from log-rank test
surv_diff <- survdiff(surv_object ~ Subtype, data = survival_data)
p_value <- 1 - pchisq(surv_diff$chisq, length(surv_diff$n) - 1)
p_value_text <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))

# Visualize Kaplan-Meier curves
p_km <- ggsurvplot(
  fit_km,
  data = survival_data,
  pval = p_value_text,
  pval.coord = c(50, 0.9),
  risk.table = TRUE,
  legend.title = "Transcriptomic Subtype",
  legend.labs = levels(survival_data$Subtype),
  palette = "jco",
  xlab = "Time (days)",
  ylab = "Overall Survival Probability",
  title = "Prognostic Significance of Transcriptomic Subtypes",
  ggtheme = clinical_theme()
)

# Save the plot
save_plot_both(p_km$plot, "Lesson26_KM_by_Subtype")
cat("Kaplan-Meier analysis complete. Plot saved.\n")


# --- 4. CLINICAL ASSOCIATION ANALYSIS (SUMMARY TABLE) ---

cat("\n--- Generating Clinical Association Table ---\n")

# Select relevant columns for the summary table
table_data <- integrated_data[, c("Subtype", "Age", "Gender", "Grade", "IDH_mutation_status", "MGMTp_methylation_status")]

# Create the summary table using gtsummary
tbl_summary <-
  tbl_summary(
    table_data,
    by = Subtype, # Stratify by transcriptomic subtype
    label = list(
      Age ~ "Age (Years)",
      Gender ~ "Gender",
      Grade ~ "WHO Grade",
      IDH_mutation_status ~ "IDH Status",
      MGMTp_methylation_status ~ "MGMTp Methylation"
    )
  ) %>%
  add_p() %>% # Add p-values for comparisons
  add_overall() %>% # Add an overall summary column
  modify_caption("**Table 1: Clinical Characteristics by Transcriptomic Subtype**") %>%
  bold_labels()

# Print the table to the console
print(tbl_summary)
cat("Summary table generated.\n")

# --- 5. MULTIVARIABLE COX ANALYSIS (INDEPENDENT PROGNOSTIC VALUE) ---

cat("\n--- Performing Multivariable Cox Analysis ---\n")

# Prepare data for Cox model
required_cols <- c("OS", "Censor", "Subtype", "Age", "Grade", "IDH_mutation_status", "MGMTp_methylation_status")
cox_data <- filter_complete_cases(integrated_data, required_cols)
cox_data <- droplevels(cox_data)

# Fit the multivariable Cox model
cox_model <- coxph(
  Surv(OS, Censor) ~ Subtype + Age + Grade + IDH_mutation_status + MGMTp_methylation_status,
  data = cox_data
)

# Visualize the model with a forest plot
print(summary(cox_model))

p_forest <- plot_cox_forest(cox_table(cox_model), "Hazard Ratios by Subtype, Adjusted (Reference: Proneural)")

# Save the forest plot
save_plot_both(p_forest, "Lesson26_Multivariable_Forest_Plot", width = 10, height = 6)
cat("Multivariable Cox analysis complete. Forest plot saved.\n")


# --- 6. CLEANUP ---
print_session_info()
cat("\nLesson 26 script finished successfully.\n")
