# Compare before/after fixes
# Run this script to see how the fixes change results

source("R/utils.R")
load_required_packages(c("readxl", "dplyr", "survival", "randomForest", "caret"))

raw_data <- load_clinical_data("Data/ClinicalData.xlsx")
data <- impute_clinical_data(raw_data)

cat("\n")
cat("=" %>% rep(70) %>% paste(collapse=""), "\n")
cat("COMPARISON OF FIXES\n")
cat("=" %>% rep(70) %>% paste(collapse=""), "\n")

# ============================================================
# FIX 1: Lesson 13 - Classification logic
# ============================================================
cat("\n--- LESSON 13: 1-Year Survival Classification ---\n\n")

ml_data <- data

# OLD (BUGGY) logic
ml_data$survival_1year_OLD <- factor(

ifelse(ml_data$OS >= 365, "Alive",
        ifelse(ml_data$OS < 365 & ml_data$Censor == 1, "Deceased", "Deceased"))
)

# NEW (FIXED) logic
ml_data$survival_1year_NEW <- ifelse(
  ml_data$OS >= 365, "Alive",
  ifelse(ml_data$Censor == 1, "Deceased", NA)
)

cat("OLD logic (buggy):\n")
print(table(ml_data$survival_1year_OLD, useNA = "ifany"))

cat("\nNEW logic (fixed):\n")
print(table(ml_data$survival_1year_NEW, useNA = "ifany"))

# Show the misclassified patients
misclassified <- ml_data[ml_data$OS < 365 & ml_data$Censor == 0, c("OS", "Censor")]
cat("\nPatients misclassified as 'Deceased' by old logic (censored before 1 year):\n")
cat("Count:", nrow(misclassified), "\n")
if (nrow(misclassified) > 0) {
  cat("Their OS values (days):", head(sort(misclassified$OS), 10), "...\n")
}

# Run Random Forest with both
cat("\n--- Random Forest Comparison ---\n")

feature_cols <- c("Age", "Gender", "Grade", "IDH_mutation_status", "MGMTp_methylation_status", "PRS_type")
available_features <- intersect(feature_cols, names(ml_data))

# OLD
rf_data_old <- ml_data[, c(available_features, "survival_1year_OLD")]
rf_data_old$survival_1year_OLD <- droplevels(rf_data_old$survival_1year_OLD)
set.seed(123)
train_idx <- sample(1:nrow(rf_data_old), size = 0.7 * nrow(rf_data_old))
train_old <- rf_data_old[train_idx, ]
test_old <- rf_data_old[-train_idx, ]
rf_old <- randomForest(survival_1year_OLD ~ ., data = train_old, ntree = 500)
pred_old <- predict(rf_old, test_old)
acc_old <- mean(pred_old == test_old$survival_1year_OLD)

# NEW
rf_data_new <- ml_data[!is.na(ml_data$survival_1year_NEW), c(available_features, "survival_1year_NEW")]
rf_data_new$survival_1year_NEW <- factor(rf_data_new$survival_1year_NEW)
set.seed(123)
train_idx_new <- sample(1:nrow(rf_data_new), size = 0.7 * nrow(rf_data_new))
train_new <- rf_data_new[train_idx_new, ]
test_new <- rf_data_new[-train_idx_new, ]
rf_new <- randomForest(survival_1year_NEW ~ ., data = train_new, ntree = 500)
pred_new <- predict(rf_new, test_new)
acc_new <- mean(pred_new == test_new$survival_1year_NEW)

cat("\nOLD: n =", nrow(rf_data_old), ", Test Accuracy =", round(acc_old, 3), "\n")
cat("NEW: n =", nrow(rf_data_new), ", Test Accuracy =", round(acc_new, 3), "\n")
cat("Sample size change:", nrow(rf_data_new) - nrow(rf_data_old), "patients\n")

# ============================================================
# FIX 2: Lesson 18 - Data leakage in tertile breaks
# ============================================================
cat("\n")
cat("=" %>% rep(70) %>% paste(collapse=""), "\n")
cat("--- LESSON 18: Train/Test Data Leakage ---\n\n")

predictors <- intersect(c("Age", "Grade", "IDH_mutation_status", "MGMTp_methylation_status"), names(data))
df_complete <- data

set.seed(42)
train_indices <- sample(1:nrow(df_complete), size = 0.7 * nrow(df_complete))
train_data <- df_complete[train_indices, ]
test_data <- df_complete[-train_indices, ]

surv_obj_train <- Surv(time = train_data$OS, event = train_data$Censor)
fml <- as.formula(paste("surv_obj_train ~", paste(predictors, collapse = " + ")))
model_trained <- coxph(fml, data = train_data)

test_data$Score <- predict(model_trained, newdata = test_data, type = "lp")

# OLD (BUGGY): breaks from test set
breaks_old <- quantile(test_data$Score, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
test_data$RiskStratum_OLD <- cut(test_data$Score, breaks = breaks_old,
                                  labels = c("Low", "Medium", "High"), include.lowest = TRUE)

# NEW (FIXED): breaks from training set
train_data$Score <- predict(model_trained, newdata = train_data, type = "lp")
breaks_new <- quantile(train_data$Score, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
breaks_new_ext <- c(-Inf, breaks_new[2:3], Inf)  # Extend bounds for test data
test_data$RiskStratum_NEW <- cut(test_data$Score, breaks = breaks_new_ext,
                                  labels = c("Low", "Medium", "High"), include.lowest = TRUE)

cat("Tertile breaks comparison:\n")
cat("OLD (from test set): ", round(breaks_old, 3), "\n")
cat("NEW (from train set):", round(breaks_new, 3), "\n")

cat("\nRisk group distribution in test set:\n")
cat("OLD:\n")
print(table(test_data$RiskStratum_OLD))
cat("NEW:\n
")
print(table(test_data$RiskStratum_NEW))

# Survival comparison
surv_diff_old <- survdiff(Surv(OS, Censor) ~ RiskStratum_OLD, data = test_data)
p_old <- 1 - pchisq(surv_diff_old$chisq, df = 2)

surv_diff_new <- survdiff(Surv(OS, Censor) ~ RiskStratum_NEW, data = test_data)
p_new <- 1 - pchisq(surv_diff_new$chisq, df = 2)

cat("\nLog-rank test p-values (test set KM separation):\n")
cat("OLD (leaky):", format(p_old, digits = 4), "\n")
cat("NEW (fixed):", format(p_new, digits = 4), "\n")

if (p_new > p_old) {
  cat("\n--> P-value increased (as expected - old method was artificially optimistic)\n")
}

# ============================================================
# FIX 3: Lesson 12 - P-value extraction
# ============================================================
cat("\n")
cat("=" %>% rep(70) %>% paste(collapse=""), "\n")
cat("--- LESSON 12: P-value Extraction ---\n\n")

surv_obj <- Surv(time = data$OS, event = data$Censor)
test_var <- "Grade"  # Multi-level factor

fml <- as.formula(paste("surv_obj ~", test_var))
fit <- coxph(fml, data = data)
s <- summary(fit)

cat("For variable:", test_var, "\n\n")

cat("OLD extraction: s$waldtest['pvalue']\n")
p_old_extract <- s$waldtest["pvalue"]
cat("Result:", p_old_extract, "\n")
cat("Class:", class(p_old_extract), "\n")

cat("\nNEW extraction: s$coefficients[, 'Pr(>|z|)']\n")
p_new_extract <- s$coefficients[, "Pr(>|z|)"]
cat("Result:\n")
print(p_new_extract)

cat("\nNote: OLD gives overall Wald test p-value (single value for entire model)\n")
cat("      NEW gives per-coefficient p-values (one per factor level vs reference)\n")
cat("      For forest plots showing each term, NEW is correct.\n")

cat("\n")
cat("=" %>% rep(70) %>% paste(collapse=""), "\n")
cat("SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse=""), "\n")
cat("\n")
