# ===============================================================
# LESSON 31: PROPENSITY SCORE MATCHING FOR TREATMENT COMPARISONS
# ===============================================================
#
# OBJECTIVE:
# To learn how to use propensity score matching to reduce confounding
# when comparing treatments in observational data.
#
# WHY THIS MATTERS:
# In Lessons 15-16, we compared outcomes between treated and untreated
# patients using naive survival analysis. But this is problematic:
# - Sicker patients are more likely to receive treatment (confounding by indication)
# - Older patients might be less likely to receive aggressive treatment
# - IDH-wildtype patients might receive different treatment protocols
#
# Without adjustment, we can't tell if differences in outcomes are due to:
# - The treatment itself, or
# - Pre-existing differences between treated and untreated groups
#
# Propensity score matching creates comparable groups by matching
# treated patients to similar untreated patients.
# ===============================================================

# SECTION 0: SETUP
source("R/utils.R")
load_required_packages(c("survival", "survminer", "MatchIt", "cobalt", "ggplot2", "dplyr", "tableone"))

# Load data
raw_clinical <- load_clinical_data("Data/ClinicalData.xlsx")
clinical_data <- impute_clinical_data(raw_clinical)

cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 31: Propensity Score Matching\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

# ===============================================================
# SECTION 1: THE CONFOUNDING PROBLEM
# ===============================================================
cat("--- SECTION 1: Why Naive Comparisons Are Misleading ---\n\n")

# Create treatment indicator (chemotherapy)
clinical_data$Treatment <- factor(clinical_data$Chemo_status,
                                   levels = c(0, 1),
                                   labels = c("No Chemo", "Chemo"))

cat("Treatment distribution:\n")
print(table(clinical_data$Treatment))
cat("\n")

# Show baseline imbalance
cat("Baseline characteristics by treatment group:\n\n")

# Simple comparison of key variables
baseline_vars <- c("Age", "Grade", "IDH_mutation_status", "MGMTp_methylation_status")

for (var in baseline_vars) {
  if (var == "Age") {
    cat(var, ":\n")
    cat("  No Chemo: mean =", round(mean(clinical_data$Age[clinical_data$Treatment == "No Chemo"], na.rm = TRUE), 1), "\n")
    cat("  Chemo: mean =", round(mean(clinical_data$Age[clinical_data$Treatment == "Chemo"], na.rm = TRUE), 1), "\n\n")
  } else {
    cat(var, ":\n")
    tbl <- table(clinical_data[[var]], clinical_data$Treatment)
    print(round(prop.table(tbl, margin = 2) * 100, 1))
    cat("\n")
  }
}

cat("These imbalances mean treated and untreated groups are NOT comparable.\n")
cat("Any survival difference could be due to these baseline differences.\n\n")

# ===============================================================
# SECTION 2: WHAT IS A PROPENSITY SCORE?
# ===============================================================
cat("--- SECTION 2: Understanding Propensity Scores ---\n\n")

cat("The propensity score is the probability of receiving treatment,\n")
cat("given the observed baseline characteristics.\n\n")

cat("P(Treatment | Age, Grade, IDH, MGMT) = propensity score\n\n")

cat("Why it works:\n")
cat("- Patients with similar propensity scores have similar characteristics\n")
cat("- Matching on propensity score balances ALL included covariates\n")
cat("- Creates 'pseudo-randomized' comparison groups\n")
cat("- Mimics what a randomized trial would have produced\n\n")

# ===============================================================
# SECTION 3: ESTIMATE PROPENSITY SCORES
# ===============================================================
cat("--- SECTION 3: Estimating Propensity Scores ---\n\n")

# Prepare data - need numeric treatment for modeling
clinical_data$Treatment_num <- as.numeric(clinical_data$Treatment == "Chemo")

# Fit propensity score model (logistic regression)
ps_formula <- Treatment_num ~ Age + Grade + IDH_mutation_status + MGMTp_methylation_status

ps_model <- glm(ps_formula, data = clinical_data, family = binomial)

cat("Propensity score model (logistic regression):\n\n")
print(summary(ps_model))

# Add propensity scores to data
clinical_data$ps <- predict(ps_model, type = "response")

cat("\nPropensity score distribution:\n")
cat("No Chemo: mean =", round(mean(clinical_data$ps[clinical_data$Treatment == "No Chemo"]), 3),
    ", SD =", round(sd(clinical_data$ps[clinical_data$Treatment == "No Chemo"]), 3), "\n")
cat("Chemo: mean =", round(mean(clinical_data$ps[clinical_data$Treatment == "Chemo"]), 3),
    ", SD =", round(sd(clinical_data$ps[clinical_data$Treatment == "Chemo"]), 3), "\n\n")

# Plot propensity score distributions
p_ps <- ggplot(clinical_data, aes(x = ps, fill = Treatment)) +
  geom_density(alpha = 0.5) +
  labs(
    title = "Propensity Score Distribution by Treatment Group",
    subtitle = "Overlap indicates matchable patients",
    x = "Propensity Score (Probability of Receiving Chemo)",
    y = "Density"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("steelblue", "firebrick"))

print(p_ps)
save_plot_both(p_ps, "Lesson31_Propensity_Score_Distribution")

# ===============================================================
# SECTION 4: PERFORM MATCHING
# ===============================================================
cat("--- SECTION 4: Matching Treated to Untreated Patients ---\n\n")

# Use MatchIt for propensity score matching
# method = "nearest" does 1:1 nearest neighbor matching
# caliper = 0.2 * SD of propensity score (standard practice)

match_result <- matchit(
  ps_formula,
  data = clinical_data,
  method = "nearest",
  distance = "glm",  # Use logistic regression for PS
  caliper = 0.2,     # Standard caliper width
  ratio = 1          # 1:1 matching
)

cat("Matching summary:\n")
print(summary(match_result))

# Extract matched data
matched_data <- match.data(match_result)

cat("\nSample sizes:\n")
cat("Before matching: n =", nrow(clinical_data), "\n")
cat("After matching: n =", nrow(matched_data), "\n")
cat("  - Chemo:", sum(matched_data$Treatment == "Chemo"), "\n")
cat("  - No Chemo:", sum(matched_data$Treatment == "No Chemo"), "\n\n")

# ===============================================================
# SECTION 5: ASSESS BALANCE AFTER MATCHING
# ===============================================================
cat("--- SECTION 5: Checking Covariate Balance ---\n\n")

# Create balance plot using cobalt
bal_plot <- love.plot(match_result,
                       stats = c("m"),  # Mean difference
                       thresholds = c(m = 0.1),  # SMD threshold
                       abs = TRUE,
                       var.order = "unadjusted",
                       title = "Covariate Balance: Before vs After Matching")

print(bal_plot)
ggsave("plots/Lesson31_Balance_Plot.pdf", bal_plot, width = 8, height = 6)
ggsave("plots/Lesson31_Balance_Plot.png", bal_plot, width = 8, height = 6, dpi = 300)

cat("Balance assessment:\n")
cat("- Standardized Mean Difference (SMD) < 0.1 is considered good balance\n")
cat("- After matching, all covariates should be below the threshold\n\n")

# Numeric balance table
cat("Balance statistics:\n\n")
bal_tab <- bal.tab(match_result, stats = c("m", "v"))
print(bal_tab)

# ===============================================================
# SECTION 6: COMPARE OUTCOMES IN MATCHED COHORT
# ===============================================================
cat("\n--- SECTION 6: Survival Analysis in Matched Cohort ---\n\n")

# Naive (unmatched) analysis
cat("NAIVE ANALYSIS (before matching):\n")
fit_naive <- survfit(Surv(OS, Censor) ~ Treatment, data = clinical_data)
test_naive <- survdiff(Surv(OS, Censor) ~ Treatment, data = clinical_data)
p_naive <- 1 - pchisq(test_naive$chisq, df = 1)
cat("Log-rank p-value:", format(p_naive, digits = 3), "\n\n")

# Matched analysis
cat("MATCHED ANALYSIS (after propensity matching):\n")
fit_matched <- survfit(Surv(OS, Censor) ~ Treatment, data = matched_data)
test_matched <- survdiff(Surv(OS, Censor) ~ Treatment, data = matched_data)
p_matched <- 1 - pchisq(test_matched$chisq, df = 1)
cat("Log-rank p-value:", format(p_matched, digits = 3), "\n\n")

# Cox models
cox_naive <- coxph(Surv(OS, Censor) ~ Treatment, data = clinical_data)
cox_matched <- coxph(Surv(OS, Censor) ~ Treatment, data = matched_data)

cat("Hazard ratios:\n")
cat("Naive HR:", round(exp(coef(cox_naive)), 2),
    "(95% CI:", round(exp(confint(cox_naive))[1], 2), "-",
    round(exp(confint(cox_naive))[2], 2), ")\n")
cat("Matched HR:", round(exp(coef(cox_matched)), 2),
    "(95% CI:", round(exp(confint(cox_matched))[1], 2), "-",
    round(exp(confint(cox_matched))[2], 2), ")\n\n")

# Plot matched KM curves
p_km_matched <- ggsurvplot(
  fit_matched,
  data = matched_data,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  legend.title = "Treatment",
  legend.labs = c("No Chemo", "Chemo"),
  palette = c("steelblue", "firebrick"),
  title = "Survival by Treatment (Propensity Score Matched)",
  xlab = "Time (days)"
)

print(p_km_matched)
ensure_plots_dir()
pdf("plots/Lesson31_KM_Matched.pdf", width = 9, height = 7)
print(p_km_matched)
dev.off()

# ===============================================================
# SECTION 7: INTERPRET THE DIFFERENCE
# ===============================================================
cat("--- SECTION 7: Interpreting Naive vs Matched Results ---\n\n")

cat("Comparison of results:\n\n")
results_table <- data.frame(
  Analysis = c("Naive (unadjusted)", "Propensity matched"),
  N = c(nrow(clinical_data), nrow(matched_data)),
  HR = c(round(exp(coef(cox_naive)), 2), round(exp(coef(cox_matched)), 2)),
  P_value = c(format(p_naive, digits = 3), format(p_matched, digits = 3))
)
print(results_table, row.names = FALSE)

cat("\nInterpretation:\n")
if (abs(exp(coef(cox_naive)) - exp(coef(cox_matched))) > 0.1) {
  cat("- The HR changed substantially after matching\n")
  cat("- This is consistent with confounding in the naive analysis\n")
  cat("- Check the balance table first: any covariate with |SMD| > 0.1 is still imbalanced\n")
  cat("- Matching cannot fix unmeasured confounding or immortal time bias\n\n")
} else {
  cat("- The HR is similar before and after matching\n")
  cat("- Confounding by measured covariates may be limited\n")
  cat("- But unmeasured confounding could still exist\n\n")
}

# ===============================================================
# SECTION 8: SUMMARY
# ===============================================================
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n")
cat("LESSON 31 SUMMARY\n")
cat("=" %>% rep(70) %>% paste(collapse = ""), "\n\n")

cat("KEY LEARNINGS:\n\n")
cat("1. Observational treatment comparisons have confounding\n")
cat("   - Treated and untreated patients differ at baseline\n")
cat("   - Naive comparisons mix treatment effects with selection effects\n\n")

cat("2. Propensity scores enable fair comparisons\n")
cat("   - Estimate probability of treatment given covariates\n")
cat("   - Match patients with similar propensity scores\n")
cat("   - Creates balanced comparison groups\n\n")

cat("3. Always check balance after matching\n")
cat("   - SMD < 0.1 for all covariates is the standard\n")
cat("   - Unbalanced covariates still confound the comparison\n\n")

cat("4. Limitations to remember:\n")
cat("   - Only adjusts for MEASURED confounders\n")
cat("   - Unmeasured confounding can still bias results\n")
cat("   - Matching reduces sample size (may lose power)\n")
cat("   - Not a substitute for randomization\n\n")

cat("CLINICAL RELEVANCE:\n")
cat("- Essential for real-world evidence studies\n")
cat("- Required by regulators for observational treatment comparisons\n")
cat("- Helps answer: 'What would have happened if we randomized?'\n")
cat("- Common in comparative effectiveness research\n\n")
