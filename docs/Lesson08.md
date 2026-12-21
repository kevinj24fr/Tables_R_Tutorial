# Lesson 8: Comparing Two Groups on a Continuous Variable

Script: [`R/Lesson8.R`](../R/Lesson8.R). Run from the project root with `Rscript R/Lesson8.R`.

**Question.** Does a measurement differ between two groups?

## Method

The Wilcoxon rank-sum test compares distributions without assuming normality. Welch's t-test compares means and is usually reasonable at these sample sizes.

## Result

Age by IDH status: p < 2.2e-16. Median age is 38 years in IDH-mutant and 50 years in IDH-wildtype patients.

## A deliberate counterexample

The script also compares raw overall survival by MGMT status (p = 0.15). **Do not do this in a paper.** It treats a patient censored at 300 days as if they had died at 300 days. Ninety-five of the 313 patients are censored. Use the log-rank test (Lesson 5) or Cox regression (Lesson 6).

## Limits

- The Wilcoxon test is a test of medians only if both distributions have the same shape.
- Report the difference with a confidence interval, not the p-value alone.

---

[Previous: Tests for Categorical Association](Lesson07.md) | [Next: Logistic Regression](Lesson09.md)
