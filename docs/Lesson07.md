# Lesson 7: Tests for Categorical Association

Script: [`R/Lesson7.R`](../R/Lesson7.R). Run from the project root with `Rscript R/Lesson7.R`.

**Question.** Are two categorical variables associated?

## Method

The chi-squared test compares observed counts with those expected under independence. Use Fisher's exact test when expected counts (not observed counts) fall below about 5.

## Result

| | IDH-mutant | IDH-wildtype | Wildtype |
|---|---|---|---|
| WHO II | 86 | 12 | 12% |
| WHO III | 43 | 32 | 43% |
| WHO IV | 39 | 101 | 72% |

IDH by grade: chi-squared = 83.7, 2 df, p < 2.2e-16. IDH-wildtype becomes more frequent with grade.

Gender by MGMT: odds ratio 1.00 (95% CI 0.61 to 1.62), p = 1.

## Limits

- The p-value does not describe strength. Report proportions or an odds ratio with its interval.
- In the WHO 2021 system ([1](#references)), IDH-mutant astrocytoma and IDH-wildtype glioblastoma are different diseases. Grade is assigned within a type, so pooling grades across types mixes diagnoses.

## References

1. Louis DN, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology* 2021;23:1231-1251. [doi:10.1093/neuonc/noab106](https://doi.org/10.1093/neuonc/noab106)

---

[Previous: Multivariable Cox Regression and Multiple Imputation](Lesson06.md) | [Next: Comparing Two Groups on a Continuous Variable](Lesson08.md)
