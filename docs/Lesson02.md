# Lesson 2: Descriptive Statistics

Script: [`R/Lesson2.R`](../R/Lesson2.R). Run from the project root with `Rscript R/Lesson2.R`.

**Question.** How do we summarize the cohort in numbers?

## Method

Continuous variables: median and interquartile range (IQR). Categorical variables: counts and percentages. The median is preferred when a distribution is skewed or has outliers.

## Result

| Variable | Value (n = 313) |
|---|---|
| Age, median (IQR) | 42 (36 to 51) years, range 8 to 79 |
| Male | 197 (63%) |
| WHO grade II / III / IV | 98 / 75 / 140 |
| IDH-mutant | 168 (54%) |

The age range includes children. Pediatric diffuse gliomas are separate entities in the WHO 2021 classification ([1](#references)), so an analysis aimed at adults should exclude them.

## Limits

- Histograms with different group sizes are hard to compare. Use densities or proportions when group sizes differ.
- Do not test baseline variables for normality to choose a summary. Look at the distribution.

## References

1. Louis DN, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology* 2021;23:1231-1251. [doi:10.1093/neuonc/noab106](https://doi.org/10.1093/neuonc/noab106)

---

[Previous: Setup and First Plots](Lesson01.md) | [Next: Categorical Variables](Lesson03.md)
