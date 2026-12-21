# Lesson 9: Logistic Regression

Script: [`R/Lesson9.R`](../R/Lesson9.R). Run from the project root with `Rscript R/Lesson9.R`.

**Question.** Which characteristics are associated with IDH-wildtype status?

## Method

Logistic regression models the log-odds of a binary outcome. Exponentiate a coefficient to obtain an odds ratio (OR).

## Result

| Variable | Log-odds | OR | p |
|---|---|---|---|
| Age, per year | 0.086 | 1.09 | 1e-08 |
| Male | 0.42 | 1.53 | 0.21 |
| Grade III vs II | 2.46 | 11.7 | 6e-07 |
| Grade IV vs II | 3.45 | 31.4 | 1e-13 |
| MGMT unmethylated | 2.31 | 10.1 | 6e-10 |

Older age, higher grade and unmethylated MGMT are each associated with IDH-wildtype status.

## Limits

- An odds ratio is not a risk ratio. With common outcomes, such as this one, it lies much further from 1.
- Coefficients per unit are not comparable. Age is per year and grade is per category.
- Standard tests of glioma identify IDH status directly. This model teaches the method and has no diagnostic use.
- Check sample size before building a prediction model. The old rule of ten events per variable has been replaced by explicit calculations ([1](#references)).

## References

1. Riley RD, et al. Calculating the sample size required for developing a clinical prediction model. *BMJ* 2020;368:m441. [doi:10.1136/bmj.m441](https://doi.org/10.1136/bmj.m441)

---

[Previous: Comparing Two Groups on a Continuous Variable](Lesson08.md) | [Next: Correlation](Lesson10.md)
