# Lesson 5: The Log-Rank Test

Script: [`R/Lesson5.R`](../R/Lesson5.R). Run from the project root with `Rscript R/Lesson5.R`.

**Question.** Does survival differ by MGMT promoter methylation?

## Method

The log-rank test compares observed deaths with the number expected if both groups shared one survival curve. It is most powerful when hazards are proportional and loses power when curves cross.

## Result

| Group | Patients | Deaths | Median survival, days (95% CI) |
|---|---|---|---|
| Methylated | 162 | 110 | 1023 (774 to 1394) |
| Unmethylated | 151 | 108 | 705 (471 to 1121) |

Chi-squared = 1.6, p = 0.2. **The difference is not significant in this cohort.** The hazard ratio for unmethylated tumors is 1.19 (95% CI 0.91 to 1.55).

This does not contradict the literature. MGMT methylation was linked to temozolomide benefit in glioblastoma patients in a randomized trial ([1](#references)). The present cohort mixes grades, IDH types, treatments and recurrent disease.

## Limits

- A p-value above 0.05 is not evidence of no effect ([2](#references)). The interval above still allows a hazard ratio of 1.5.
- A p-value does not measure the size of a difference. Report the median or hazard ratio with its interval.

## References

1. Hegi ME, et al. MGMT gene silencing and benefit from temozolomide in glioblastoma. *N Engl J Med* 2005;352:997-1003. [doi:10.1056/NEJMoa043331](https://doi.org/10.1056/NEJMoa043331)
2. Greenland S, et al. Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations. *Eur J Epidemiol* 2016;31:337-350. [doi:10.1007/s10654-016-0149-3](https://doi.org/10.1007/s10654-016-0149-3)

---

[Previous: Kaplan-Meier Survival by IDH Status](Lesson04.md) | [Next: Multivariable Cox Regression and Multiple Imputation](Lesson06.md)
