# Lesson 29: Calibration

Script: [`R/Lesson29.R`](../R/Lesson29.R). Run from the project root with `Rscript R/Lesson29.R`.

**Question.** Do predicted probabilities match observed survival?

## Method

A calibration curve compares predicted with observed survival at two years. `rms::calibrate()` corrects for overfitting by bootstrap. Calibration has been called the Achilles heel of predictive analytics ([1](#references)): it is often omitted, yet it determines whether a stated risk can be used.

## Result

Two-year survival by subgroup:

| Subgroup | Patients | Predicted | Observed | Difference |
|---|---|---|---|---|
| WHO II | 98 | 0.86 | 0.96 | +0.10 |
| WHO III | 75 | 0.60 | 0.55 | -0.04 |
| WHO IV | 140 | 0.26 | 0.22 | -0.04 |
| IDH-mutant | 168 | 0.69 | 0.71 | +0.03 |
| IDH-wildtype | 145 | 0.35 | 0.33 | -0.02 |

Agreement is close except in grade II, where the model is too pessimistic. This fits the violation of proportional hazards for grade found in Lesson 6.

## A common error

`survest(model, times = 730)` without `newdata` returns one prediction for an average patient. Every subgroup then shows the same predicted value and large false errors. Always pass `newdata`.

## Limits

- Calibration in the development data is optimistic. External calibration is the relevant test.
- Avoid the Hosmer-Lemeshow test. Use smooth curves, the intercept and the slope.

## References

1. Van Calster B, et al. Calibration: the Achilles heel of predictive analytics. *BMC Med* 2019;17:230. [doi:10.1186/s12916-019-1466-7](https://doi.org/10.1186/s12916-019-1466-7)

---

[Previous: Time-Dependent AUC](Lesson28.md) | [Next: Bootstrap Internal Validation](Lesson30.md)
