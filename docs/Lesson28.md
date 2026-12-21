# Lesson 28: Time-Dependent AUC

Script: [`R/Lesson28.R`](../R/Lesson28.R). Run from the project root with `Rscript R/Lesson28.R`.

**Question.** How well does the model discriminate at a given time?

## Method

At time *t*, patients who have died are cases and those still alive are controls ([1](#references)). The `timeROC` package corrects for censoring by inverse probability weighting and provides confidence intervals ([2](#references)).

## Result

Model with age, grade, IDH and MGMT:

| Time | AUC | 95% CI |
|---|---|---|
| 1 year | 0.78 | 0.73 to 0.83 |
| 2 years | 0.86 | 0.82 to 0.91 |
| 3 years | 0.87 | 0.83 to 0.91 |
| 5 years | 0.88 | 0.84 to 0.92 |

**These values are apparent.** The model was fitted and evaluated in the same patients.

## Limits

- Choose the time horizon before looking at the results.
- Labels such as "good above 0.8" have no scientific basis. The required performance depends on the decision.
- AUC measures ranking only. A model can rank well and still give wrong probabilities (Lesson 29).
- The C-index and the AUC at a fixed time answer different questions and are not interchangeable.

## References

1. Heagerty PJ, Lumley T, Pepe MS. Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics* 2000;56:337-344. [doi:10.1111/j.0006-341X.2000.00337.x](https://doi.org/10.1111/j.0006-341X.2000.00337.x)
2. Blanche P, et al. Estimating and comparing time-dependent areas under receiver operating characteristic curves for censored event times with competing risks. *Stat Med* 2013;32:5381-5397. [doi:10.1002/sim.5958](https://doi.org/10.1002/sim.5958)

---

[Previous: Scoring Gene Signatures per Patient](Lesson27.md) | [Next: Calibration](Lesson29.md)
