# Lesson 35: Decision Curve Analysis

Script: [`R/Lesson35.R`](../R/Lesson35.R). Run from the project root with `Rscript R/Lesson35.R`.

**Question.** Would using the model lead to better decisions?

Requires the CGGA 693 clinical file. See [Data/README.md](../Data/README.md).

## Method

Net benefit weighs true positives against false positives at a chosen risk threshold ([1](#references)):

`net benefit = TP/n - FP/n * threshold / (1 - threshold)`

The threshold expresses how many unnecessary interventions are acceptable to avoid one missed event. A model is useful where its curve lies above both "treat all" and "treat none".

## Result

Net benefit for death within two years, development cohort:

| Threshold | Treat all | Grade only | Full model |
|---|---|---|---|
| 0.3 | 0.270 | **0.374** | 0.370 |
| 0.5 | -0.037 | 0.264 | **0.278** |
| 0.7 | -0.729 | **0.142** | 0.136 |

The AUC is 0.865 for the full model and 0.842 for grade alone. In net benefit the two are nearly equal, and grade alone is slightly better at two of three thresholds. **The additional variables add little to the decision.**

## Limits

- These figures come from the development data. The script also plots the external cohort.
- Patients censored before two years are excluded here. Extensions of the method handle censoring directly ([2](#references)); use `dcurves::dca()` with a `Surv()` outcome.
- Net benefit needs a real decision. Name the intervention and the range of reasonable thresholds in advance.

## References

1. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making* 2006;26:565-574. [doi:10.1177/0272989X06295361](https://doi.org/10.1177/0272989X06295361)
2. Vickers AJ, et al. Extensions to decision curve analysis, a novel method for evaluating diagnostic tests, prediction models and molecular markers. *BMC Med Inform Decis Mak* 2008;8:53. [doi:10.1186/1472-6947-8-53](https://doi.org/10.1186/1472-6947-8-53)

---

[Previous: Nomogram and External Validation](Lesson34.md) | [Next: Random Survival Forest versus Cox](Lesson36.md)
