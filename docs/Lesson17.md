# Lesson 17: A Point-Based Prognostic Score

Script: [`R/Lesson17.R`](../R/Lesson17.R). Run from the project root with `Rscript R/Lesson17.R`.

**Question.** How does a regression model become a bedside score?

## Method

Points-based scores scale regression coefficients to integers, an approach popularized by the Framingham risk functions ([1](#references)). This script divides each coefficient by the largest and multiplies by five.

## Result

| Term | Points |
|---|---|
| Grade IV | 5 |
| Grade III | 3 |
| Age, per year | 0 |
| IDH-wildtype | 0 |
| MGMT unmethylated | 0 |

**After rounding, the score is grade alone.** Age receives zero points because its coefficient is per year. IDH and MGMT coefficients are small once grade is in the model. The Kaplan-Meier plot therefore uses the full linear predictor, not the points.

## What to learn

- Rounding discards information. Check how much discrimination is lost before publishing a scorecard.
- Scale continuous variables to a meaningful unit, such as ten years of age, before assigning points.
- The plotted risk groups come from the same patients used to fit the model. The separation is optimistic. Lesson 18 deals with this.

## References

1. Sullivan LM, Massaro JM, D'Agostino RB. Presentation of multivariate data for clinical use: the Framingham Study risk score functions. *Stat Med* 2004;23:1631-1660. [doi:10.1002/sim.1742](https://doi.org/10.1002/sim.1742)

---

[Previous: Adjusted Analysis of Radiotherapy](Lesson16.md) | [Next: Validation with a Train-Test Split](Lesson18.md)
