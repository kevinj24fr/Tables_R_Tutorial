# Lesson 12: A Complete Survival Workflow

Script: [`R/Lesson12.R`](../R/Lesson12.R). Run from the project root with `Rscript R/Lesson12.R`.

**Question.** What does a standard clinical survival analysis contain?

## Method

1. Table 1 by grade, saved as a Word file
2. Missing data profile
3. Univariable hazard ratios
4. Risk groups from a multivariable model
5. Proportional hazards check ([1](#references))

Table 1 uses the raw data so that missing values stay visible.

## Result

Univariable hazard ratios, 313 patients:

| Variable | HR | 95% CI |
|---|---|---|
| Age, per year | 1.03 | 1.02 to 1.05 |
| Male | 0.94 | 0.72 to 1.24 |
| Grade III vs II | 3.47 | 2.27 to 5.30 |
| Grade IV vs II | 9.07 | 6.11 to 13.45 |
| IDH-wildtype | 2.85 | 2.16 to 3.76 |
| MGMT unmethylated | 1.19 | 0.91 to 1.55 |
| Recurrent vs primary | 2.32 | 1.68 to 3.22 |
| Secondary vs primary | 5.11 | 3.39 to 7.72 |

After adjustment the IDH hazard ratio falls from 2.85 to 1.81 (Lesson 6). Part of the crude association is shared with grade and age.

## Limits

- Do not choose variables for a multivariable model by univariable p-value. Select them from prior knowledge ([2](#references)).
- Tertiles of a fitted score are for display. They discard information ([3](#references)).

## References

1. Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. *Biometrika* 1994;81:515-526. [doi:10.1093/biomet/81.3.515](https://doi.org/10.1093/biomet/81.3.515)
2. Harrell FE, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat Med* 1996;15:361-387. [doi:10.1002/(SICI)1097-0258(19960229)15:4&lt;361::AID-SIM168&gt;3.0.CO;2-4](https://doi.org/10.1002/%28SICI%291097-0258%2819960229%2915:4%3C361::AID-SIM168%3E3.0.CO;2-4)
3. Royston P, Altman DG, Sauerbrei W. Dichotomizing continuous predictors in multiple regression: a bad idea. *Stat Med* 2006;25:127-141. [doi:10.1002/sim.2331](https://doi.org/10.1002/sim.2331)

---

[Previous: ANOVA](Lesson11.md) | [Next: Machine Learning Basics: Random Forest](Lesson13.md)
