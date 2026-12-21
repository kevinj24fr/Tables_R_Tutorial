# Lesson 6: Multivariable Cox Regression and Multiple Imputation

Script: [`R/Lesson6.R`](../R/Lesson6.R). Run from the project root with `Rscript R/Lesson6.R`.

**Question.** Which variables remain associated with survival after adjusting for the others?

## Method

The Cox model ([1](#references)) estimates hazard ratios (HR) without specifying the baseline hazard. Two points decide whether the output can be trusted.

**Missing covariates.** One imputed dataset treats guesses as observations, and its intervals are too narrow. `impute_clinical_list()` creates five datasets and `pool_cox()` combines the fits with Rubin's rules. The imputation model includes the event indicator and the cumulative hazard, as recommended for Cox models ([2](#references)). Outcomes are not imputed.

**Proportional hazards.** `cox.zph()` tests whether each effect is constant over time ([3](#references)).

## Result

Pooled estimates, 313 patients, 218 deaths:

| Variable | HR | 95% CI |
|---|---|---|
| Age, per year | 1.01 | 1.00 to 1.02 |
| Male | 0.92 | 0.69 to 1.23 |
| Grade III vs II | 3.48 | 2.17 to 5.59 |
| Grade IV vs II | 6.97 | 4.23 to 11.51 |
| IDH-wildtype | 1.81 | 1.25 to 2.64 |
| MGMT unmethylated | 1.18 | 0.87 to 1.60 |
| Recurrent vs primary | 2.33 | 1.61 to 3.39 |
| Secondary vs primary | 3.71 | 2.25 to 6.15 |
| Chemotherapy | 0.54 | 0.39 to 0.75 |
| Radiotherapy | 0.91 | 0.64 to 1.29 |

The proportional hazards assumption fails globally (p = 0.0001), with grade the clearest violation (p = 0.003). The grade HR is therefore an average over follow-up. Stratify by grade or model a time-varying effect if grade itself is the question.

## A common error

`survminer::ggforest()` matches level names by pattern. With levels "WHO II" and "WHO III" it draws the grade III estimate for grade II, the reference group. The lessons use `plot_cox_forest()` from `R/utils.R`.

## Limits

- Treatment coefficients are not treatment effects. Patients who died early may never have started treatment (Lesson 31).
- A covariate table is not a list of causes. Each coefficient answers a different adjusted question.

## References

1. Cox DR. Regression models and life-tables. *J R Stat Soc B* 1972;34:187-202. [doi:10.1111/j.2517-6161.1972.tb00899.x](https://doi.org/10.1111/j.2517-6161.1972.tb00899.x)
2. White IR, Royston P. Imputing missing covariate values for the Cox model. *Stat Med* 2009;28:1982-1998. [doi:10.1002/sim.3618](https://doi.org/10.1002/sim.3618)
3. Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. *Biometrika* 1994;81:515-526. [doi:10.1093/biomet/81.3.515](https://doi.org/10.1093/biomet/81.3.515)

---

[Previous: The Log-Rank Test](Lesson05.md) | [Next: Tests for Categorical Association](Lesson07.md)
