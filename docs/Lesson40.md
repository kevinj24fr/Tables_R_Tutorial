# Lesson 40: How Sure Is the Prediction for One Patient?

Script: [`R/Lesson40.R`](../R/Lesson40.R). Run from the project root with `Rscript R/Lesson40.R`.

**Question.** Can a model state a survival time that 90% of patients exceed?

The script requires the CGGA 693 clinical file ([Data/README.md](../Data/README.md)).

## Background

A Cox model gives each patient a 10% quantile: the time by which 10% of similar patients have died. That is a 90% lower bound only if the model is right. Conformal calibration adjusts the bound with patients the model has not seen. It was extended to censored survival times by Candès, Lei and Ren ([1](#references)) and has since been refined ([2](#references), [3](#references), [4](#references)).

## Method

1. Fit a Cox model in one half of the development patients.
2. In the other half, estimate how often patients die before each candidate bound. Weight each death by the inverse probability of being uncensored ([5](#references)).
3. Keep the highest bound with an estimated failure rate of at most 10%.

This is a simple weighted version for teaching. Coverage is approximate and depends on the censoring model. The cited methods offer stronger guarantees.

## Check with known truth

200 simulated studies, 150 patients for fitting and 150 for calibration. Target: 90%.

| True coverage | Model correct | Wrong shape | Overfitted (30 noise predictors) |
|---|---|---|---|
| Model quantile | 0.894 | 0.895 | **0.840** |
| Conformal, censoring ignored | 0.944 | 0.935 | 0.947 |
| Conformal, weighted | 0.906 | 0.906 | 0.910 |

![Simulated coverage](../plots/Lesson40_Simulated_Coverage.png)

Calibration repairs the overfitted model. Ignoring censoring makes the bound too cautious.

**The guarantee is for the average patient only.** With the wrong shape, coverage is 0.91 overall, 0.99 for patients with average values and 0.47 for patients with extreme values. A valid 90% bound can fail in half of a subgroup.

## Glioma

Developed in CGGA 325 and applied to CGGA 693. Means over 200 random splits:

| | Coverage | WHO II | WHO III | WHO IV | Median bound |
|---|---|---|---|---|---|
| Model quantile | 0.911 | 0.907 | 0.919 | 0.905 | 190 days |
| Conformal, development patients | 0.910 | 0.902 | 0.919 | 0.905 | 191 days |
| Conformal, 100 local patients | 0.905 | 0.898 | 0.916 | 0.897 | 194 days |

![External coverage](../plots/Lesson40_External_Coverage.png)

**Here calibration was not needed.** A Cox model with six predictors already covers 0.915 of external patients (95% interval 0.888 to 0.941), and coverage is even across grades.

**The bound is honest but short.** The median is about six months. With these predictors, more cannot be promised to an individual patient.

## Limits

- Coverage in real patients is itself estimated with censoring weights. Its interval does not include uncertainty in those weights.
- The bound is capped at the last death in the model data.
- Coverage by grade does not exclude poor coverage in smaller groups.

## What to take away

1. Test an uncertainty method in simulated data, where the truth is known.
2. Report coverage in external patients and in subgroups.
3. Do not read a 90% bound as a guarantee for a particular patient.

## References

1. Candès E, Lei L, Ren Z. Conformalized survival analysis. *J R Stat Soc Series B* 2023;85:24-45. [doi:10.1093/jrsssb/qkac004](https://doi.org/10.1093/jrsssb/qkac004)
2. Gui Y, Hore R, Ren Z, Barber RF. Conformalized survival analysis with adaptive cut-offs. *Biometrika* 2024;111:459-477. [doi:10.1093/biomet/asad076](https://doi.org/10.1093/biomet/asad076)
3. Sesia M, Svetnik V. Doubly robust conformalized survival analysis with right-censored data. Preprint, 2024. [arXiv:2412.09729](https://arxiv.org/abs/2412.09729)
4. Farina R, Tchetgen Tchetgen EJ, Kuchibhotla AK. Doubly robust and efficient calibration of prediction sets for right-censored time-to-event outcomes. Preprint, 2025. [arXiv:2501.04615](https://arxiv.org/abs/2501.04615)
5. Robins JM, Finkelstein DM. Correcting for noncompliance and dependent censoring in an AIDS clinical trial with inverse probability of censoring weighted (IPCW) log-rank tests. *Biometrics* 2000;56:779-788. [doi:10.1111/j.0006-341X.2000.00779.x](https://doi.org/10.1111/j.0006-341X.2000.00779.x)

---

[Previous: Would Another Sample Give the Same Model?](Lesson39.md) | [Next: Emulating a Target Trial](Lesson41.md)
