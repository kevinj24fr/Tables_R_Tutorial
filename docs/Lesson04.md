# Lesson 4: Kaplan-Meier Survival by IDH Status

Script: [`R/Lesson4.R`](../R/Lesson4.R). Run from the project root with `Rscript R/Lesson4.R`.

**Question.** Does survival differ between IDH-mutant and IDH-wildtype glioma?

## Method

The Kaplan-Meier estimator ([1](#references)) uses every patient for as long as they were observed. A censored patient contributes until last contact, then leaves the risk set. `Surv(OS, Censor)` combines follow-up time in days with the event indicator (1 = died).

## Result

| Group | Patients | Deaths | Median survival, days (95% CI) |
|---|---|---|---|
| IDH-mutant | 168 | 96 | 2340 (1409 to 3239) |
| IDH-wildtype | 145 | 122 | 423 (358 to 550) |

Log-rank p = 2e-14. This matches the established prognostic value of IDH mutation ([2](#references)).

## Limits

- The comparison is unadjusted. IDH-mutant patients here are younger (median 38 versus 50 years) and have lower-grade tumors.
- Read the risk table. The right-hand end of a curve often rests on a few patients.
- Kaplan-Meier assumes censoring is unrelated to prognosis.

## References

1. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. *J Am Stat Assoc* 1958;53:457-481. [doi:10.1080/01621459.1958.10501452](https://doi.org/10.1080/01621459.1958.10501452)
2. Yan H, et al. IDH1 and IDH2 mutations in gliomas. *N Engl J Med* 2009;360:765-773. [doi:10.1056/NEJMoa0808710](https://doi.org/10.1056/NEJMoa0808710)

---

[Previous: Categorical Variables](Lesson03.md) | [Next: The Log-Rank Test](Lesson05.md)
