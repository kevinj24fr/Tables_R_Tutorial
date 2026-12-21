# Lesson 14: Combining IDH and MGMT

Script: [`R/Lesson14.R`](../R/Lesson14.R). Run from the project root with `Rscript R/Lesson14.R`.

**Question.** Does combining two markers separate prognosis better than one?

## Method

Patients are placed in four groups by IDH and MGMT status, compared by Kaplan-Meier and then by Cox regression adjusted for age and grade.

## Result

| Group | Patients | Adjusted HR | p |
|---|---|---|---|
| IDH-mutant, methylated | 114 | reference | |
| IDH-mutant, unmethylated | 54 | 1.08 | 0.73 |
| IDH-wildtype, methylated | 48 | 1.06 | 0.81 |
| IDH-wildtype, unmethylated | 97 | 1.39 | 0.07 |

Once grade and age are in the model, no group differs significantly from the reference. Grade carries most of the information (grade IV HR 7.8).

## Interpretation

The four curves separate visually, but mainly along IDH status and the grade that accompanies it. **These data do not show that MGMT adds prognostic information beyond IDH, grade and age.**

MGMT is not a diagnostic criterion in the WHO 2021 classification. The defining markers for adult diffuse glioma are IDH and 1p/19q, supplemented by markers such as TERT, EGFR and CDKN2A/B ([1](#references)). Lesson 34 adds 1p/19q.

## Limits

- Splitting into four groups reduces the number of events per group.
- Two markers acting together is not an interaction. That needs a formal test (Lesson 15).

## References

1. Louis DN, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology* 2021;23:1231-1251. [doi:10.1093/neuonc/noab106](https://doi.org/10.1093/neuonc/noab106)

---

[Previous: Machine Learning Basics: Random Forest](Lesson13.md) | [Next: Testing an Interaction: Temozolomide and MGMT](Lesson15.md)
