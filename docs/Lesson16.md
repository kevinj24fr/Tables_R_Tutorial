# Lesson 16: Adjusted Analysis of Radiotherapy

Script: [`R/Lesson16.R`](../R/Lesson16.R). Run from the project root with `Rscript R/Lesson16.R`.

**Question.** Is radiotherapy associated with survival after adjusting for prognostic factors?

## Method

An unadjusted Kaplan-Meier comparison is followed by a Cox model with age, grade, IDH and MGMT.

## Result

| Analysis | HR for radiotherapy | 95% CI |
|---|---|---|
| Unadjusted | 0.67 | 0.49 to 0.92 |
| Adjusted for age, grade, IDH, MGMT | 0.70 | 0.50 to 0.98 |
| Also adjusted for chemotherapy, gender and presentation (Lesson 6, pooled) | 0.91 | 0.64 to 1.29 |

The estimate depends on which variables are included. That instability is the finding.

## Limits

- **Immortal time bias.** A patient must survive long enough to start radiotherapy. That guaranteed survival time is credited to the treated group ([1](#references)). Adjusting for covariates does not remove it.
- Performance status and extent of resection influence both treatment and survival. Neither is recorded here.
- The correct design specifies a target trial and aligns eligibility, treatment assignment and start of follow-up ([2](#references)). It needs treatment dates, which this dataset does not contain.

## References

1. Suissa S. Immortal time bias in pharmacoepidemiology. *Am J Epidemiol* 2008;167:492-499. [doi:10.1093/aje/kwm324](https://doi.org/10.1093/aje/kwm324)
2. Hernán MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not available. *Am J Epidemiol* 2016;183:758-764. [doi:10.1093/aje/kwv254](https://doi.org/10.1093/aje/kwv254)

---

[Previous: Testing an Interaction: Temozolomide and MGMT](Lesson15.md) | [Next: A Point-Based Prognostic Score](Lesson17.md)
