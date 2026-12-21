# Lesson 41: Emulating a Target Trial

Script: [`R/Lesson41.R`](../R/Lesson41.R). Run from the project root with `Rscript R/Lesson41.R`.

**Question.** How can observational data show the effect of a treatment without favoring those who lived long enough to receive it?

This lesson uses simulated patients. It needs no data files.

## Background

A patient has to survive until treatment starts. Counting that time as treated makes a useless treatment look effective. This is immortal time bias. The remedy is to write down the randomized trial that would answer the question, then copy it with the available data ([1](#references), [2](#references)). The TARGET statement of 2025 sets out how to report such a study ([3](#references)).

CGGA records whether a patient was treated, but not when. The bias cannot be repaired there (Lessons 15 and 16). In a simulation the true effect is known, so each method can be graded.

## The target trial

| | |
|---|---|
| Eligibility | Newly diagnosed patients |
| Strategies | Start treatment within 3 months, or never start |
| Time zero | Diagnosis, for both strategies |
| Outcome | Death within 24 months |
| Confounder | Performance status: frail patients start less often and die earlier |

## Method

Clone-censor-weight ([4](#references)):

1. **Clone.** Each patient enters both strategies at diagnosis.
2. **Censor.** A clone leaves when the patient departs from the strategy.
3. **Weight.** Remaining patients represent those who left, according to performance status and month.

## Result

Difference in 24-month survival, mean of 200 simulated cohorts of 1,000 patients:

| Analysis | Useless treatment (truth 0.00) | Real benefit (truth 0.10) |
|---|---|---|
| Ever versus never treated | **0.25** | **0.37** |
| Same, adjusted for performance status | **0.21** | **0.33** |
| Landmark at 3 months, adjusted | 0.00 | 0.07 |
| Clone-censor-weight, no adjustment | 0.13 | 0.23 |
| Clone-censor-weight, adjusted | 0.00 | 0.10 |

![Target trial results](../plots/Lesson41_Target_Trial.png)

**Adjustment does not remove immortal time bias.** For a treatment without any effect, the adjusted comparison of ever and never treated patients gives a hazard ratio of 0.41 (95% CI 0.40 to 0.43) in 20,000 patients. With treatment as a time-dependent variable it is 1.01 (0.98 to 1.05).

**Correct time zero does not remove confounding.** Clone-censor-weight without performance status still shows a benefit of 0.13.

**The landmark analysis answers another question.** It includes only patients alive at 3 months, and its untreated group may start later. It shows no false effect here, but its 0.07 is not an estimate of the 0.10.

The correct method is also the least precise: its estimates vary about 2.5 times as much as those of the naive comparison with the same patients.

## Limits

- Performance status is measured and the weight model is correct. Real data offer neither guarantee.
- No method here repairs unmeasured confounding.
- For an interval in a real study, bootstrap patients and repeat all steps.

## What to take away

1. Write the target trial table before the analysis.
2. Eligibility, assignment and follow-up must start at the same time.
3. Without treatment dates, do not estimate a treatment effect.

## References

1. Hernán MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not available. *Am J Epidemiol* 2016;183:758-764. [doi:10.1093/aje/kwv254](https://doi.org/10.1093/aje/kwv254)
2. Hernán MA, et al. Specifying a target trial prevents immortal time bias and other self-inflicted injuries in observational analyses. *J Clin Epidemiol* 2016;79:70-75. [doi:10.1016/j.jclinepi.2016.04.014](https://doi.org/10.1016/j.jclinepi.2016.04.014)
3. Cashin AG, et al. Transparent reporting of observational studies emulating a target trial: the TARGET statement. *BMJ* 2025;390:e087179. [doi:10.1136/bmj-2025-087179](https://doi.org/10.1136/bmj-2025-087179)
4. Hernán MA. How to estimate the effect of treatment duration on survival outcomes using observational data. *BMJ* 2018;360:k182. [doi:10.1136/bmj.k182](https://doi.org/10.1136/bmj.k182)

---

[Previous: How Sure Is the Prediction for One Patient?](Lesson40.md) | [Next: Thousands of Cells, Few Patients](Lesson42.md)
