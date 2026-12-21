# Lesson 10: Correlation

Script: [`R/Lesson10.R`](../R/Lesson10.R). Run from the project root with `Rscript R/Lesson10.R`.

**Question.** How strongly do numeric variables move together?

## Method

Pearson correlation measures linear association. The script draws a matrix for age, survival, event status and treatment.

## Result

| Pair | r |
|---|---|
| Age and survival time | -0.25 |
| Survival time and event status | -0.68 |
| Age and event status | 0.22 |
| Chemotherapy and survival time | -0.17 |

## How to read this

Only correlations between uncensored variables have a direct meaning. Survival time and event status are two parts of one outcome, so r = -0.68 mostly reflects follow-up: patients who are still alive have been observed longer.

The negative correlation between chemotherapy and survival is not evidence of harm. Patients with higher-grade tumors receive chemotherapy more often. Lesson 31 returns to this.

## Limits

- Pearson correlation misses curved relationships. Plot the data.
- For survival, use a Cox model rather than a correlation.

---

[Previous: Logistic Regression](Lesson09.md) | [Next: ANOVA](Lesson11.md)
