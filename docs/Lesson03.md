# Lesson 3: Categorical Variables

Script: [`R/Lesson3.R`](../R/Lesson3.R). Run from the project root with `Rscript R/Lesson3.R`.

**Question.** Which characteristics occur together?

## Method

Grouped bar charts show grade by presentation type and IDH status by gender. Always read them next to the counts.

## Result

| | WHO II | WHO III | WHO IV |
|---|---|---|---|
| Primary | 90 | 47 | 85 |
| Recurrent | 8 | 28 | 25 |
| Secondary | 0 | 0 | 30 |

| | Female | Male |
|---|---|---|
| IDH-mutant | 65 | 103 |
| IDH-wildtype | 51 | 94 |

IDH mutation is similarly frequent in women (56%) and men (52%).

## Limits

- Dodged bars show counts. When groups differ in size, compare proportions.
- A visible difference is a prompt for a test (Lesson 7), not a result.

---

[Previous: Descriptive Statistics](Lesson02.md) | [Next: Kaplan-Meier Survival by IDH Status](Lesson04.md)
