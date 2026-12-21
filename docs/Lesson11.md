# Lesson 11: ANOVA

Script: [`R/Lesson11.R`](../R/Lesson11.R). Run from the project root with `Rscript R/Lesson11.R`.

**Question.** How do we compare a continuous variable across more than two groups?

## Method

ANOVA tests whether any group mean differs. Tukey's method then compares pairs while controlling the family-wise error rate. The script checks residual normality and equality of variance.

## Result

Survival time by grade: F = 104.5, p < 2e-16. All three pairwise differences are significant. The grade by gender interaction is not (p = 0.45).

**Both assumptions fail.** Shapiro-Wilk p = 6e-07 and Levene p = 1e-15.

## What this lesson is for

It teaches the mechanics of ANOVA on a familiar variable. Survival time is the wrong outcome for ANOVA because of censoring, whatever the assumption checks show. The correct analysis of grade and survival is in Lessons 4 to 6. ANOVA suits uncensored measurements such as age or a gene's expression.

## Limits

- With unequal variances use Welch's ANOVA with Games-Howell comparisons.
- With large samples, normality tests flag trivial deviations. Inspect residual plots.

---

[Previous: Correlation](Lesson10.md) | [Next: A Complete Survival Workflow](Lesson12.md)
