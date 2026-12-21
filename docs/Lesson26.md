# Lesson 26: Clinical Meaning of the Subtypes

Script: [`R/Lesson26.R`](../R/Lesson26.R). Run from the project root with `Rscript R/Lesson26.R`.

**Question.** Do expression clusters add prognostic information to clinical variables?

Run Lesson 24 first. It writes the subtype labels used here.

## Method

Clusters with fewer than ten patients are excluded, which removes the classical cluster (n = 2). The largest cluster is the reference. The script produces survival curves, a clinical table by subtype and an adjusted Cox model.

## Result

Adjusted for age, grade, IDH and MGMT (288 patients, 203 deaths):

| Subtype | HR vs proneural | p |
|---|---|---|
| Mesenchymal | 1.42 | 0.12 |
| Neural | 0.20 | 0.03 |

The strong unadjusted difference between mesenchymal and proneural tumors is no longer significant after adjustment. The neural estimate rests on 9 patients with complete data and probable normal tissue content (Lesson 25). Do not interpret it.

## Limits

- Statistical independence in one cohort is not clinical utility. Ask whether the subtype changes predictions or decisions.
- P-values in the clinical table are descriptive. Many comparisons are made without correction.

---

[Previous: Is the Neural Cluster Real?](Lesson25.md) | [Next: Scoring Gene Signatures per Patient](Lesson27.md)
