# Lesson 1: Setup and First Plots

Script: [`R/Lesson1.R`](../R/Lesson1.R). Run from the project root with `Rscript R/Lesson1.R`.

**Question.** Who is in this cohort?

The data are the mRNAseq_325 series of the Chinese Glioma Genome Atlas ([1](#references)): 325 patients with clinical, molecular, treatment and survival variables.

## Method

`load_clinical_data()` standardizes column names, sets types and converts "NA" strings to real missing values. Three plots follow: age, grade by gender, and grade by presentation (primary, recurrent, secondary).

Missing values per variable, before any processing:

| Variable | Missing |
|---|---|
| Chemotherapy | 21 |
| MGMT methylation | 19 |
| Radiotherapy | 15 |
| Overall survival time | 12 |
| Event status | 9 |
| 1p/19q codeletion | 8 |
| Grade | 4 |
| Presentation type | 4 |
| IDH status | 1 |

Twelve patients lack a survival outcome. They are removed, never imputed. Missing covariates are filled by multiple imputation with chained equations ([2](#references)). Lesson 6 explains how to do this properly.

## Result

313 patients remain. Grades II, III and IV account for 98, 75 and 140 patients. All 30 secondary tumors are grade IV.

## Limits

- This is a mixed cohort. Primary, recurrent and secondary tumors have different prognoses, and survival is not measured from a comparable starting point.
- Counts by category describe this series. They are not population incidence.

## References

1. Zhao Z, et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. *Genomics Proteomics Bioinformatics* 2021;19:1-12. [doi:10.1016/j.gpb.2020.10.005](https://doi.org/10.1016/j.gpb.2020.10.005)
2. van Buuren S, Groothuis-Oudshoorn K. mice: multivariate imputation by chained equations in R. *J Stat Softw* 2011;45(3). [doi:10.18637/jss.v045.i03](https://doi.org/10.18637/jss.v045.i03)

---

[Next: Descriptive Statistics](Lesson02.md)
