# Prognosis and Molecular Features in a Glioma Cohort

A summary of the analyses in this repository. Each result names the lesson that produces it.

## Summary

We analyzed 313 patients with glioma and known survival from the CGGA mRNAseq_325 series ([1](#references)), with 218 deaths. IDH status and grade were strongly associated with survival. MGMT methylation was not significantly associated with survival, and the data could not test whether it modifies the association with temozolomide. A model with age, grade, IDH and MGMT reached a C-index of 0.710 in 476 patients of a second CGGA cohort. Adding 1p/19q did not change external discrimination, and a random survival forest did not exceed Cox regression. Two pretrained AI models showed no reliable gain either. Gene signatures did not exceed random gene sets of the same size and added nothing to clinical variables in external patients. Genes that distinguish IDH-wildtype from IDH-mutant tumors replicated completely.

## Methods

- **Missing data.** Twelve patients without a survival outcome were excluded. Covariates were multiply imputed with the event indicator and cumulative hazard in the imputation model ([2](#references)). Splits used complete cases.
- **Survival.** Kaplan-Meier, log-rank and Cox models.
- **Expression.** limma-trend on log2 normalized values ([3](#references)) and DESeq2 on read counts in the 693 cohort ([4](#references)), with false discovery rate control.
- **Validation.** Bootstrap correction for optimism and application of the unchanged model to external patients.

## 1. Cohort

Median age was 42 years (IQR 36 to 51). Grades II, III and IV accounted for 98, 75 and 140 patients. The series includes recurrent and secondary tumors (Lessons 1 to 3).

![Age distribution](../plots/Lesson1_Age_Distribution.png)

![Grade by presentation type](../plots/Lesson1_Grades_within_PRS.png)

## 2. IDH status and MGMT methylation

Median survival was 2340 days in IDH-mutant and 423 days in IDH-wildtype patients (log-rank p = 2e-14, Lesson 4). After adjustment for age, grade, presentation, treatment and MGMT, the hazard ratio for IDH-wildtype was 1.81 (95% CI 1.25 to 2.64, Lesson 6).

![Survival by IDH status](../plots/Lesson4_KM_by_IDH.png)

MGMT methylation was not significantly associated with survival (log-rank p = 0.2; HR 1.19 for unmethylated, 95% CI 0.91 to 1.55, Lesson 5).

![Survival by MGMT status](../plots/Lesson5_KM_by_MGMT.png)

![Cox model hazard ratios](../plots/Lesson6_Cox_Forest_Plot.png)

*Pooled across five imputed datasets.*

Combining IDH and MGMT gave four groups. With age and grade in the model, none differed significantly from the reference (Lesson 14).

![Survival by IDH and MGMT](../plots/Lesson14_KM_by_IDH_MGMT.png)

## 3. Treatment

A randomized trial linked temozolomide benefit to MGMT methylation ([5](#references)). This cohort cannot test that finding. Among primary IDH-wildtype grade IV tumors only 17 patients were untreated, 6 of them methylated. The interaction estimate was 1.49 (95% CI 0.44 to 4.98, Lesson 15).

![Temozolomide, MGMT-methylated](../plots/Lesson15_KM_Treatment_by_MGMT_methylated.png)

![Temozolomide, MGMT-unmethylated](../plots/Lesson15_KM_Treatment_by_MGMT_un-methylated.png)

*All grades, unadjusted. These curves do not show treatment effects.*

A genome-wide search for genes that modify the association with temozolomide found none at FDR < 0.05 (Lesson 23). Treatment comparisons are also exposed to confounding and immortal time bias ([6](#references)).

## 4. Prognostic model

| Analysis | C-index | Lesson |
|---|---|---|
| Bootstrap-corrected, complete cases | 0.714 | 30 |
| External, 476 patients | 0.710 | 34 |
| External, with 1p/19q | 0.711 | 34 |
| External, random survival forest | 0.702 | 36 |

Two pretrained survival models were compared with Cox regression in 429 external patients. Their C-index was 0.729 and 0.731, against 0.719 for Cox, and both intervals of the difference included zero. One of them ranked patients differently from chance even after the outcomes were shuffled, in a direction set by predictor coding (Lesson 37).

![C-index difference from Cox](../plots/Lesson37_C_Index_Difference.png)

Grade dominated the model. Grade alone gave nearly the same net benefit as the full model (Lesson 35).

![Survival by risk group](../plots/Lesson17_Score_KM_by_Tertile.png)

*Risk groups in the development data. The separation is optimistic.*

Predictions for individual patients are less certain than the C-index suggests. Across 200 bootstrap samples, the predicted two-year risk of a typical external patient spanned 26 percentage points (Lesson 39). A 90% lower bound for survival held in 0.915 of external patients (95% interval 0.888 to 0.941), with a median of about six months (Lesson 40).

![Prediction instability](../plots/Lesson39_Prediction_Instability.png)

## 5. Expression

Grade and IDH status were each associated with 44% of the variance of the first principal component. MGMT accounted for 3% (Lesson 19).

![PCA by IDH status](../plots/Lesson19_PCA_by_IDH.png)

Of 126 genes that differed strongly by IDH status, 122 were measured in the 693 cohort and all 122 replicated (Lesson 20).

![Fold changes in two cohorts](../plots/Lesson20_Replication_693.png)

Expression signatures did not add prognostic information. In external patients, random sets of 20 genes had a median C-index of 0.678, and all 500 were significant. A LASSO signature reached the 94th percentile of random sets. Within the same molecular type and grade, its C-index was 0.546. The 20 strongest genes changed the clinical C-index by 0.004 (95% interval -0.013 to 0.022, Lesson 38). This does not confirm the gain seen in the internal split of Lesson 21.

![Signatures against random sets](../plots/Lesson38_Signatures_vs_Random.png)

Clustering on published glioblastoma markers ([7](#references)) gave two large groups that mostly followed IDH status and grade. The neural cluster (11 patients) was consistent with normal brain in the sample, and the classical cluster held only 2 patients (Lessons 24 and 25).

![Marker expression by cluster](../plots/Lesson24_Subtype_Heatmap.png)

![Survival by cluster](../plots/Lesson24_KM_by_Subtype.png)

## Limits

- Both cohorts come from one consortium.
- Performance status, extent of resection and treatment dates are missing.
- Molecular typing is limited to IDH and 1p/19q.
- Bulk expression does not separate tumor cells from their environment.

## Reproducibility

Run `Rscript R/setup.R`, then the lesson scripts from the project root. Results were produced with R 4.5.1 and the package versions in `renv.lock`.

## References

1. Zhao Z, et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. *Genomics Proteomics Bioinformatics* 2021;19:1-12. [doi:10.1016/j.gpb.2020.10.005](https://doi.org/10.1016/j.gpb.2020.10.005)
2. White IR, Royston P. Imputing missing covariate values for the Cox model. *Stat Med* 2009;28:1982-1998. [doi:10.1002/sim.3618](https://doi.org/10.1002/sim.3618)
3. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
4. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
5. Hegi ME, et al. MGMT gene silencing and benefit from temozolomide in glioblastoma. *N Engl J Med* 2005;352:997-1003. [doi:10.1056/NEJMoa043331](https://doi.org/10.1056/NEJMoa043331)
6. Suissa S. Immortal time bias in pharmacoepidemiology. *Am J Epidemiol* 2008;167:492-499. [doi:10.1093/aje/kwm324](https://doi.org/10.1093/aje/kwm324)
7. Verhaak RGW, et al. Integrated genomic analysis identifies clinically relevant subtypes of glioblastoma characterized by abnormalities in PDGFRA, IDH1, EGFR, and NF1. *Cancer Cell* 2010;17:98-110. [doi:10.1016/j.ccr.2009.12.020](https://doi.org/10.1016/j.ccr.2009.12.020)
