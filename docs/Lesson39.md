# Lesson 39: Would Another Sample Give the Same Model?

Script: [`R/Lesson39.R`](../R/Lesson39.R). Run from the project root with `Rscript R/Lesson39.R`.

**Question.** How much would the prediction for one patient change if the model had been developed in other patients?

Requires the CGGA 693 clinical and RSEM files ([Data/README.md](../Data/README.md)).

## Method

1. Check the sample size with published criteria ([1](#references)): expected shrinkage of at least 0.9, optimism in R2 of at most 0.05, and overall risk known to within 0.05.
2. Build two models of two-year mortality in 286 patients: clinical Cox, and clinical variables with genes selected by LASSO.
3. Repeat the whole procedure in 200 bootstrap samples, including gene selection.
4. Compare the predictions for each of 429 external patients ([2](#references)).

## Sample size

Patients needed by each criterion. Available: 286.

| Criterion | 6 clinical predictors | 6 and 20 genes | 500 candidate genes |
|---|---|---|---|
| Shrinkage | 98 | 422 | 8,106 |
| Optimism | 106 | 458 | 8,796 |
| Overall risk | 384 | 384 | 384 |

All candidate genes count, not only the selected ones. The sample is adequate for the clinical coefficients and far too small to select from 500 genes. Filtering 19,244 genes first makes the true requirement larger still.

## Result

| | Clinical Cox | Clinical and selected genes |
|---|---|---|
| External C-index | 0.719 | 0.723 |
| Mean change in two-year risk | 5 points | 8 points |
| Median width of the 95% range per patient | 26 points | 34 points |
| Predictions that cross 50% | 9% | 12% |

**The C-index hides the instability.** Both models rank external patients about equally well. For a typical patient, the predicted two-year risk still spans 26 percentage points with the clinical model and 34 with genes.

![Prediction instability](../plots/Lesson39_Prediction_Instability.png)

**The gene list does not reproduce.** The original model selects 22 genes. Across 200 bootstrap samples, 525 different genes are selected at least once, and none in more than half of the samples. Two signatures share on average 4% of their combined genes.

![Gene selection](../plots/Lesson39_Gene_Selection.png)

Do not interpret the genes in such a signature as biology. Many other lists predict equally well.

## Limits

- The bootstrap shows variation from sampling patients. It does not cover changes in assay, hospital or treatment.
- Bootstrap samples contain repeated patients. Copies are kept in one cross-validation fold, but selection frequencies are still somewhat lower than in independent samples of the same size.
- The criterion for overall risk is applied as for a simple proportion, without censoring.

## What to take away

1. Calculate the sample size from all candidate predictors.
2. Repeat every step in the bootstrap, including selection.
3. Show the instability plot next to the C-index.

## References

1. Riley RD, et al. Minimum sample size for developing a multivariable prediction model: part II, binary and time-to-event outcomes. *Stat Med* 2019;38:1276-1296. [doi:10.1002/sim.7992](https://doi.org/10.1002/sim.7992)
2. Riley RD, Collins GS. Stability of clinical prediction models developed using statistical or machine learning methods. *Biom J* 2023;65:2200302. [doi:10.1002/bimj.202200302](https://doi.org/10.1002/bimj.202200302)

---

[Previous: Is a Gene Signature Better Than Random Genes?](Lesson38.md) | [Next: How Sure Is the Prediction for One Patient?](Lesson40.md)
