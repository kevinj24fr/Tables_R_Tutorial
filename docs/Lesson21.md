# Lesson 21: An Integrated Clinical and Genomic Model

Script: [`R/Lesson21.R`](../R/Lesson21.R). Run from the project root with `Rscript R/Lesson21.R`.

**Question.** Does a gene signature improve on clinical variables?

## Method

1. Split 290 complete cases into 203 training and 87 test patients.
2. In the training set only, rank genes by univariable Cox p-value and keep 500. This is a supervised filter, so it must stay inside the training set.
3. Fit a LASSO-Cox model ([1](#references)) with a penalty chosen by cross-validation.
4. Combine the gene score with age, grade and IDH.
5. Compare with the clinical model on the same test patients.

## Result

LASSO selected 12 genes.

| Model | Test C-index |
|---|---|
| Age, grade, IDH | 0.748 |
| Age, grade, IDH and gene score | 0.806 |

The gain is 0.058, with a 95% bootstrap interval of 0.005 to 0.120. The signature probably helps, but the size of the benefit is uncertain: the test set has 58 deaths.

## Limits

- The gene score is fitted and then reused in the same training patients, which inflates its coefficient (HR 6.4 per unit). In that model the IDH coefficient reverses sign, a symptom of overlap between the score and IDH status. Do not interpret the coefficients.
- The selected genes change with the split. Treat the list as one of many near-equivalent solutions, not as biology.
- The gain does not hold up in the 693 cohort. Lesson 38 tests signatures there, against random genes and a fuller clinical model. Lesson 39 shows how unstable the gene list is.
- Current work extends this comparison to pretrained models of bulk transcriptomes ([2](#references)). Judge any such model by its gain over a simple baseline in external patients.

## References

1. Simon N, et al. Regularization paths for Cox's proportional hazards model via coordinate descent. *J Stat Softw* 2011;39(5). [doi:10.18637/jss.v039.i05](https://doi.org/10.18637/jss.v039.i05)
2. A large-scale foundation model for bulk transcriptomes (BulkFormer). Preprint, 2025. [bioRxiv 2025.06.11.659222](https://www.biorxiv.org/content/10.1101/2025.06.11.659222)

---

[Previous: Differential Expression, Replication and Prognostic Genes](Lesson20.md) | [Next: Gene Set Enrichment Analysis](Lesson22.md)
