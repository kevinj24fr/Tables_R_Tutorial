# Lesson 38: Is a Gene Signature Better Than Random Genes?

Script: [`R/Lesson38.R`](../R/Lesson38.R). Run from the project root with `Rscript R/Lesson38.R`.

**Question.** Does a gene signature predict survival better than random genes, and does it add to clinical variables?

Requires the CGGA 693 clinical and RSEM files ([Data/README.md](../Data/README.md)).

## Background

In breast cancer, most random gene sets are associated with survival ([1](#references)). The same holds in most cancer types ([2](#references)). A significant p-value for a signature therefore shows little. Recent audits apply this test to signatures in glioma ([3](#references)) and in head and neck cancer ([4](#references)).

## Method

1. Develop in CGGA 325 (286 patients, 202 deaths) and test in CGGA 693 (429 patients, 278 deaths).
2. Draw 500 random gene sets for each of six sizes, from 5 to 200 genes.
3. Fit every set the same way: ridge Cox regression with a fixed penalty.
4. Compare a LASSO signature, the 20 genes most associated with survival, and the 50 hallmark sets with random sets of the same size.
5. Repeat the comparison within patients of the same molecular type and grade.
6. Measure the gain over a clinical model with age, grade, IDH, 1p/19q and MGMT.

## Result

In the development cohort, 70% of all genes are associated with survival at FDR < 0.05. Random sets predict survival in external patients:

| Genes in the set | Median C-index | 95th percentile | Sets above 0.65 |
|---|---|---|---|
| 5 | 0.623 | 0.685 | 26% |
| 20 | 0.678 | 0.710 | 86% |
| 100 | 0.699 | 0.723 | 96% |

All 500 random 20-gene scores have p < 0.05 in external patients.

![Random gene sets](../plots/Lesson38_Random_Sets.png)

**The fitted signatures do not beat random genes.** The LASSO signature (29 genes) reaches 0.715, the 94th percentile of random sets. The top 20 genes reach 0.694, the 78th percentile. Of the 50 hallmark sets, 10 exceed the 95th percentile; two or three would be expected by chance.

![Signatures against random sets](../plots/Lesson38_Signatures_vs_Random.png)

**Most of the signal is molecular type and grade.** Among patients of the same type and grade, little remains:

| Gene set | C-index, all patients | C-index within type and grade |
|---|---|---|
| Random 20 genes, median | 0.678 | 0.528 |
| LASSO signature | 0.715 | 0.546 |
| Top 20 genes | 0.694 | 0.523 |

**Nothing is gained over clinical variables.** The clinical model has an external C-index of 0.719. The top 20 genes change it by 0.004 (95% interval -0.013 to 0.022), and random 20-gene sets by a median of 0.005.

Lesson 21 found a gain of 0.058 in 87 patients of the same cohort. It compared with a clinical model without 1p/19q and MGMT, and its lower limit was 0.005. The gain is not seen here.

## Limits

- One pair of cohorts from one consortium.
- Every set is refitted with the same penalty. This tests the genes, not a published formula.
- Expression is scaled within each cohort, which uses external expression values but no outcomes.
- Hallmark sets are correlated, so the 10 are not 10 independent findings.

## What to take away

1. Report the percentile among random sets of the same size, not only a p-value.
2. Compare with a clinical model that contains the known markers.
3. Check whether the signal remains within molecular type and grade.

## References

1. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Comput Biol* 2011;7:e1002240. [doi:10.1371/journal.pcbi.1002240](https://doi.org/10.1371/journal.pcbi.1002240)
2. Shimoni Y. Association between expression of random gene sets and survival is evident in multiple cancer types and may be explained by sub-classification. *PLoS Comput Biol* 2018;14:e1006026. [doi:10.1371/journal.pcbi.1006026](https://doi.org/10.1371/journal.pcbi.1006026)
3. Yasar S, et al. Evaluating a glioma transcriptomic signature against a clinical reference model and a random-signature null distribution. *Diagnostics* 2026;16:2803. [doi:10.3390/diagnostics16172803](https://doi.org/10.3390/diagnostics16172803)
4. Zhu Z, Shan S. Cross-cohort evaluation and clinical added value of published transcriptomic prognostic signatures in head and neck squamous cell carcinoma. *Discover Oncology* 2026. [doi:10.1007/s12672-026-06429-4](https://doi.org/10.1007/s12672-026-06429-4)

---

[Previous: Do Pretrained AI Models Beat Cox Regression?](Lesson37.md) | [Next: Would Another Sample Give the Same Model?](Lesson39.md)
