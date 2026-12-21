# Lesson 22: Gene Set Enrichment Analysis

Script: [`R/Lesson22.R`](../R/Lesson22.R). Run from the project root with `Rscript R/Lesson22.R`.

**Question.** Which biological programs differ between IDH-wildtype and IDH-mutant tumors?

## Method

GSEA ([1](#references)) asks whether the genes of a set cluster at the top or bottom of a ranked list. It uses all genes and needs no significance cut-off. Genes are ranked by the moderated t-statistic from limma. The sets are the 50 MSigDB Hallmark collections ([2](#references)), tested with clusterProfiler ([3](#references)).

## Result

Sets most enriched in IDH-wildtype tumors:

| Hallmark set | Normalized enrichment score |
|---|---|
| Epithelial-mesenchymal transition | 3.11 |
| Interferon gamma response | 3.06 |
| TNF-alpha signaling via NF-kB | 2.86 |
| Allograft rejection | 2.75 |
| Interferon alpha response | 2.74 |

## Interpretation

In a bulk brain tumor sample, "epithelial-mesenchymal transition" does not mean that epithelial cells are changing state. The set contains many extracellular matrix genes, also expressed by stromal and vascular cells. The immune sets may reflect the number of immune cells. Lesson 32 examines composition.

## Limits

- Enrichment is association. It does not show that a pathway is active or causal.
- Gene-permutation GSEA ignores correlation between genes and gives p-values that are too small. Use the ranking for guidance and confirm in a second cohort.

## References

1. Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proc Natl Acad Sci USA* 2005;102:15545-15550. [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102)
2. Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 2015;1:417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)
3. Wu T, et al. clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2021;2:100141. [doi:10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141)

---

[Previous: An Integrated Clinical and Genomic Model](Lesson21.md) | [Next: Searching for Predictive Biomarkers](Lesson23.md)
