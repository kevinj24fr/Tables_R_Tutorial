# Lesson 25: Is the Neural Cluster Real?

Script: [`R/Lesson25.R`](../R/Lesson25.R). Run from the project root with `Rscript R/Lesson25.R`.

**Question.** Does the small neural cluster represent a tumor type or normal brain in the sample?

## Background

The neural subtype was later attributed to normal tissue at the tumor margin rather than to tumor cells ([1](#references)).

## Method

The 11 neural samples are compared with the other 302 for neuronal markers, grade, pathways and survival. All figures are computed from the data.

## Result

| Check | Finding |
|---|---|
| Neuronal markers higher (log2 fold change > 1, FDR < 0.05) | 7 of 8 |
| Grade II | 55% versus 30% |
| Neuronal gene sets higher | 141 of 151 |

The findings are consistent with normal brain in these samples.

## The circularity problem

Five of the eight neuronal markers were used to build the clusters. Finding them elevated in the neural cluster is guaranteed. The evidence that counts comes from genes and variables not used for clustering, and from data outside the expression matrix.

## What would settle it

- Histology review of the same tissue block
- Tumor purity from DNA copy number or mutation allele fraction
- Deconvolution against a brain single-cell reference

Until then, run the main analyses with and without these samples and report both.

## References

1. Wang Q, et al. Tumor evolution of glioma-intrinsic gene expression subtypes associates with immunological changes in the microenvironment. *Cancer Cell* 2017;32:42-56. [doi:10.1016/j.ccell.2017.06.003](https://doi.org/10.1016/j.ccell.2017.06.003)

---

[Previous: Transcriptomic Subtypes](Lesson24.md) | [Next: Clinical Meaning of the Subtypes](Lesson26.md)
