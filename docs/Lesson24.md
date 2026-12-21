# Lesson 24: Transcriptomic Subtypes

Script: [`R/Lesson24.R`](../R/Lesson24.R). Run from the project root with `Rscript R/Lesson24.R`.

**Question.** Do expression-based subtypes emerge from the data?

## Method

Consensus clustering ([1](#references)) on 28 marker genes based on the glioblastoma subtypes of Verhaak and colleagues ([2](#references)), with four clusters. Each cluster receives the label whose markers have the highest mean expression. Differential expression (limma) and GSEA then describe the clusters.

## Result

| Cluster | Patients | WHO II / III / IV | IDH-mutant |
|---|---|---|---|
| Proneural | 184 | 86 / 51 / 46 | 85% |
| Mesenchymal | 116 | 6 / 19 / 88 | 8% |
| Neural | 11 | 6 / 3 / 2 | 2 of 11 |
| Classical | 2 | 0 / 1 / 1 | 0 of 2 |

Grade is missing for a few patients. The data support two large groups, not four. A cluster of two patients is not a subtype.

## Interpretation

The two main clusters largely reproduce IDH status and grade. Their survival difference (log-rank p = 2e-20) is therefore expected.

The subtypes were defined in glioblastoma. Applying them to grade II to IV glioma of all types goes beyond their original scope. Later work on IDH-wildtype glioblastoma retained three tumor-intrinsic subtypes, proneural, mesenchymal and classical, and attributed the neural class to non-tumor cells ([3](#references)).

## Limits

- The number of clusters was set to four in advance. Inspect the consensus plots in `plots/consensus_clustering/` before accepting a number.
- Comparing clusters on the genes that defined them is circular. P-values for those genes are not evidence.

## References

1. Wilkerson MD, Hayes DN. ConsensusClusterPlus: a class discovery tool with confidence assessments and item tracking. *Bioinformatics* 2010;26:1572-1573. [doi:10.1093/bioinformatics/btq170](https://doi.org/10.1093/bioinformatics/btq170)
2. Verhaak RGW, et al. Integrated genomic analysis identifies clinically relevant subtypes of glioblastoma characterized by abnormalities in PDGFRA, IDH1, EGFR, and NF1. *Cancer Cell* 2010;17:98-110. [doi:10.1016/j.ccr.2009.12.020](https://doi.org/10.1016/j.ccr.2009.12.020)
3. Wang Q, et al. Tumor evolution of glioma-intrinsic gene expression subtypes associates with immunological changes in the microenvironment. *Cancer Cell* 2017;32:42-56. [doi:10.1016/j.ccell.2017.06.003](https://doi.org/10.1016/j.ccell.2017.06.003)

---

[Previous: Searching for Predictive Biomarkers](Lesson23.md) | [Next: Is the Neural Cluster Real?](Lesson25.md)
