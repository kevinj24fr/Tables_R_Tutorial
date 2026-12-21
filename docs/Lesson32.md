# Lesson 32: Cell Type Composition from Bulk RNA-seq

Script: [`R/Lesson32.R`](../R/Lesson32.R). Run from the project root with `Rscript R/Lesson32.R`.

**Question.** Which cell populations differ between IDH-wildtype and IDH-mutant tumors?

## Method

MCP-counter ([1](#references)) averages the log expression of marker genes specific to each population. The score allows comparison of **one population across samples**. It does not give fractions, and scores of different populations cannot be compared with each other.

## Result

All ten scores differ by IDH status at FDR < 0.05. Nine are higher in IDH-wildtype tumors. The largest differences are fibroblasts (5.24 versus 3.53) and T cells (1.55 versus 1.24). The cytotoxic lymphocyte score is higher in IDH-mutant tumors.

Hazard ratio per standard deviation, unadjusted: fibroblasts 1.80 (1.60 to 2.03), monocytic lineage 1.45 (1.28 to 1.65), CD8 T cells 1.36 (1.22 to 1.51).

## Interpretation

- The markers were derived largely outside the brain. The "fibroblast" score in glioma may capture vascular and matrix-producing cells, or mesenchymal tumor cells.
- A higher CD8 T cell score accompanies worse survival here. IDH-wildtype tumors have both higher scores and worse outcome, so this is confounded.
- These scores do not predict response to immunotherapy.

## Current practice

Reference-based deconvolution with a glioma single-cell atlas resolves microglia, macrophages, neurons and tumor states. Validate it on simulated mixtures and compare at least two methods.

## A common error

Column names with spaces ("T cells") become "T.cells" in many R functions. A loop that skips unmatched names then drops cell types without warning. The script stops if any name is missing.

## References

1. Becht E, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. *Genome Biol* 2016;17:218. [doi:10.1186/s13059-016-1070-5](https://doi.org/10.1186/s13059-016-1070-5)

---

[Previous: Propensity Score Matching and Its Limits](Lesson31.md) | [Next: Weighted Gene Co-expression Network Analysis](Lesson33.md)
