# Lesson 33: Weighted Gene Co-expression Network Analysis

Script: [`R/Lesson33.R`](../R/Lesson33.R). Run from the project root with `Rscript R/Lesson33.R`.

**Question.** Which groups of genes vary together, and do they relate to clinical traits?

## Method

WGCNA ([1](#references)) raises gene-gene correlations to a power that suppresses weak links, clusters genes into modules and summarizes each module by its first principal component, the eigengene. The input is the 5,000 most variable genes.

## Result

The selected power is 12 (scale-free fit R² = 0.89).

| Module | Genes |
|---|---|
| Turquoise | 1434 |
| Blue | 705 |
| Brown | 289 |
| Yellow | 264 |
| Green | 99 |
| Red | 37 |
| Unassigned (grey) | 2172 |

The blue module has the strongest correlation with survival time (r = 0.52).

## Interpretation

Correlation with survival time ignores censoring and serves only to rank modules. The script therefore also fits a Cox model to the module eigengene. That model is unadjusted, so a link to grade or IDH status is the first explanation to check.

## Limits

- Hub genes are highly connected. This does not make them drivers.
- Modules in bulk tissue often represent cell types. Compare them with Lesson 32.
- Test whether modules are preserved in the 693 cohort before interpreting them.

## Technical note

Multithreading can hang on macOS, so the script runs on a single thread.

## References

1. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics* 2008;9:559. [doi:10.1186/1471-2105-9-559](https://doi.org/10.1186/1471-2105-9-559)

---

[Previous: Cell Type Composition from Bulk RNA-seq](Lesson32.md) | [Next: Nomogram and External Validation](Lesson34.md)
