# Lesson 19: Principal Component Analysis of Expression Data

Script: [`R/Lesson19.R`](../R/Lesson19.R). Run from the project root with `Rscript R/Lesson19.R`.

**Question.** What are the main sources of variation in the transcriptome?

## Know the data first

`CGGA.mRNAseq_325.RSEM.20200506.txt` contains **normalized, non-integer expression values, not read counts**: 99% of non-zero entries are not whole numbers. DESeq2 and its variance-stabilizing transformation model counts ([1](#references)) and must not be applied. Rounding does not turn normalized values into counts. The lessons use log2(x + 1) and keep genes with a value above 1 in at least 10% of patients: 19,546 genes in 313 patients.

## Method

PCA on the 500 most variable genes, colored by IDH, grade and MGMT.

## Result

PC1 explains 36.4% of the variance in these genes and PC2 9.6%.

| Variable | Share of PC1 explained (R²) |
|---|---|
| Grade | 0.44 |
| IDH status | 0.44 |
| MGMT methylation | 0.03 |

Grade and IDH are associated with each other (Lesson 7), so their shares overlap. MGMT status leaves almost no trace on the main axis of variation.

## Limits

- PCA finds the largest variation, whether biological or technical. Color by batch, purity and RNA quality when those are recorded.
- Overlapping groups on PC1 and PC2 may separate on later components.

## References

1. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)

---

[Previous: Validation with a Train-Test Split](Lesson18.md) | [Next: Differential Expression, Replication and Prognostic Genes](Lesson20.md)
