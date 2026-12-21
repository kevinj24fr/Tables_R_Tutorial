# Lesson 20: Differential Expression, Replication and Prognostic Genes

Script: [`R/Lesson20.R`](../R/Lesson20.R). Run from the project root with `Rscript R/Lesson20.R`.

**Question.** Which genes differ between IDH-wildtype and IDH-mutant glioma, and does the answer hold in a second cohort?

## Method

**Match the test to the data.**

| Cohort | Data | Method |
|---|---|---|
| CGGA 325 (discovery) | Normalized values | limma-trend on log2 values ([1](#references), [2](#references)) |
| CGGA 693 (replication) | Read counts | DESeq2 ([3](#references)) |

The script checks this with `is_count_matrix()` before fitting. P-values are adjusted for the false discovery rate (FDR) ([4](#references)).

## Result

| Step | Genes |
|---|---|
| Tested in the discovery cohort | 19,546 |
| FDR < 0.01 and absolute log2 fold change > 2 | 126 |
| Also measured in the 693 cohort | 122 |
| Replicated: same direction and FDR < 0.05 | **122** |

Every testable gene replicated in patients who share no identifiers with the discovery cohort.

At FDR < 0.01 alone, 12,425 genes differ. IDH status is accompanied by differences in grade, age and cell composition, so a small p-value here is common. Effect size and replication carry the evidence.

## Genome-wide survival screen

The second part fits one Cox model per gene. TXLNA ranks first. This does not make it a useful biomarker: the screen is unadjusted, and in breast cancer most random gene signatures are associated with outcome because so many genes track proliferation ([5](#references)).

## Limits

- The replication cohort comes from the same consortium. A cohort from another population and platform is a stronger test.
- Splitting expression at the median discards information ([6](#references)). The Kaplan-Meier plot is for display.
- Bulk differences can reflect cell composition rather than regulation in tumor cells (Lesson 32).

## References

1. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
2. Law CW, et al. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biol* 2014;15:R29. [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29)
3. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
4. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
5. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Comput Biol* 2011;7:e1002240. [doi:10.1371/journal.pcbi.1002240](https://doi.org/10.1371/journal.pcbi.1002240)
6. Royston P, Altman DG, Sauerbrei W. Dichotomizing continuous predictors in multiple regression: a bad idea. *Stat Med* 2006;25:127-141. [doi:10.1002/sim.2331](https://doi.org/10.1002/sim.2331)

---

[Previous: Principal Component Analysis of Expression Data](Lesson19.md) | [Next: An Integrated Clinical and Genomic Model](Lesson21.md)
