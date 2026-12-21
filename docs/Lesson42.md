# Lesson 42: Thousands of Cells, Few Patients

Script: [`R/Lesson42.R`](../R/Lesson42.R). Run from the project root with `Rscript R/Lesson42.R`.

**Question.** What changes in glioblastoma between the primary tumor and the first recurrence?

The data are in the repository. No download is needed.

## Data

The CARE study profiled 429,305 nuclei from 121 tumors of 59 patients with IDH-wildtype glioblastoma ([1](#references), [2](#references)). The files in `Data/CARE` are derived from the public counts (GEO [GSE274546](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274546)). Cell types are those assigned by the authors, from their [code repository](https://github.com/dravishays/GBM-CARE-WT). [`R/prepare_care.R`](../R/prepare_care.R) documents every step.

## Background

Nuclei from one tumor resemble each other. Treating them as independent observations is pseudoreplication, and it produces false discoveries in single-cell studies ([3](#references), [4](#references)).

## Check the design first

The first timepoint is not always the primary tumor:

| | Primary | First recurrence | Second recurrence |
|---|---|---|---|
| Timepoint 1 | 56 | 3 | 0 |
| Timepoint 2 | 0 | 52 | 7 |
| Timepoint 3 | 0 | 0 | 3 |

Comparing timepoints 1 and 2 would mix stages in seven patients. The analysis uses the 52 patients with a primary tumor and a first recurrence.

## Method

1. **Composition.** One difference in cell fraction per patient, Wilcoxon signed-rank test.
2. **Expression.** Add up the counts of all malignant nuclei of a tumor (pseudobulk). Take one log-ratio per patient and gene, and test whether its mean differs from zero with limma ([5](#references)). This uses 40 patients with at least 100 malignant nuclei in both tumors.
3. **Comparison.** Repeat both analyses with the nucleus as the unit.
4. **Negative control.** Swap the two tumors of a patient at random. No systematic difference is left, so 5% of tests should have p < 0.05.

## Result

**Counting nuclei creates findings out of nothing.**

| Swapped labels, expected 5% | Nucleus as unit | Patient as unit |
|---|---|---|
| Cell composition, tests with p < 0.05 | **93%** | 5% |
| Expression, genes with p < 0.05 | **51%** | 5% |
| Expression, genes at FDR < 0.05 (of 2,000) | **893** on average | 0.04 on average |

![False positives](../plots/Lesson42_False_Positives.png)

**The malignant fraction falls at recurrence.** This agrees with the original study.

| Cell type | Mean, primary | Mean, first recurrence | Patients with an increase | FDR |
|---|---|---|---|---|
| Malignant | 64% | 45% | 17 of 52 | 0.006 |
| Oligodendrocyte | 7% | 18% | 35 of 52 | 0.002 |
| Astrocyte | 1% | 4% | 34 of 52 | 0.007 |

No other cell type reaches FDR < 0.05. Counting nuclei gives p < 0.05 for 10 of 11 cell types. Macrophages are an example: p = 1e-163 for nuclei and p = 0.71 for patients.

![Composition change](../plots/Lesson42_Composition_Change.png)

**No gene changes consistently in malignant cells.** Among 22,756 genes, none reaches FDR < 0.05 across patients. In a subset of 2,000 genes, counting nuclei yields 615.

**More nuclei do not replace patients.** The tumor of origin explains 12% of the variance of a median gene. For such a gene, 100 nuclei from one tumor carry as much information as 8 independent nuclei.

## Limits

- Fractions depend on where the surgeon took the sample. More oligodendrocytes at recurrence can mean more surrounding brain in the specimen, not a change in the tumor.
- Fractions add up to 100%. If one cell type falls, others must rise.
- "No gene at FDR < 0.05" is not proof of no change. Changes that differ between patients, or occur in one malignant state, are missed.
- The expression comparison with nuclei as units uses 100 nuclei per tumor and the 2,000 genes with the highest counts.

## What to take away

1. Check what each sample is before comparing samples.
2. Aggregate to the patient, then test.
3. Shuffle the labels. If findings remain, the test is wrong.

## References

1. Spitzer A, et al. Deciphering the longitudinal trajectories of glioblastoma ecosystems by integrative single-cell genomics. *Nat Genet* 2025;57:1168-1178. [doi:10.1038/s41588-025-02168-4](https://doi.org/10.1038/s41588-025-02168-4)
2. Nomura M, et al. The multilayered transcriptional architecture of glioblastoma ecosystems. *Nat Genet* 2025;57:1155-1167. [doi:10.1038/s41588-025-02167-5](https://doi.org/10.1038/s41588-025-02167-5)
3. Squair JW, et al. Confronting false discoveries in single-cell differential expression. *Nat Commun* 2021;12:5692. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)
4. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun* 2021;12:738. [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1)
5. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)

---

[Previous: Emulating a Target Trial](Lesson41.md)
