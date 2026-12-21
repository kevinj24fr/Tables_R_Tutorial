# Lesson 27: Scoring Gene Signatures per Patient

Script: [`R/Lesson27.R`](../R/Lesson27.R). Run from the project root with `Rscript R/Lesson27.R`.

**Question.** How strongly does each tumor express a known program?

## Method

Single-sample GSEA ([1](#references)) ranks genes within each sample and returns one score per gene set and patient. The implementation is in the GSVA package ([2](#references)). The sets are the 50 Hallmark collections ([3](#references)). A median of 92% of the genes in each set are present in the data.

## Result

Signatures that differ most by IDH status include coagulation, epithelial-mesenchymal transition and angiogenesis, all higher in IDH-wildtype, and Hedgehog signaling, higher in IDH-mutant.

Hazard ratio per standard deviation, unadjusted:

| Signature | HR | 95% CI |
|---|---|---|
| Epithelial-mesenchymal transition | 1.97 | 1.73 to 2.24 |
| Apoptosis | 2.01 | 1.76 to 2.30 |
| Glycolysis | 1.92 | 1.70 to 2.18 |
| Hedgehog signaling | 0.56 | 0.49 to 0.64 |

## Interpretation

Many unrelated signatures have a hazard ratio near 2. They are correlated and follow grade and IDH status. A significant signature is the default in glioma, as it is in breast cancer ([4](#references)). Test it against clinical variables and against random gene sets of the same size.

## Limits

- Scores depend on the genes measured and on the other samples when normalized. Do not compare raw values across studies.
- A high score reflects transcript abundance, not pathway activity.

## References

1. Barbie DA, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. *Nature* 2009;462:108-112. [doi:10.1038/nature08460](https://doi.org/10.1038/nature08460)
2. Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. *BMC Bioinformatics* 2013;14:7. [doi:10.1186/1471-2105-14-7](https://doi.org/10.1186/1471-2105-14-7)
3. Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 2015;1:417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)
4. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Comput Biol* 2011;7:e1002240. [doi:10.1371/journal.pcbi.1002240](https://doi.org/10.1371/journal.pcbi.1002240)

---

[Previous: Clinical Meaning of the Subtypes](Lesson26.md) | [Next: Time-Dependent AUC](Lesson28.md)
