# Lesson 23: Searching for Predictive Biomarkers

Script: [`R/Lesson23.R`](../R/Lesson23.R). Run from the project root with `Rscript R/Lesson23.R`.

**Question.** Does any gene identify patients who benefit from temozolomide?

## Prognostic or predictive

A prognostic marker relates to outcome whatever the treatment. A predictive marker identifies who benefits from a treatment ([1](#references)). The second claim requires a treatment by marker interaction and, ideally, randomized data.

## Method

For each gene: `Surv(OS, Censor) ~ Chemo * Gene + Age + Grade`. The interaction p-values are adjusted for 19,546 tests ([2](#references)).

## Result

**No gene passes FDR < 0.05.** The lowest FDR is 0.10.

This lesson is about that result. A genome-wide screen always returns a top-ranked gene. Plotting its survival curves would look convincing and mean nothing, so the script draws them only if a gene passes. It plots the p-value distribution instead.

![Distribution of interaction p-values](../plots/Lesson23_Interaction_Pvalues.png)

With no interactions and a correct model, the histogram would be flat. Here small p-values are in excess: 1,745 genes fall below 0.05, against 977 expected. Possible reasons are weak effects spread across many genes, correlation between genes, or misspecification, such as the non-proportional effect of grade (Lesson 6) or confounded treatment. The excess does not identify any single gene.

## Limits

- Absence of a hit does not prove absence of an effect. Interaction tests have low power (Lesson 15).
- Treatment was not randomized and treatment dates are missing.
- The top-ranked entries are mostly uncharacterized transcripts, which is typical of noise.

## References

1. Ballman KV. Biomarker: predictive or prognostic? *J Clin Oncol* 2015;33:3968-3971. [doi:10.1200/JCO.2015.63.3651](https://doi.org/10.1200/JCO.2015.63.3651)
2. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

---

[Previous: Gene Set Enrichment Analysis](Lesson22.md) | [Next: Transcriptomic Subtypes](Lesson24.md)
