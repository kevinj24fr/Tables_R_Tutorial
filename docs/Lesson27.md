# Lesson 27: Scoring Samples for Known Gene Signatures (ssGSEA)

## Objective
To learn how to score individual patient samples against established gene signatures using single-sample Gene Set Enrichment Analysis (ssGSEA). This is the foundation for translating published molecular findings to your own data.

## The Problem: Bridging Discovery and Application

Published studies constantly define new gene signatures - "inflammatory response," "cell cycle activity," "mesenchymal GBM subtype." These signatures represent distilled biological knowledge. But how do you apply them to YOUR patients?

You could manually check each gene, but signatures often contain 50-200 genes. You need a method that:
- Converts a gene list into a single score per patient
- Works regardless of how many signature genes are in your data
- Produces comparable scores across patients

## The Solution: ssGSEA

Single-sample GSEA (ssGSEA) solves this by computing an enrichment score for each gene set in each sample independently:

1. **Rank genes within each sample** by their expression level
2. **Walk through the ranked list**, increasing the score when you hit a signature gene
3. **The final score** reflects whether signature genes are enriched among highly-expressed genes

Unlike standard GSEA (which compares groups), ssGSEA gives you a **per-patient score** - essential for clinical applications.

## The Hallmark Collection

This lesson uses the MSigDB Hallmark collection - 50 well-defined gene sets representing:
- Cancer hallmarks (EMT, angiogenesis, glycolysis)
- Signaling pathways (p53, KRAS, Notch)
- Immune processes (inflammatory response, interferon)
- Metabolic states (oxidative phosphorylation, fatty acid metabolism)

These are consensus signatures, curated to reduce redundancy and noise.

## Key Outputs

1. **Signature-IDH comparison:** Which pathways differ between IDH-mutant and IDH-wildtype tumors? Expect EMT, angiogenesis, and inflammation to be higher in IDH-wildtype (the aggressive phenotype).

2. **Prognostic signatures:** Which pathway scores predict survival? Hazard ratios tell you the risk per 1 SD increase in signature score.

3. **Correlation heatmap:** How do signatures relate to each other? Correlated signatures often represent related biology.

## Clinical Relevance

- Apply ANY published gene signature to your patients
- Compare your cohort with published studies using the same signatures
- Build pathway-level biomarkers (more robust than single genes)
- Foundation for precision medicine: "This patient has high EMT activity"

## What You Learn

After this lesson, you can take a gene signature from any paper and score your patients. This is the translation layer between discovery science and clinical application.
