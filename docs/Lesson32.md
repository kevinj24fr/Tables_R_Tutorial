# Lesson 32: Cell Type Deconvolution from Bulk RNA-seq

## Objective
To learn how to estimate the cellular composition of tumor samples from bulk RNA-seq data using computational deconvolution.

## The Mixture Problem

Bulk RNA-seq measures the average expression across ALL cells in a sample. But tumors are heterogeneous mixtures of:
- Cancer cells (various subtypes)
- Immune cells (T cells, macrophages, NK cells)
- Stromal cells (fibroblasts, endothelial cells)

When you see "high expression" of a gene, it could mean:
- The gene is truly upregulated in tumor cells, OR
- Normal expression, but from abundant immune cells

## The Deconvolution Solution

Deconvolution algorithms use cell-type-specific gene signatures to estimate what proportion of each cell type is present. It's like "virtual flow cytometry" from RNA-seq data.

This lesson uses **MCPcounter**, which estimates abundance scores for:
- T cells, CD8 T cells, Cytotoxic lymphocytes
- B lineage, NK cells
- Monocytic lineage, Myeloid dendritic cells
- Neutrophils
- Endothelial cells, Fibroblasts

## Key Findings in Glioma

The deconvolution reveals important biology:

1. **Fibroblast content differs by IDH status:** IDH-wildtype tumors have higher stromal/fibroblast content (consistent with mesenchymal phenotype)

2. **Fibroblasts are prognostic:** HR 1.77 per SD increase - high stromal content predicts worse survival

3. **Limited immune infiltration:** Brain tumors have less T-cell infiltration than other cancers due to the blood-brain barrier

## Interpretation Caveats

- "Fibroblasts" in brain tissue reflects mesenchymal/stromal content, not literal fibroblasts
- Scores are relative abundance, not absolute cell counts
- Methods optimized for solid tumors may be less accurate in brain
- Results should be validated with orthogonal methods (IHC, flow cytometry)

## Clinical Relevance

- Identify "hot" vs "cold" tumors for immunotherapy selection
- Understand why some tumors respond to treatment
- Generate hypotheses about tumor-immune interactions
- Complement single-cell data with larger bulk RNA-seq cohorts
- Stratify patients by microenvironment composition
