# Lesson 33: Weighted Gene Co-expression Network Analysis (WGCNA)

## Objective
To learn how to identify co-expressed gene modules and correlate them with clinical traits using WGCNA - the gold standard for network analysis in genomics.

## From Genes to Networks

Previous lessons analyzed genes one at a time. But genes don't act in isolation - they function in networks. WGCNA finds groups of genes that are co-expressed (turn on and off together), suggesting they:
- Share biological function
- Are regulated by common factors
- Participate in the same pathway

## How WGCNA Works

1. **Calculate pairwise correlations** between all genes across all samples
2. **Apply soft thresholding** to emphasize strong correlations (scale-free topology)
3. **Build a network** where genes are nodes and correlations are edges
4. **Identify modules** using hierarchical clustering and dynamic tree cutting
5. **Summarize each module** with a single "eigengene" (first principal component)
6. **Correlate eigengenes with clinical traits**

## Key Outputs

1. **Module-trait correlation heatmap:** Shows which modules correlate with survival, grade, IDH status, etc. Highly significant correlations identify biologically relevant modules.

2. **Hub genes:** Genes with highest "module membership" (correlation with eigengene) are central to the network. These are candidate biomarkers and therapeutic targets.

3. **Module eigengene survival:** Each module can be tested as a prognostic biomarker.

## The Neuronal Module

In this glioma dataset, the Blue module (1210 genes) is strongly associated with survival (r = 0.55). Its hub genes include:
- SYP (synaptophysin)
- SNAP25, SYN1, SYN2 (synaptic proteins)
- GRIN1, GABRA1 (neurotransmitter receptors)

This is a **neuronal differentiation signature**. High neuronal marker expression indicates well-differentiated tumors with better prognosis.

## Advantages Over Single-Gene Analysis

- **Dimensionality reduction:** 20,000 genes → 10-30 modules
- **Biological interpretation:** Modules represent processes, not arbitrary gene lists
- **Robustness:** Module-level signals are more reproducible than single genes
- **Hub gene discovery:** Identifies network drivers, not just differentially expressed genes

## Clinical Relevance

- Identify pathway-level biomarkers
- Find therapeutic targets (hub genes)
- Understand disease biology at systems level
- Generate hypotheses for functional validation
- More reproducible than single-gene signatures

## Computational Notes

- WGCNA requires sufficient samples (ideally > 20)
- Filtering to top variable genes (5000) speeds computation without losing signal
- Soft power selection is critical - always check scale-free topology fit
- Results should be validated in independent datasets
