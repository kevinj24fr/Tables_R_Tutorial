# Data

Lessons 1 to 40 use the Chinese Glioma Genome Atlas (CGGA) ([1](#references)), <http://www.cgga.org.cn>. Lesson 42 uses the CARE glioblastoma study ([3](#references)).

| File | Content | In repository |
|---|---|---|
| `ClinicalData.xlsx` | Clinical data, 325 patients | Yes |
| `CGGA.mRNAseq_325.RSEM.20200506.txt` | Normalized expression, 24,326 genes in 325 patients | Yes |
| `Validation_Cohort/CGGA.mRNAseq_693_clinical.20200506.txt` | Clinical data, 693 patients | No, download |
| `Validation_Cohort/CGGA.mRNAseq_693.Read_Counts-genes.20220620.txt` | Read counts, 693 patients | No, download |
| `Validation_Cohort/CGGA.mRNAseq_693.RSEM-genes.20200506.txt` | Normalized expression, 693 patients | No, download |

## CARE single-nucleus data

Derived from the public counts (GEO [GSE274546](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274546)) and the cell types published by the authors ([GBM-CARE-WT](https://github.com/dravishays/GBM-CARE-WT), MIT License) with `R/prepare_care.R`.

| File | Content |
|---|---|
| `CARE/care_samples.csv` | 121 tumors: patient, timepoint, stage from GEO, nuclei per cell type |
| `CARE/care_pseudobulk.rds` | Summed read counts per tumor, for malignant cells and macrophages (TAM) |
| `CARE/care_malignant_nuclei.rds` | 100 malignant nuclei per tumor, 2,000 genes |

`Timepoint` is the order of sampling. Use `Stage` to select primary and recurrent tumors.

## Validation cohort

1. Open <http://www.cgga.org.cn/download.jsp>.
2. Download the clinical data, the read counts and the RSEM expression of the **mRNAseq_693** dataset.
3. Unzip the files into `Data/Validation_Cohort/`.

Lessons 34 to 36 need the clinical file. The replication section of Lesson 20 also needs the read counts. Lessons 37 to 39 need the clinical and RSEM files, Lesson 40 the clinical file.

## The expression matrix is not a count matrix

The 325 file contains normalized values: 99% of non-zero entries are not whole numbers. Do not use it with DESeq2 or edgeR, and do not round it. Use log2(x + 1) with limma. Read counts are available for the 693 cohort.

## Clinical variables

| Variable | Type | Values | Missing |
|---|---|---|---|
| `CGGA_ID` | character | Patient identifier | 0 |
| `PRS_type` | factor | Primary, Recurrent, Secondary | 4 |
| `Histology` | character | CGGA histology code | 4 |
| `Grade` | factor | WHO II, WHO III, WHO IV | 4 |
| `Gender` | factor | Female, Male | 0 |
| `Age` | numeric | Years | 0 |
| `OS` | numeric | Overall survival, days | 12 |
| `Censor` | numeric | **1 = died, 0 = alive at last contact** | 9 |
| `Radio_status` | numeric | 1 = treated, 0 = untreated | 15 |
| `Chemo_status` | numeric | 1 = temozolomide, 0 = untreated | 21 |
| `IDH_mutation_status` | factor | Mutant, Wildtype | 1 |
| `1p19q_codeletion_status` | factor | Codel, Non-codel | 8 |
| `MGMTp_methylation_status` | factor | methylated, un-methylated | 19 |
| `Glioma_type` | factor | Derived from IDH and 1p/19q | 4 |

`Censor` is an event indicator despite its name.

`Glioma_type` applies the IDH and 1p/19q rules of the WHO 2021 classification ([2](#references)). It is not a complete diagnosis.

## Handling of missing data

- Patients without survival time or event status are excluded (12 of 325).
- Missing covariates are multiply imputed (`impute_clinical_list()`).
- Lessons with a train-test split use complete cases.
- `load_clinical_data()` warns "NAs introduced by coercion". This is expected: the file stores missing numbers as the text "NA".

## Loading

```r
source("R/utils.R")
load_required_packages(c("readxl", "dplyr"))
clinical <- load_clinical_data("Data/ClinicalData.xlsx")
```

## References

1. Zhao Z, et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. *Genomics Proteomics Bioinformatics* 2021;19:1-12. [doi:10.1016/j.gpb.2020.10.005](https://doi.org/10.1016/j.gpb.2020.10.005)
2. Louis DN, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology* 2021;23:1231-1251. [doi:10.1093/neuonc/noab106](https://doi.org/10.1093/neuonc/noab106)
3. Spitzer A, et al. Deciphering the longitudinal trajectories of glioblastoma ecosystems by integrative single-cell genomics. *Nat Genet* 2025;57:1168-1178. [doi:10.1038/s41588-025-02168-4](https://doi.org/10.1038/s41588-025-02168-4)
