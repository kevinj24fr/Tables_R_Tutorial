# Clinical and Transcriptomic Data Analysis in R

[![R](https://img.shields.io/badge/R-4.4%2B-blue.svg)](https://www.r-project.org/)
[![Tests](https://github.com/kevinj24fr/Tables_R_Tutorial/actions/workflows/tests.yml/badge.svg)](https://github.com/kevinj24fr/Tables_R_Tutorial/actions/workflows/tests.yml)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Forty-two lessons that take real glioma cohorts from the first histogram to pretrained AI models, conformal prediction, target trial emulation and single-nucleus data. Each lesson is one runnable R script with a short written guide.

The data come from the Chinese Glioma Genome Atlas ([1](#references)): 325 patients for development and 693 for validation. The single-nucleus lesson uses the CARE glioblastoma study ([7](#references)).

## What this tutorial emphasizes

- **Fit the method to the data.** Count models are used only on read counts ([2](#references)). Normalized values are analyzed with limma ([3](#references)).
- **Outcomes are never imputed.** Missing covariates are multiply imputed and pooled with Rubin's rules ([4](#references)).
- **The patient is the statistical unit.**
- **Negative results are reported as such.** Several lessons end without a finding, on purpose.
- **Methods are tested before use.** Newer methods are first run on simulated data with a known answer.
- **Validation decides.** Models are judged by discrimination, calibration and net benefit, preferably in patients they have not seen ([5](#references)).

## Selected results

| Question | Answer | Lesson |
|---|---|---|
| Do IDH-associated genes replicate in a second cohort? | 122 of 122 testable genes replicate | [20](docs/Lesson20.md) |
| Does a gene signature improve on clinical variables? | C-index 0.748 to 0.806; gain 0.005 to 0.120 (95% interval) | [21](docs/Lesson21.md) |
| Does any gene predict benefit from temozolomide? | None of 19,546 at FDR < 0.05 | [23](docs/Lesson23.md) |
| Does adding 1p/19q improve external discrimination? | No: C-index 0.710 and 0.711, despite p = 2e-8 in development | [34](docs/Lesson34.md) |
| Does a random survival forest beat Cox regression? | No: 0.702 versus 0.710 in external patients | [36](docs/Lesson36.md) |
| Do pretrained AI models beat Cox regression? | Not reliably: C-index 0.729 and 0.731 versus 0.719; both intervals include zero | [37](docs/Lesson37.md) |
| Does a gene signature beat random genes? | Not here: 94th percentile of random sets, and no gain over clinical variables | [38](docs/Lesson38.md) |
| Would another sample select the same genes? | No: 525 genes across 200 samples, none in more than half | [39](docs/Lesson39.md) |
| Can a 90% survival bound be trusted in new patients? | On average: coverage 0.915 in external patients | [40](docs/Lesson40.md) |
| Can a useless treatment look effective? | Yes: hazard ratio 0.41 from immortal time alone (simulation) | [41](docs/Lesson41.md) |
| What happens when nuclei are counted instead of patients? | 93% false positives in tests of cell composition, where 5% are expected | [42](docs/Lesson42.md) |

![Log2 fold changes between IDH-wildtype and IDH-mutant glioma in two independent cohorts](plots/Lesson20_Replication_693.png)

*IDH-wildtype versus IDH-mutant glioma. Fold changes in the 325-patient cohort (limma) and the 693-patient cohort (DESeq2 on read counts). Lesson 20.*

## Quick start

```bash
git clone https://github.com/kevinj24fr/Tables_R_Tutorial.git
cd Tables_R_Tutorial
Rscript R/setup.R          # install packages, once
Rscript tests/test_utils.R # check the installation
Rscript R/Lesson1.R        # run a lesson
```

Run every script from the project root. Plots are written to `plots/`.

- Lessons 1 to 33 run with the files in this repository. Lesson 20 skips its replication section if the validation cohort is missing.
- Lessons 34 to 40 need the CGGA 693 cohort. See [Data/README.md](Data/README.md) for the download.
- Lesson 37 also uses Python 3.12 for the pretrained models. It runs without them if Python is not set up.
- Lesson 41 simulates its data and needs no files. Lesson 42 uses the files in `Data/CARE`.
- Lesson 26 needs the output of Lesson 24.
- Most lessons finish within a minute. Lesson 20 takes about three minutes with the replication section, Lessons 37 and 39 about two.

The results were produced with R 4.5.1. `renv.lock` records the package versions. To install exactly these versions into a separate project library:

```r
install.packages("renv")
renv::init(bare = TRUE)
renv::restore()
```

## Lessons

### Part 1. Clinical data (1-11)

| Lesson | Topic |
|---|---|
| [1](docs/Lesson01.md) | Setup and First Plots |
| [2](docs/Lesson02.md) | Descriptive Statistics |
| [3](docs/Lesson03.md) | Categorical Variables |
| [4](docs/Lesson04.md) | Kaplan-Meier Survival by IDH Status |
| [5](docs/Lesson05.md) | The Log-Rank Test |
| [6](docs/Lesson06.md) | Multivariable Cox Regression and Multiple Imputation |
| [7](docs/Lesson07.md) | Tests for Categorical Association |
| [8](docs/Lesson08.md) | Comparing Two Groups on a Continuous Variable |
| [9](docs/Lesson09.md) | Logistic Regression |
| [10](docs/Lesson10.md) | Correlation |
| [11](docs/Lesson11.md) | ANOVA |

### Part 2. Prognostic modelling (12-18)

| Lesson | Topic |
|---|---|
| [12](docs/Lesson12.md) | A Complete Survival Workflow |
| [13](docs/Lesson13.md) | Machine Learning Basics: Random Forest |
| [14](docs/Lesson14.md) | Combining IDH and MGMT |
| [15](docs/Lesson15.md) | Testing an Interaction: Temozolomide and MGMT |
| [16](docs/Lesson16.md) | Adjusted Analysis of Radiotherapy |
| [17](docs/Lesson17.md) | A Point-Based Prognostic Score |
| [18](docs/Lesson18.md) | Validation with a Train-Test Split |

### Part 3. Transcriptomics (19-27)

| Lesson | Topic |
|---|---|
| [19](docs/Lesson19.md) | Principal Component Analysis of Expression Data |
| [20](docs/Lesson20.md) | Differential Expression, Replication and Prognostic Genes |
| [21](docs/Lesson21.md) | An Integrated Clinical and Genomic Model |
| [22](docs/Lesson22.md) | Gene Set Enrichment Analysis |
| [23](docs/Lesson23.md) | Searching for Predictive Biomarkers |
| [24](docs/Lesson24.md) | Transcriptomic Subtypes |
| [25](docs/Lesson25.md) | Is the Neural Cluster Real? |
| [26](docs/Lesson26.md) | Clinical Meaning of the Subtypes |
| [27](docs/Lesson27.md) | Scoring Gene Signatures per Patient |

### Part 4. Evaluation, causal inference and tissue composition (28-33)

| Lesson | Topic |
|---|---|
| [28](docs/Lesson28.md) | Time-Dependent AUC |
| [29](docs/Lesson29.md) | Calibration |
| [30](docs/Lesson30.md) | Bootstrap Internal Validation |
| [31](docs/Lesson31.md) | Propensity Score Matching and Its Limits |
| [32](docs/Lesson32.md) | Cell Type Composition from Bulk RNA-seq |
| [33](docs/Lesson33.md) | Weighted Gene Co-expression Network Analysis |

### Part 5. External validation and AI models (34-37)

| Lesson | Topic |
|---|---|
| [34](docs/Lesson34.md) | Nomogram and External Validation |
| [35](docs/Lesson35.md) | Decision Curve Analysis |
| [36](docs/Lesson36.md) | Random Survival Forest versus Cox |
| [37](docs/Lesson37.md) | Do Pretrained AI Models Beat Cox Regression? |

### Part 6. Testing the claims (38-41)

| Lesson | Topic |
|---|---|
| [38](docs/Lesson38.md) | Is a Gene Signature Better Than Random Genes? |
| [39](docs/Lesson39.md) | Would Another Sample Give the Same Model? |
| [40](docs/Lesson40.md) | How Sure Is the Prediction for One Patient? |
| [41](docs/Lesson41.md) | Emulating a Target Trial |

### Part 7. Single-nucleus data (42)

| Lesson | Topic |
|---|---|
| [42](docs/Lesson42.md) | Thousands of Cells, Few Patients |

A summary of the main analyses is in [docs/report.md](docs/report.md).

## Repository layout

```
R/        setup.R, utils.R and one script per lesson
python/   pretrained models for Lesson 37
docs/     one guide per lesson, and the report
Data/     clinical and expression data, with documentation
tests/    checks for the shared functions, run on every push
plots/    figures written by the lessons
renv.lock package versions used for the results
```

## Limits of the dataset

- The cohort mixes primary, recurrent and secondary tumors, and includes some pediatric patients.
- Treatment was not randomized, and treatment dates are not recorded. Treatment comparisons show associations only.
- Performance status and extent of resection are missing.
- Molecular data cover IDH, 1p/19q and MGMT. A full WHO 2021 diagnosis needs further markers ([6](#references)).
- The material is for teaching. It is not for clinical use.

## Citation

If you use the data, cite CGGA ([1](#references)) and, for Lesson 42, the CARE study ([7](#references)). The code is released under the [MIT License](LICENSE).

## References

1. Zhao Z, et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. *Genomics Proteomics Bioinformatics* 2021;19:1-12. [doi:10.1016/j.gpb.2020.10.005](https://doi.org/10.1016/j.gpb.2020.10.005)
2. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
3. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
4. White IR, Royston P. Imputing missing covariate values for the Cox model. *Stat Med* 2009;28:1982-1998. [doi:10.1002/sim.3618](https://doi.org/10.1002/sim.3618)
5. Collins GS, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ* 2024;385:e078378. [doi:10.1136/bmj-2023-078378](https://doi.org/10.1136/bmj-2023-078378)
6. Louis DN, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology* 2021;23:1231-1251. [doi:10.1093/neuonc/noab106](https://doi.org/10.1093/neuonc/noab106)
7. Spitzer A, et al. Deciphering the longitudinal trajectories of glioblastoma ecosystems by integrative single-cell genomics. *Nat Genet* 2025;57:1168-1178. [doi:10.1038/s41588-025-02168-4](https://doi.org/10.1038/s41588-025-02168-4)
