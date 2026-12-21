# Scripts

Run all scripts from the project root:

```bash
Rscript R/setup.R
Rscript R/Lesson1.R
```

| File | Purpose |
|---|---|
| `setup.R` | Installs CRAN and Bioconductor packages |
| `utils.R` | Shared functions, listed below |
| [`Lesson1.R`](Lesson1.R) | Setup and First Plots ([guide](../docs/Lesson01.md)) |
| [`Lesson2.R`](Lesson2.R) | Descriptive Statistics ([guide](../docs/Lesson02.md)) |
| [`Lesson3.R`](Lesson3.R) | Categorical Variables ([guide](../docs/Lesson03.md)) |
| [`Lesson4.R`](Lesson4.R) | Kaplan-Meier Survival by IDH Status ([guide](../docs/Lesson04.md)) |
| [`Lesson5.R`](Lesson5.R) | The Log-Rank Test ([guide](../docs/Lesson05.md)) |
| [`Lesson6.R`](Lesson6.R) | Multivariable Cox Regression and Multiple Imputation ([guide](../docs/Lesson06.md)) |
| [`Lesson7.R`](Lesson7.R) | Tests for Categorical Association ([guide](../docs/Lesson07.md)) |
| [`Lesson8.R`](Lesson8.R) | Comparing Two Groups on a Continuous Variable ([guide](../docs/Lesson08.md)) |
| [`Lesson9.R`](Lesson9.R) | Logistic Regression ([guide](../docs/Lesson09.md)) |
| [`Lesson10.R`](Lesson10.R) | Correlation ([guide](../docs/Lesson10.md)) |
| [`Lesson11.R`](Lesson11.R) | ANOVA ([guide](../docs/Lesson11.md)) |
| [`Lesson12.R`](Lesson12.R) | A Complete Survival Workflow ([guide](../docs/Lesson12.md)) |
| [`Lesson13.R`](Lesson13.R) | Machine Learning Basics: Random Forest ([guide](../docs/Lesson13.md)) |
| [`Lesson14.R`](Lesson14.R) | Combining IDH and MGMT ([guide](../docs/Lesson14.md)) |
| [`Lesson15.R`](Lesson15.R) | Testing an Interaction: Temozolomide and MGMT ([guide](../docs/Lesson15.md)) |
| [`Lesson16.R`](Lesson16.R) | Adjusted Analysis of Radiotherapy ([guide](../docs/Lesson16.md)) |
| [`Lesson17.R`](Lesson17.R) | A Point-Based Prognostic Score ([guide](../docs/Lesson17.md)) |
| [`Lesson18.R`](Lesson18.R) | Validation with a Train-Test Split ([guide](../docs/Lesson18.md)) |
| [`Lesson19.R`](Lesson19.R) | Principal Component Analysis of Expression Data ([guide](../docs/Lesson19.md)) |
| [`Lesson20.R`](Lesson20.R) | Differential Expression, Replication and Prognostic Genes ([guide](../docs/Lesson20.md)) |
| [`Lesson21.R`](Lesson21.R) | An Integrated Clinical and Genomic Model ([guide](../docs/Lesson21.md)) |
| [`Lesson22.R`](Lesson22.R) | Gene Set Enrichment Analysis ([guide](../docs/Lesson22.md)) |
| [`Lesson23.R`](Lesson23.R) | Searching for Predictive Biomarkers ([guide](../docs/Lesson23.md)) |
| [`Lesson24.R`](Lesson24.R) | Transcriptomic Subtypes ([guide](../docs/Lesson24.md)) |
| [`Lesson25.R`](Lesson25.R) | Is the Neural Cluster Real? ([guide](../docs/Lesson25.md)) |
| [`Lesson26.R`](Lesson26.R) | Clinical Meaning of the Subtypes ([guide](../docs/Lesson26.md)) |
| [`Lesson27.R`](Lesson27.R) | Scoring Gene Signatures per Patient ([guide](../docs/Lesson27.md)) |
| [`Lesson28.R`](Lesson28.R) | Time-Dependent AUC ([guide](../docs/Lesson28.md)) |
| [`Lesson29.R`](Lesson29.R) | Calibration ([guide](../docs/Lesson29.md)) |
| [`Lesson30.R`](Lesson30.R) | Bootstrap Internal Validation ([guide](../docs/Lesson30.md)) |
| [`Lesson31.R`](Lesson31.R) | Propensity Score Matching and Its Limits ([guide](../docs/Lesson31.md)) |
| [`Lesson32.R`](Lesson32.R) | Cell Type Composition from Bulk RNA-seq ([guide](../docs/Lesson32.md)) |
| [`Lesson33.R`](Lesson33.R) | Weighted Gene Co-expression Network Analysis ([guide](../docs/Lesson33.md)) |
| [`Lesson34.R`](Lesson34.R) | Nomogram and External Validation ([guide](../docs/Lesson34.md)) |
| [`Lesson35.R`](Lesson35.R) | Decision Curve Analysis ([guide](../docs/Lesson35.md)) |
| [`Lesson36.R`](Lesson36.R) | Random Survival Forest versus Cox ([guide](../docs/Lesson36.md)) |
| [`Lesson37.R`](Lesson37.R) | Do Pretrained AI Models Beat Cox Regression? ([guide](../docs/Lesson37.md)) |
| [`Lesson38.R`](Lesson38.R) | Is a Gene Signature Better Than Random Genes? ([guide](../docs/Lesson38.md)) |
| [`Lesson39.R`](Lesson39.R) | Would Another Sample Give the Same Model? ([guide](../docs/Lesson39.md)) |
| [`Lesson40.R`](Lesson40.R) | How Sure Is the Prediction for One Patient? ([guide](../docs/Lesson40.md)) |
| [`Lesson41.R`](Lesson41.R) | Emulating a Target Trial ([guide](../docs/Lesson41.md)) |
| [`Lesson42.R`](Lesson42.R) | Thousands of Cells, Few Patients ([guide](../docs/Lesson42.md)) |
| `prepare_care.R` | Builds the files in `Data/CARE` from the public counts. Not needed to run the lessons |

## Shared functions

| Function | Purpose |
|---|---|
| `load_clinical_data()` | Reads the clinical file, standardizes names and types, derives the molecular type |
| `classify_glioma()` | Molecular type from IDH and 1p/19q |
| `impute_clinical_list()` | Multiple imputation of covariates. Removes patients without an outcome |
| `impute_clinical_data()` | First imputed dataset, for plots and teaching |
| `pool_cox()` | Cox estimates pooled with Rubin's rules |
| `cox_table()`, `plot_cox_forest()` | Hazard ratio table and forest plot |
| `c_index()` | Concordance for a score where higher means higher risk |
| `filter_complete_cases()` | Complete cases for named columns. Use before a train-test split |
| `load_rnaseq_data()` | Reads the expression matrix |
| `integrate_data()` | Aligns patients, filters low expression, returns log2 values |
| `is_count_matrix()` | Checks whether a matrix can hold read counts |
| `de_idh_limma()` | limma-trend comparison by IDH status |
| `plot_expression_pca()` | PCA plot colored by a clinical variable |
| `load_cohort_pair()` | Development and external cohort with the same coding, optional scaled expression |
| `cox_score_test()` | Univariable Cox test for every gene |
| `ridge_cox()` | Ridge Cox regression with a fixed penalty |
| `validation_file()` | Path to a validation file, with download instructions if missing |
| `save_plot_both()` | Saves a plot as PDF and PNG |
