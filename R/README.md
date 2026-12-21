# R Scripts Documentation

> Complete guide to the Clinical Data Analysis lessons

This directory contains all the R scripts for the tutorial, structured as sequential lessons. Each script is self-contained and can be run independently, provided the necessary packages are installed via `setup.R`.

## Getting Started
1.  **Install Packages**: Before running any lesson, execute the `setup.R` script to install all required packages:
```r
source("R/setup.R")
```
2.  **Run Lessons**: After installing packages, you can run individual lessons. For example, to run Lesson 1:
```r
source("R/Lesson1.R")
```
3.  **Follow Lessons Sequentially**: Work through `Lesson1.R`, `Lesson2.R`, and so on. We strongly recommend following the numerical order, as later lessons build on concepts from earlier ones. It is expected that a clinician should complete all 26 lessons to be considered "certified".

## Script Index
-   `setup.R`: Installs all required CRAN and Bioconductor packages.
-   `utils.R`: Contains helper functions for data loading, cleaning, and plotting, used across multiple lessons.
-   `Lesson1.R`: Introduction to Data Loading and Basic Visualization.
-   `Lesson2.R`: Descriptive Statistics.
-   `Lesson3.R`: Clinical Visualization.
-   `Lesson4.R`: Kaplan–Meier Analysis.
-   `Lesson5.R`: Log-Rank Testing.
-   `Lesson6.R`: Cox Regression.
-   `Lesson7.R`: Association Testing.
-   `Lesson8.R`: Group Comparisons.
-   `Lesson9.R`: Logistic Regression.
-   `Lesson10.R`: Correlation Analysis.
-   `Lesson11.R`: ANOVA/MANOVA.
-   `Lesson12.R`: Clinical Survival Extensions.
-   `Lesson13.R`: ML Basics (Feature Importance).
-   `Lesson14.R`: Joint Risk Groups (IDH × MGMT).
-   `Lesson15.R`: TMZ × MGMT Interaction.
-   `Lesson16.R`: Radiotherapy Adjusted Analysis.
-   `Lesson17.R`: Parsimonious Prognostic Score.
-   `Lesson18.R`: Comprehensive transcriptomic subtype discovery with differential expression and pathway analysis.
-   `Lesson19.R`: Biological validation of rare molecular subtypes - contamination detection and quality control.
-   `Lesson20.R`: Clinical and Prognostic Characterization of Transcriptomic Subtypes.

## Dataset
- See [Data/README.md](../Data/README.md) for variable documentation.

## Troubleshooting
- See [docs/](../docs/) for lesson explanations and clinical interpretation tips.

**Last updated:** 2025