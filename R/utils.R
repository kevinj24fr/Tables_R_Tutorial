# ===============================================================
# UTILITY FUNCTIONS FOR CLINICAL DATA ANALYSIS TUTORIALS
#
# This script contains helper functions that are used across multiple
# lessons. Sourcing this file (`source("R/utils.R")`) makes these
# functions available in your R session, which helps keep the main
# lesson scripts cleaner and more focused on the analysis itself.
# ===============================================================

#' @title Load Required R Packages
#' @description Checks if a vector of packages are installed and loads them.
#'   Stops with an error if a package is missing.
#' @param packages A character vector of package names.
load_required_packages <- function(packages) {
  for (pkg in packages) {
    # 'require' is used inside functions to load packages.
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      stop(paste0("Package not available: ", pkg, ". Please run source('R/setup.R') first."))
    }
  }
}

#' @title Molecular Glioma Type from IDH and 1p/19q
#' @description Applies the IDH and 1p/19q rules of the WHO 2021 classification.
#'   This is NOT a full WHO 2021 diagnosis: TERT promoter, EGFR, chromosome 7/10
#'   and CDKN2A/B status are not available in this dataset.
classify_glioma <- function(idh, codel) {
  idh <- as.character(idh)
  codel <- as.character(codel)
  type <- ifelse(idh == "Wildtype", "IDH-wildtype",
                 ifelse(codel == "Codel", "Oligodendroglioma", "Astrocytoma, IDH-mutant"))
  factor(type, levels = c("Oligodendroglioma", "Astrocytoma, IDH-mutant", "IDH-wildtype"))
}

#' @title Load and Preprocess Clinical Data
#' @description Reads the clinical dataset from an Excel file, standardizes
#'   column names, converts columns to the correct data types (numeric/factor),
#'   and performs basic data validation.
#' @param path The file path to the clinical data Excel file.
#' @return A preprocessed data frame.
load_clinical_data <- function(path = "Data/ClinicalData.xlsx") {
  if (!file.exists(path)) {
    stop(paste0("ERROR: Data file not found at", path))
  }
  df <- readxl::read_excel(path)

  # --- Standardize Column Names ---
  # Renames verbose columns to shorter, more script-friendly names.
  rename_map <- c(
    "Censor (alive=0; dead=1)" = "Censor",
    "Chemo_status (TMZ treated=1;un-treated=0)" = "Chemo_status",
    "Radio_status (treated=1;un-treated=0)" = "Radio_status"
  )
  names(df) <- dplyr::recode(names(df), !!!rename_map)

  # --- Set Correct Data Types ---
  # Ensure numeric columns are stored as numbers and categorical as factors.
  numeric_cols <- c("Age", "OS", "Censor", "Chemo_status", "Radio_status")
  for (col in numeric_cols) {
    if (col %in% names(df)) df[[col]] <- as.numeric(df[[col]])
  }
  factor_cols <- c("Grade", "Gender", "PRS_type", "IDH_mutation_status", "MGMTp_methylation_status",
                   "1p19q_codeletion_status")
  for (col in factor_cols) {
    if (col %in% names(df)) {
      # Convert text "NA", "Unknown" etc. to proper NA values.
      clean_vals <- dplyr::na_if(as.character(df[[col]]), "NA")
      clean_vals <- dplyr::na_if(clean_vals, "Unknown")
      df[[col]] <- factor(clean_vals)
    }
  }

  if (all(c("IDH_mutation_status", "1p19q_codeletion_status") %in% names(df))) {
    df$Glioma_type <- classify_glioma(df$IDH_mutation_status, df[["1p19q_codeletion_status"]])
  }

  # --- Basic Data Validation ---
  if (all(c("OS", "Censor") %in% names(df))) {
    if (any(df$OS < 0, na.rm = TRUE)) warning("OS contains negative values.")
    if (!all(df$Censor %in% c(0, 1, NA))) warning("Censor column should only contain 0, 1, or NA.")
  }
  return(df)
}

#' @title Convert Days to Months
#' @description A simple helper to make plot axes more readable.
#' @param days A numeric value or vector of days.
#' @return The equivalent number of months.
to_months <- function(days) {
  days / 30.4375
}

#' @title Ensure the 'plots' Directory Exists
#' @description Checks for the 'plots' directory and creates it if it doesn't exist.
ensure_plots_dir <- function(path = "plots") {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
}

#' @title Save a ggplot to Both PNG and PDF
#' @description A convenience function to save a plot in two common formats.
#' @param plot_obj The ggplot object to save.
#' @param base_filename The base name for the output file (without extension).
save_plot_both <- function(plot_obj, base_filename, path = "plots", width = 8, height = 6) {
  ensure_plots_dir(path)
  ggplot2::ggsave(file.path(path, paste0(base_filename, ".png")), plot = plot_obj, width = width, height = height, dpi = 300)
  ggplot2::ggsave(file.path(path, paste0(base_filename, ".pdf")), plot = plot_obj, width = width, height = height)
}

#' Save a list of ggplot objects to both PDF and PNG formats.
#'
#' This function iterates over a list of ggplot objects and saves each one
#' as both a PDF and a PNG file in the 'plots' directory.
#'
#' @param plot_list A list of ggplot objects.
#' @param base_filename The base name for the output files.
#' @return Invisible NULL.
save_plot_list_both <- function(plot_list, base_filename) {
  # Ensure the 'plots' directory exists.
  ensure_plots_dir()
  # Loop through the list of plots
  for (i in seq_along(plot_list)) {
    # Create a unique filename for each plot
    filename_with_index <- paste0(base_filename, "_", i)
    pdf_path <- file.path("plots", paste0(filename_with_index, ".pdf"))
    png_path <- file.path("plots", paste0(filename_with_index, ".png"))

    # Save to PDF
    ggplot2::ggsave(
      pdf_path,
      plot = plot_list[[i]],
      width = 8,
      height = 6,
      units = "in",
      device = "pdf"
    )

    # Save to PNG
    ggplot2::ggsave(
      png_path,
      plot = plot_list[[i]],
      width = 1200,
      height = 900,
      units = "px",
      dpi = 150,
      bg = "white"
    )
  }
}

#' Impute Missing Clinical Covariates
#'
#' @description
#' Fills in missing COVARIATES with multiple imputation (`mice`).
#'
#' Survival outcomes are never imputed. Patients with a missing survival time or
#' event status are removed first: inventing an outcome and then analysing it as
#' if it had been observed is not valid. The outcome does inform the imputation
#' of covariates, through the event indicator and the Nelson-Aalen cumulative
#' hazard (White & Royston, Statistics in Medicine, 2009).
#'
#' @param df The clinical data frame from `load_clinical_data`.
#' @param m Number of imputed datasets.
#' @param seed A random seed for reproducibility.
#' @return A list of `m` completed data frames.
impute_clinical_list <- function(df, m = 5, seed = 123) {
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package not available: mice. Please run source('R/setup.R') first.")
  }
  df <- as.data.frame(df)
  has_outcome <- !is.na(df$OS) & !is.na(df$Censor)
  if (any(!has_outcome)) {
    message("Removed ", sum(!has_outcome), " patients with missing survival outcome; ",
            sum(has_outcome), " remain.")
  }
  df <- df[has_outcome, ]

  covariates <- c("PRS_type", "Grade", "Age", "Radio_status", "Chemo_status",
                  "IDH_mutation_status", "MGMTp_methylation_status")
  to_impute <- df[, covariates]
  to_impute$Codel <- df[["1p19q_codeletion_status"]]
  to_impute$Censor <- df$Censor
  km <- survival::survfit(survival::Surv(OS, Censor) ~ 1, data = df)
  to_impute$cumhaz <- km$cumhaz[match(df$OS, km$time)]

  imputed <- mice::mice(to_impute, m = m, maxit = 5, seed = seed, printFlag = FALSE)

  lapply(seq_len(m), function(i) {
    out <- mice::complete(imputed, i)
    out$OS <- df$OS
    out[["1p19q_codeletion_status"]] <- out$Codel
    out$Codel <- NULL
    out$cumhaz <- NULL
    out$Glioma_type <- classify_glioma(out$IDH_mutation_status, out[["1p19q_codeletion_status"]])
    out$Patient_ID <- df$CGGA_ID
    out$Gender <- df$Gender
    rownames(out) <- df$CGGA_ID
    out
  })
}

#' @title One Completed Dataset
#' @description Returns the first imputed dataset. This is convenient for plots
#'   and for learning a method, but one completed dataset understates
#'   uncertainty. For reported estimates use `impute_clinical_list()` together
#'   with `pool_cox()` (see Lesson 6). For train/test work use complete cases
#'   (see Lesson 18), so that no information crosses the split.
impute_clinical_data <- function(df, seed = 123) {
  impute_clinical_list(df, m = 5, seed = seed)[[1]]
}

#' @title Cox Model Pooled Across Imputed Datasets
#' @description Fits the model in every imputed dataset and combines the results
#'   with Rubin's rules.
#' @param formula A Cox model formula.
#' @param data_list The list returned by `impute_clinical_list`.
#' @return A data frame of pooled hazard ratios with 95% confidence intervals.
pool_cox <- function(formula, data_list) {
  fits <- lapply(data_list, function(d) survival::coxph(formula, data = d))
  pooled <- summary(mice::pool(mice::as.mira(fits)))
  crit <- stats::qt(0.975, pooled$df)
  data.frame(
    Term = as.character(pooled$term),
    HR = exp(pooled$estimate),
    Lower = exp(pooled$estimate - crit * pooled$std.error),
    Upper = exp(pooled$estimate + crit * pooled$std.error),
    p = pooled$p.value
  )
}

#' @title Hazard Ratio Table from a Cox Model
cox_table <- function(fit) {
  s <- summary(fit)
  data.frame(Term = rownames(s$conf.int), HR = s$conf.int[, 1], Lower = s$conf.int[, 3],
             Upper = s$conf.int[, 4], p = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
}

#' @title Forest Plot of Hazard Ratios
#' @description Use instead of `survminer::ggforest()`, which matches level
#'   names by pattern. With grades "WHO II" and "WHO III" it draws the grade III
#'   estimate for grade II, the reference group.
#' @param hr A data frame from `cox_table()` or `pool_cox()`.
plot_cox_forest <- function(hr, title) {
  hr$Term <- factor(hr$Term, levels = rev(hr$Term))
  hr$label <- sprintf("%.2f (%.2f to %.2f)", hr$HR, hr$Lower, hr$Upper)
  ggplot2::ggplot(hr, ggplot2::aes(x = HR, y = Term)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = Lower, xmax = Upper)) +
    ggplot2::geom_point(size = 2.5, color = "steelblue") +
    ggplot2::geom_text(ggplot2::aes(label = label), vjust = -0.9, size = 3) +
    ggplot2::scale_x_log10() +
    ggplot2::labs(title = title, x = "Hazard ratio (log scale), 95% CI", y = NULL) +
    clinical_theme()
}

#' @title C-index for a Risk Score
#' @description Concordance where a HIGHER score means HIGHER risk. Without
#'   `reverse = TRUE`, `concordance()` assumes higher scores mean longer survival
#'   and returns 1 - C, so a good model appears to score below 0.5.
c_index <- function(time, event, risk) {
  survival::concordance(survival::Surv(time, event) ~ risk, reverse = TRUE)$concordance
}

#' @title Path to a Validation Cohort File
#' @description Stops with download instructions if the file is missing.
validation_file <- function(name) {
  path <- file.path("Data", "Validation_Cohort", name)
  if (!file.exists(path)) {
    stop("File not found: ", path, "\nDownload the mRNAseq_693 dataset from ",
         "http://www.cgga.org.cn/download.jsp and unzip it into Data/Validation_Cohort/.")
  }
  path
}

#' @title Filter to Complete Cases for Specified Columns
#' @description Returns rows with no missing values in the specified columns.
#' @param df A data frame.
#' @param cols A character vector of column names to check for completeness.
#' @return A data frame with only complete cases for the specified columns.
filter_complete_cases <- function(df, cols) {
  cols_present <- intersect(cols, names(df))
  if (length(cols_present) == 0) {
    warning("None of the specified columns found in data frame.")
    return(df)
  }
  complete_rows <- complete.cases(df[, cols_present, drop = FALSE])
  df[complete_rows, ]
}

#' @title A Consistent ggplot2 Theme for Clinical Plots
#' @description Creates a clean, minimal theme to be applied to all plots
#'   for a consistent and professional look.
clinical_theme <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      legend.position = "right",
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' @title Print Session Information for Reproducibility
#' @description Prints the R version and loaded package versions, which is
#'   crucial for documenting the environment in which an analysis was run.
print_session_info <- function() {
  cat("\n--- Session Info ---\n")
  print(utils::sessionInfo())
}

# --- Transcriptomic Helper Functions ---

#' Load RNA-seq Data
load_rnaseq_data <- function(file_path) {
  df <- read.delim(file_path, row.names = 1, check.names = FALSE)
  rownames(df) <- sub("_.*", "", rownames(df))
  return(df)
}

#' Integrate Clinical and RNA-seq Data
#'
#' @description
#' Aligns patients across both tables and returns log2(x + 1) expression.
#'
#' The CGGA mRNAseq_325 file holds normalized, non-integer expression values,
#' NOT read counts. Count models such as DESeq2, and its `vst()`, must not be
#' used on it, and rounding does not turn it into counts. Use limma on the log
#' values instead. Lesson 20 shows DESeq2 on a real count matrix.
#'
#' @param min_expr,min_prop Keep genes above `min_expr` in at least this
#'   proportion of patients.
#' @return A list with `clinical`, `expr` (normalized) and `log_expr`.
integrate_data <- function(clinical_df, rnaseq_df, min_expr = 1, min_prop = 0.1) {
  common <- sort(intersect(clinical_df$Patient_ID, colnames(rnaseq_df)))
  clinical_df <- clinical_df[match(common, clinical_df$Patient_ID), ]
  rownames(clinical_df) <- common

  expr <- as.matrix(rnaseq_df[, common])
  expr <- expr[rowMeans(expr > min_expr) >= min_prop, ]

  list(clinical = clinical_df, expr = expr, log_expr = log2(expr + 1))
}

#' @title Does a Matrix Look Like Read Counts?
#' @description Read counts are non-negative whole numbers. Check before using
#'   DESeq2 or edgeR.
is_count_matrix <- function(x) {
  x <- as.matrix(x)
  all(x >= 0) && all(x == round(x))
}

#' @title Differential Expression: IDH-wildtype vs IDH-mutant (limma-trend)
#' @return A limma results table; positive logFC = higher in IDH-wildtype.
de_idh_limma <- function(log_expr, clinical_df) {
  idh <- stats::relevel(factor(clinical_df$IDH_mutation_status), ref = "Mutant")
  fit <- limma::lmFit(log_expr, stats::model.matrix(~ idh))
  fit <- limma::eBayes(fit, trend = TRUE)
  limma::topTable(fit, coef = 2, number = Inf, sort.by = "P")
}

#' @title PCA Plot of Expression Data
#' @param log_expr Log-scale expression matrix (genes x patients).
#' @param color_by Name of the clinical variable used for colour.
#' @param n_top Number of most variable genes to use.
plot_expression_pca <- function(log_expr, clinical_df, color_by, pcs = c(1, 2), n_top = 500) {
  top <- order(apply(log_expr, 1, stats::var), decreasing = TRUE)[seq_len(min(n_top, nrow(log_expr)))]
  pca <- stats::prcomp(t(log_expr[top, ]))
  pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  df <- data.frame(x = pca$x[, pcs[1]], y = pca$x[, pcs[2]], group = clinical_df[[color_by]])
  ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = group)) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::labs(x = paste0("PC", pcs[1], " (", pct[pcs[1]], "%)"),
                  y = paste0("PC", pcs[2], " (", pct[pcs[2]], "%)"), color = color_by)
}

# --- Two-Cohort and Prediction Helpers (Lessons 38 to 40) ---

#' @title Development and External Cohort with the Same Coding
#' @description CGGA 325 for development, CGGA 693 as external cohort. Complete
#'   cases for age, grade, IDH, 1p/19q and MGMT, with survival above zero.
#' @param expression Also return log2 expression for genes present in both
#'   cohorts, z-scored within each cohort (patients x genes).
#' @return A list with `dev` and `ext`; each holds `y` (time, event), `x`
#'   (numeric clinical predictors), `type` and `z` (expression).
load_cohort_pair <- function(expression = TRUE) {
  ext_raw <- read.delim(validation_file("CGGA.mRNAseq_693_clinical.20200506.txt"),
                        check.names = FALSE, na.strings = c("NA", ""))
  names(ext_raw)[grepl("^Censor", names(ext_raw))] <- "Censor"
  dev_raw <- as.data.frame(suppressWarnings(load_clinical_data()))
  prepare <- function(d) {
    vars <- c("OS", "Censor", "Age", "Grade", "IDH_mutation_status",
              "1p19q_codeletion_status", "MGMTp_methylation_status")
    d <- d[stats::complete.cases(d[, vars]) & d$OS > 0, ]
    list(id = d$CGGA_ID,
         y = data.frame(time = as.numeric(d$OS), event = as.numeric(d$Censor)),
         x = data.frame(age = as.numeric(d$Age),
                        grade3 = as.numeric(d$Grade == "WHO III"),
                        grade4 = as.numeric(d$Grade == "WHO IV"),
                        idh_wt = as.numeric(d$IDH_mutation_status == "Wildtype"),
                        codel = as.numeric(d$`1p19q_codeletion_status` == "Codel"),
                        mgmt_unmeth = as.numeric(d$MGMTp_methylation_status == "un-methylated")),
         type = classify_glioma(d$IDH_mutation_status, d$`1p19q_codeletion_status`),
         grade = as.character(d$Grade))
  }
  pair <- list(dev = prepare(dev_raw), ext = prepare(ext_raw))
  stopifnot(length(intersect(pair$dev$id, pair$ext$id)) == 0)
  if (expression) {
    read <- function(path, ids) log2(as.matrix(load_rnaseq_data(path)[, ids]) + 1)
    e1 <- read("Data/CGGA.mRNAseq_325.RSEM.20200506.txt", pair$dev$id)
    e2 <- read(validation_file("CGGA.mRNAseq_693.RSEM-genes.20200506.txt"), pair$ext$id)
    genes <- intersect(rownames(e1), rownames(e2))
    genes <- genes[rowMeans(e1[genes, ] > 1) >= 0.1 & apply(e2[genes, ], 1, stats::sd) > 0]
    pair$dev$z <- scale(t(e1[genes, ]))
    pair$ext$z <- scale(t(e2[genes, ]))
  }
  pair
}

#' @title Univariable Cox Score Test for Every Gene
#' @description The score test needs no model fitting, so 20,000 genes take
#'   about a second. Breslow handling of ties.
#' @param z Expression matrix, patients x genes.
#' @return A z-statistic per gene; positive means higher expression, higher risk.
cox_score_test <- function(z, time, event) {
  o <- order(-time)
  z <- z[o, , drop = FALSE]; time <- time[o]; event <- event[o] == 1
  last <- findInterval(-time, -time)          # last patient still at risk, ties included
  s1 <- apply(z, 2, cumsum)[last[event], , drop = FALSE] / last[event]
  s2 <- apply(z^2, 2, cumsum)[last[event], , drop = FALSE] / last[event]
  colSums(z[event, , drop = FALSE] - s1) / sqrt(colSums(s2 - s1^2))
}

#' @title Ridge Cox Model with a Fixed Penalty
#' @description Equals a normal prior with standard deviation `prior_sd` on each
#'   log hazard ratio. A fixed penalty treats every gene set the same way.
#'   Newton's method with step halving. Stops with an error if it does not
#'   converge: `glmnet` with a single penalty can return zeros without one.
#' @return Coefficients for the columns of `z`.
ridge_cox <- function(z, time, event, prior_sd = 0.25) {
  o <- order(-time); z <- as.matrix(z)[o, , drop = FALSE]; time <- time[o]; event <- event[o] == 1
  last <- findInterval(-time, -time)[event]   # end of each death's risk set
  pen <- 1 / prior_sd^2; b <- numeric(ncol(z)); observed <- colSums(z[event, , drop = FALSE])
  objective <- function(b) {
    eta <- drop(z %*% b)
    sum(eta[event]) - sum(log(cumsum(exp(eta))[last])) - pen * sum(b^2) / 2
  }
  value <- objective(b)
  for (iteration in 1:50) {
    w <- exp(drop(z %*% b)); s0 <- cumsum(w)[last]
    m <- apply(z * w, 2, cumsum)[last, , drop = FALSE] / s0
    at <- rev(cumsum(rev(tabulate(last, length(w)) * replace(numeric(length(w)), last, 1 / s0))))
    gradient <- observed - colSums(m) - pen * b
    hessian <- crossprod(z * sqrt(w * at)) - crossprod(m) + diag(pen, ncol(z))
    step <- solve(hessian, gradient)
    if (sum(step * gradient) < 1e-10) return(unname(b))
    k <- 1
    while (!isTRUE(objective(b + k * step) >= value) && k > 1e-6) k <- k / 2
    b <- b + k * step; value <- objective(b)
  }
  stop("ridge_cox did not converge.")
}
