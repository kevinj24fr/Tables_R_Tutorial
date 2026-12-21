#' ---
#' title: "Lesson 37: Do Pretrained AI Models Beat Cox Regression?"
#' ---
#'
#' Two pretrained survival models (SurvivalPFN, SurvPFN) are compared with Cox
#' regression and standard machine learning, on patients from another cohort.
#'
#' Plan, fixed before the results were seen:
#' - Develop in CGGA 325, test in CGGA 693. No model sees test outcomes.
#' - Primary endpoint: difference in external C-index from Cox regression,
#'   with a paired bootstrap over patients.
#' - Secondary: AUC, Brier score and calibration at two years; smaller
#'   training sets; hallmark expression scores as extra predictors.
#'
#' Added after the first run, to test the comparison itself:
#' - Ridge Cox with clinical predictors. Unpenalized Cox is a weak baseline in
#'   small samples.
#' - Negative control with shuffled outcomes, and reversed predictor coding.
#'
#' Needs the CGGA 693 clinical and RSEM files (Data/README.md). The pretrained
#' models also need Python 3.12:
#'   uv venv --python 3.12 .venv-lesson37
#'   uv pip install --python .venv-lesson37/bin/python -r python/requirements.txt \
#'     --override python/overrides.txt
#' Without it the lesson runs the other models only.

source("R/utils.R")
load_required_packages(c("readxl", "dplyr", "ggplot2", "survival", "glmnet",
                         "randomForestSRC", "xgboost", "riskRegression", "GSVA", "msigdbr"))
set.seed(42)
if (!dir.exists("plots")) dir.create("plots")

HORIZON <- 730                      # two years, in days
N_BOOT <- 1000
CLINICAL <- c("Age", "Grade", "IDH_mutation_status", "1p19q_codeletion_status",
              "MGMTp_methylation_status")

# --- 1. Data ----
read_validation_clinical <- function() {
  path <- validation_file("CGGA.mRNAseq_693_clinical.20200506.txt")
  v <- read.delim(path, check.names = FALSE, na.strings = c("NA", ""))
  names(v)[grepl("^Censor", names(v))] <- "Censor"
  v
}

#' Numeric predictor matrix with the same coding for every model
make_predictors <- function(d) {
  data.frame(age = as.numeric(d$Age),
             grade3 = as.numeric(d$Grade == "WHO III"),
             grade4 = as.numeric(d$Grade == "WHO IV"),
             idh_wt = as.numeric(d$IDH_mutation_status == "Wildtype"),
             codel = as.numeric(d$`1p19q_codeletion_status` == "Codel"),
             mgmt_unmeth = as.numeric(d$MGMTp_methylation_status == "un-methylated"))
}

prepare <- function(d) {
  d <- d[complete.cases(d[, c("OS", "Censor", CLINICAL)]) & d$OS > 0, ]
  list(id = d$CGGA_ID, y = data.frame(time = as.numeric(d$OS), event = as.numeric(d$Censor)),
       x = make_predictors(d), prs = as.character(d$PRS_type))
}

dev <- prepare(as.data.frame(suppressWarnings(load_clinical_data())))
ext <- prepare(read_validation_clinical())
stopifnot(length(intersect(dev$id, ext$id)) == 0, all(dev$y$event %in% 0:1), all(ext$y$event %in% 0:1))
cat(sprintf("Development: %d patients, %d deaths. External: %d patients, %d deaths.\n",
            nrow(dev$x), sum(dev$y$event), nrow(ext$x), sum(ext$y$event)))

# Hallmark scores: ssGSEA on genes present in both cohorts. Scores are scaled
# within each cohort, which uses the external expression data but no outcomes.
read_log_expression <- function(path, ids) {
  m <- load_rnaseq_data(path)
  log2(as.matrix(m[, ids]) + 1)
}
expr_dev <- read_log_expression("Data/CGGA.mRNAseq_325.RSEM.20200506.txt", dev$id)
expr_ext <- read_log_expression(validation_file("CGGA.mRNAseq_693.RSEM-genes.20200506.txt"), ext$id)
genes <- intersect(rownames(expr_dev), rownames(expr_ext))
genes <- genes[rowMeans(expr_dev[genes, ] > 1) >= 0.1]
hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
sets <- split(hallmark$gene_symbol, hallmark$gs_name)
score <- function(e) scale(t(GSVA::gsva(GSVA::ssgseaParam(e[genes, ], sets), verbose = FALSE)))
hall_dev <- score(expr_dev); hall_ext <- score(expr_ext)
colnames(hall_dev) <- colnames(hall_ext) <- sub("HALLMARK_", "", colnames(hall_dev))
cat(length(genes), "shared genes,", ncol(hall_dev), "hallmark scores\n")

sets_x <- list(clinical = list(dev = dev$x, ext = ext$x),
               expression = list(dev = cbind(dev$x, hall_dev), ext = cbind(ext$x, hall_ext)))

# --- 2. Models ----
# Each function returns predicted survival at `times` (rows = test patients).
times <- c(365, HORIZON, 1095, 1825)

surv_from_lp <- function(lp_train, y, lp_test) {
  fit <- coxph(Surv(time, event) ~ lp, data = cbind(y, lp = lp_train))
  t(summary(survfit(fit, newdata = data.frame(lp = lp_test)), times = times, extend = TRUE)$surv)
}

fit_cox <- function(x, y, z) {
  fit <- coxph(Surv(time, event) ~ ., data = cbind(y, x))
  t(summary(survfit(fit, newdata = z), times = times, extend = TRUE)$surv)
}
fit_grade <- function(x, y, z) fit_cox(x[c("grade3", "grade4")], y, z)

folds_for <- function(y, k = 10) {
  f <- integer(nrow(y))
  for (e in 0:1) f[y$event == e] <- sample(rep_len(1:k, sum(y$event == e)))
  f
}

# Ridge penalty on expression scores; clinical variables are not penalized.
# Baseline hazard and slope come from cross-validated predictions.
fit_ridge <- function(x, y, z, pen = as.numeric(!names(x) %in% names(dev$x)), k = 10) {
  cv <- glmnet::cv.glmnet(as.matrix(x), Surv(y$time, y$event), family = "cox", alpha = 0,
                          penalty.factor = pen, foldid = folds_for(y, k), keep = TRUE)
  oof <- cv$fit.preval[, which(cv$lambda == cv$lambda.min)]
  surv_from_lp(oof, y, as.numeric(predict(cv, as.matrix(z), s = "lambda.min")))
}

fit_rsf <- function(x, y, z) {
  names(x) <- names(z) <- make.names(names(x))
  fit <- randomForestSRC::rfsrc(Surv(time, event) ~ ., data = cbind(y, x), ntree = 1000, seed = -42)
  p <- predict(fit, newdata = z)
  sapply(times, function(t) { i <- findInterval(t, p$time.interest); if (i == 0) rep(1, nrow(z)) else p$survival[, i] })
}

fit_xgb <- function(x, y, z) {
  lab <- ifelse(y$event == 1, y$time, -y$time)
  par <- list(objective = "survival:cox", eta = 0.03, max_depth = 2, subsample = 0.8,
              colsample_bytree = 0.8, min_child_weight = 5, nthread = 4)
  f <- folds_for(y); d <- function(i) xgboost::xgb.DMatrix(as.matrix(x[i, , drop = FALSE]), label = lab[i])
  cv <- xgboost::xgb.cv(params = par, data = d(seq_len(nrow(x))), nrounds = 500,
                        folds = split(seq_along(f), f), early_stopping_rounds = 30, verbose = FALSE)
  n <- which.min(cv$evaluation_log$test_cox_nloglik_mean)
  margin <- function(tr, new) predict(xgboost::xgb.train(par, d(tr), nrounds = n),
                                      xgboost::xgb.DMatrix(as.matrix(new)), outputmargin = TRUE)
  oof <- numeric(nrow(x)); for (k in unique(f)) oof[f == k] <- margin(which(f != k), x[f == k, , drop = FALSE])
  surv_from_lp(oof, y, margin(seq_len(nrow(x)), z))
}

# Ranking uses predicted risk of death within two years, for every model.
risk <- function(p) 1 - p[, match(HORIZON, times)]
cidx <- function(r, i = seq_along(r)) c_index(ext$y$time[i], ext$y$event[i], r[i])

# --- 3. Fit and predict ----
pred <- list(clinical = list(), expression = list())
cl <- sets_x$clinical; ex <- sets_x$expression
pred$clinical$`Grade only` <- fit_grade(cl$dev, dev$y, cl$ext)
pred$clinical$Cox <- fit_cox(cl$dev, dev$y, cl$ext)
pred$clinical$`Ridge Cox` <- fit_ridge(cl$dev, dev$y, cl$ext, pen = rep(1, ncol(cl$dev)))
pred$clinical$`Random survival forest` <- fit_rsf(cl$dev, dev$y, cl$ext)
pred$clinical$XGBoost <- fit_xgb(cl$dev, dev$y, cl$ext)
pred$expression$`Ridge Cox` <- fit_ridge(ex$dev, dev$y, ex$ext)
pred$expression$`Random survival forest` <- fit_rsf(ex$dev, dev$y, ex$ext)
pred$expression$XGBoost <- fit_xgb(ex$dev, dev$y, ex$ext)

# Smaller training sets, clinical predictors only
SIZES <- c(50, 100, 200); REPS <- 20
subsets <- list()
for (n in SIZES) for (r in seq_len(REPS)) subsets[[sprintf("n%d_r%02d", n, r)]] <- sample(nrow(dev$x), n)
curve <- list(); ncl <- ncol(cl$dev)
for (s in names(subsets)) {
  i <- subsets[[s]]
  curve[[s]] <- list(Cox = suppressWarnings(fit_cox(cl$dev[i, ], dev$y[i, ], cl$ext)),
                     `Ridge Cox` = suppressWarnings(fit_ridge(cl$dev[i, ], dev$y[i, ], cl$ext, pen = rep(1, ncl), k = 5)),
                     `Random survival forest` = fit_rsf(cl$dev[i, ], dev$y[i, ], cl$ext))
}

# Negative control: shuffle the training outcomes, so there is nothing to learn.
# The C-index should average 0.5. Each shuffle is run twice, the second time with
# the sign of every predictor reversed. The coding of a predictor carries no
# information, so a reliable model gives the same answer both times.
N_NULL <- 40
null_y <- lapply(seq_len(N_NULL), function(k) dev$y[sample(nrow(dev$y)), ])
null_cox <- lapply(null_y, function(y) fit_cox(cl$dev, y, cl$ext))
# Real outcomes under all 64 combinations of predictor signs
signs <- as.matrix(expand.grid(rep(list(c(1, -1)), ncol(cl$dev))))
recode <- function(x, sign) as.data.frame(sweep(as.matrix(x), 2, sign, "*"))
null_c <- list(); sign_c <- list()

# Pretrained models, run by Python on this computer
python <- Sys.getenv("LESSON37_PYTHON", ".venv-lesson37/bin/python")
if (file.exists(python)) {
  work <- tempfile("lesson37_"); dir.create(work)
  write.csv(data.frame(time = times), file.path(work, "times.csv"), row.names = FALSE)
  put <- function(job, x, y, z) {
    write.csv(cbind(y, x), file.path(work, paste0(job, "_train.csv")), row.names = FALSE)
    write.csv(z, file.path(work, paste0(job, "_test.csv")), row.names = FALSE)
  }
  put("clinical", cl$dev, dev$y, cl$ext); put("expression", ex$dev, dev$y, ex$ext)
  for (s in names(subsets)) put(s, cl$dev[subsets[[s]], ], dev$y[subsets[[s]], ], cl$ext)
  for (k in seq_len(N_NULL)) {
    put(sprintf("null%02d", k), cl$dev, null_y[[k]], cl$ext)
    put(sprintf("nullrev%02d", k), -cl$dev, null_y[[k]], -cl$ext)
  }
  for (k in seq_len(nrow(signs))) put(sprintf("sign%02d", k), recode(cl$dev, signs[k, ]), dev$y, recode(cl$ext, signs[k, ]))
  status <- system2(python, c("python/survival_foundation_models.py", shQuote(work)), stdout = FALSE)
  if (status != 0) stop("The Python step failed. Check the environment in python/requirements.txt.")
  get <- function(job, m) {
    f <- file.path(work, sprintf("%s_%s.csv", job, m))
    if (file.exists(f)) unname(as.matrix(read.csv(f)))
  }
  for (m in c("SurvivalPFN", "SurvPFN")) {
    pred$clinical[[m]] <- get("clinical", m)
    pred$expression[[m]] <- get("expression", m)   # NULL for SurvPFN: more than 10 predictors
    for (s in names(subsets)) curve[[s]][[m]] <- get(s, m)
    from <- function(job, n) sapply(seq_len(n), function(k) cidx(risk(get(sprintf("%s%02d", job, k), m))))
    null_c[[m]] <- from("null", N_NULL); null_c[[paste(m, "(reversed coding)")]] <- from("nullrev", N_NULL)
    sign_c[[m]] <- from("sign", nrow(signs))
  }
  unlink(work, recursive = TRUE)                   # patient-level files
} else {
  message("Python environment not found: pretrained models skipped. See the header of this script.")
}

# --- 4. External performance ----

evaluate <- function(p) {
  r <- lapply(p, risk)
  s <- riskRegression::Score(r, formula = Surv(time, event) ~ 1, data = ext$y, times = HORIZON,
                             metrics = c("auc", "brier"), conf.int = FALSE)
  auc <- as.data.frame(s$AUC$score); br <- as.data.frame(s$Brier$score)
  km <- summary(survfit(Surv(time, event) ~ 1, data = ext$y), times = HORIZON)$surv
  data.frame(Model = names(r), C = sapply(r, cidx),
             AUC = auc$AUC[match(names(r), auc$model)],
             Brier = br$Brier[match(names(r), br$model)],
             IPA = 1 - br$Brier[match(names(r), br$model)] / br$Brier[br$model == "Null model"],
             Predicted_2y = sapply(r, function(v) 1 - mean(v)), Observed_2y = km, row.names = NULL)
}
results <- lapply(pred, evaluate)

# Paired bootstrap: the same patients are drawn for every model
reference <- risk(pred$clinical$Cox)
all_risk <- c(lapply(pred$clinical, risk), setNames(lapply(pred$expression, risk), paste(names(pred$expression), "+ expression")))
draws <- replicate(N_BOOT, sample(nrow(ext$x), replace = TRUE))
boot <- parallel::mclapply(seq_len(N_BOOT), function(b) {
  i <- draws[, b]; sapply(all_risk, cidx, i = i) - cidx(reference, i)
}, mc.cores = 4)
boot <- do.call(rbind, boot)
comparison <- data.frame(Model = names(all_risk), C = sapply(all_risk, cidx),
                         Difference = sapply(all_risk, cidx) - cidx(reference),
                         Lower = apply(boot, 2, quantile, 0.025), Upper = apply(boot, 2, quantile, 0.975), row.names = NULL)

cat("\n--- External performance, clinical predictors ---\n"); print(results$clinical, digits = 3)
cat("\n--- External performance, clinical predictors and hallmark scores ---\n"); print(results$expression, digits = 3)
cat("\n--- C-index difference from Cox with clinical predictors (95% bootstrap interval) ---\n"); print(comparison, digits = 3)

primary <- ext$prs == "Primary"
cat("\n--- C-index in primary tumors only, n =", sum(primary), "---\n")
print(round(sapply(all_risk, cidx, i = which(primary)), 3))

curve_c <- do.call(rbind, lapply(names(curve), function(s) data.frame(
  n = as.integer(sub("n(\\d+)_.*", "\\1", s)), Model = names(curve[[s]]), C = sapply(curve[[s]], function(p) cidx(risk(p))))))
cat("\n--- External C-index by training size: mean and SD over", REPS, "samples ---\n")
print(as.data.frame(curve_c %>% group_by(n, Model) %>% summarise(Mean = mean(C), SD = sd(C), .groups = "drop")), digits = 3)

# Same training sample, model against ridge Cox. Samples overlap and share one
# test set, so this is descriptive: no p-value.
wide <- reshape(transform(curve_c, s = rep(names(curve), lengths(curve))), idvar = c("s", "n"), timevar = "Model", direction = "wide")
for (m in setdiff(unique(curve_c$Model), "Ridge Cox")) {
  d <- wide[[paste0("C.", m)]] - wide$`C.Ridge Cox`
  cat(sprintf("%-24s minus ridge Cox: %s\n", m, paste(sprintf("n=%d %+.3f (higher in %d/%d)", SIZES,
      tapply(d, wide$n, mean), tapply(d > 0, wide$n, sum), REPS), collapse = "; ")))
}

null_c <- c(list(Cox = sapply(null_cox, function(p) cidx(risk(p)))), null_c)
cat("\n--- Negative control: shuffled outcomes, expected C-index 0.5 ---\n")
print(data.frame(Mean = sapply(null_c, mean), SE = sapply(null_c, function(v) sd(v) / sqrt(length(v)))), digits = 3)
if (length(sign_c)) {
  cat("\n--- Real outcomes, C-index across all", nrow(signs), "sign codings ---\n")
  print(data.frame(As_coded = sapply(sign_c, `[`, 1), Mean = sapply(sign_c, mean),
                   Min = sapply(sign_c, min), Max = sapply(sign_c, max)), digits = 3)
}

# --- 5. Figures ----
mean_cl_normal_manual <- function(v) data.frame(y = mean(v), ymin = mean(v) - 1.96 * sd(v) / sqrt(length(v)), ymax = mean(v) + 1.96 * sd(v) / sqrt(length(v)))
comparison$Model <- factor(comparison$Model, levels = comparison$Model[order(comparison$Difference)])
p1 <- ggplot(subset(comparison, Model != "Cox"), aes(Difference, Model)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_linerange(aes(xmin = Lower, xmax = Upper)) +
  geom_point(size = 2.8, color = "steelblue") +
  labs(title = "External C-Index Compared with Cox Regression",
       subtitle = sprintf("%d patients, CGGA 693. Right of the line: better than Cox", nrow(ext$x)),
       x = "Difference in C-index, 95% interval", y = NULL) + clinical_theme()
save_plot_both(p1, "Lesson37_C_Index_Difference", width = 8, height = 5)

decile <- do.call(rbind, lapply(names(pred$clinical), function(m) {
  s <- pred$clinical[[m]][, match(HORIZON, times)]
  g <- cut(rank(s, ties.method = "average"), 5, labels = FALSE)
  do.call(rbind, lapply(unique(g), function(k) {
    f <- summary(survfit(Surv(time, event) ~ 1, data = ext$y[g == k, ]), times = HORIZON, extend = TRUE)
    data.frame(Model = m, Predicted = mean(s[g == k]), Observed = f$surv, Lower = f$lower, Upper = f$upper)
  }))
}))
p2 <- ggplot(decile, aes(Predicted, Observed)) + geom_abline(linetype = "dashed") +
  geom_linerange(aes(ymin = Lower, ymax = Upper)) + geom_point(color = "steelblue", size = 2.2) +
  facet_wrap(~ factor(Model, levels = names(pred$clinical))) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Calibration of Two-Year Survival in External Patients", x = "Predicted survival", y = "Observed survival (Kaplan-Meier)") +
  clinical_theme()
save_plot_both(p2, "Lesson37_Calibration", width = 9, height = 6.5)

p3 <- ggplot(curve_c, aes(factor(n), C, fill = Model)) + geom_boxplot(outlier.size = 0.8) +
  labs(title = "External C-Index by Training Set Size", x = "Training patients", y = "External C-index") +
  scale_fill_brewer(palette = "Set2") + clinical_theme()
save_plot_both(p3, "Lesson37_Training_Size", width = 8, height = 5)

null_df <- do.call(rbind, lapply(names(null_c), function(m) data.frame(Model = m, C = null_c[[m]])))
null_df$Model <- factor(null_df$Model, levels = rev(names(null_c)))
p4 <- ggplot(null_df, aes(C, Model)) + geom_vline(xintercept = 0.5, linetype = "dashed") +
  geom_point(alpha = 0.35, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  stat_summary(fun.data = mean_cl_normal_manual, geom = "pointrange", color = "firebrick") +
  labs(title = "Negative Control: Shuffled Training Outcomes",
       subtitle = "Red: mean and 95% interval. A model without bias centers on 0.5",
       x = "External C-index", y = NULL) + clinical_theme()
save_plot_both(p4, "Lesson37_Negative_Control", width = 8, height = 4.5)

# --- Exercises ----
# 1. Add presentation type as a predictor. The 693 cohort has no secondary tumors: what should you do with them?
# 2. Repeat the comparison at one and three years.
# 3. Replace the hallmark scores with 50 random gene sets of the same size. How much of the gain remains?
