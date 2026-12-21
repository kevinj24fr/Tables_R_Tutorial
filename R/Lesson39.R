#' ---
#' title: "Lesson 39: Would Another Sample Give the Same Model?"
#' ---
#'
#' A model can have a good C-index and still give a patient a different risk if
#' it had been developed in other patients. This lesson checks the sample size,
#' then rebuilds two models in bootstrap samples and looks at how far the
#' prediction for each external patient moves.
#'
#' Needs the CGGA 693 clinical and RSEM files.

source("R/utils.R")
load_required_packages(c("readxl", "dplyr", "ggplot2", "survival", "glmnet"))
set.seed(39)
ensure_plots_dir()
HORIZON <- 730
N_BOOT <- 200
CORES <- if (.Platform$OS.type == "windows") 1 else 4

pair <- load_cohort_pair()
dev <- pair$dev; ext <- pair$ext

# --- 1. Is the development sample large enough? ----
# Riley criteria for time-to-event models: (1) expected shrinkage of at least 0.9,
# (2) optimism in apparent R2 of at most 0.05, (3) overall risk
# at the horizon known to within 0.05 (approximated here as a simple proportion).
max_r2 <- function(events, n) 1 - exp(2 * (events * log(events / n) - events) / n)
riley_n <- function(p, r2, r2_max, shrinkage = 0.9, risk = 0.5) {
  n_for <- function(s) p / ((s - 1) * log(1 - r2 / s))
  s2 <- r2 / (r2 + 0.05 * r2_max)
  c(shrinkage = n_for(shrinkage), optimism = n_for(s2), overall_risk = (1.96 / 0.05)^2 * risk * (1 - risk))
}
fit <- coxph(Surv(time, event) ~ ., data = cbind(dev$y, dev$x))
lr <- 2 * diff(fit$loglik)
r2_app <- 1 - exp(-lr / nrow(dev$y))
r2_adj <- r2_app * (1 - length(coef(fit)) / lr)           # corrected for optimism
r2_max <- max_r2(sum(dev$y$event), nrow(dev$y))
risk_2y <- 1 - summary(survfit(Surv(time, event) ~ 1, data = dev$y), times = HORIZON)$surv
cat(sprintf("Cox-Snell R2: apparent %.3f, adjusted %.3f, maximum %.3f\n", r2_app, r2_adj, r2_max))
need <- sapply(c(`6 clinical` = 6, `6 + 20 genes` = 26, `500 candidate genes` = 500), riley_n, r2 = r2_adj, r2_max = r2_max, risk = risk_2y)
cat("\n--- Patients needed, by number of candidate predictors (available:", nrow(dev$y), ") ---\n"); print(ceiling(need))

# --- 2. Two model-building procedures ----
# The WHOLE procedure is repeated in each bootstrap sample, including gene selection.
surv_at <- function(lp_dev, y, lp_new) {
  base <- coxph(Surv(time, event) ~ lp, data = cbind(y, lp = lp_dev))
  as.numeric(summary(survfit(base, newdata = data.frame(lp = lp_new)), times = HORIZON, extend = TRUE)$surv)
}
build_clinical <- function(i) {
  f <- coxph(Surv(time, event) ~ ., data = cbind(dev$y, dev$x)[i, ])
  list(risk = 1 - surv_at(predict(f), dev$y[i, ], predict(f, newdata = ext$x)), genes = NULL)
}
clin_dev <- as.matrix(dev$x); clin_ext <- as.matrix(ext$x)
build_genes <- function(i) {
  y <- dev$y[i, ]
  z <- cox_score_test(dev$z[i, ], y$time, y$event)
  top <- order(-abs(z))[1:500]
  x <- cbind(clin_dev[i, ], dev$z[i, top]); new <- cbind(clin_ext, ext$z[, top])
  # Copies of one patient stay in one fold; otherwise cross-validation is too optimistic.
  id <- match(i, unique(i)); fold <- sample(rep_len(1:5, max(id)))[id]
  cv <- cv.glmnet(x, Surv(y$time, y$event), family = "cox", alpha = 1, foldid = fold,
                  penalty.factor = rep(0:1, c(ncol(clin_dev), 500)), keep = TRUE,
                  nlambda = 50, lambda.min.ratio = 0.05)   # skips the slow, unpenalized end of the path
  b <- as.numeric(coef(cv, s = "lambda.min"))[-seq_len(ncol(clin_dev))]
  list(risk = 1 - surv_at(cv$fit.preval[, which(cv$lambda == cv$lambda.min)], y,
                          as.numeric(predict(cv, new, s = "lambda.min"))),
       genes = colnames(dev$z)[top][b != 0])
}
builders <- list(`Clinical Cox` = build_clinical, `Clinical + selected genes` = build_genes)
everyone <- seq_len(nrow(dev$y))
original <- lapply(builders, function(f) f(everyone))
RNGkind("L'Ecuyer-CMRG"); set.seed(39)
samples <- replicate(N_BOOT, sample(everyone, replace = TRUE), simplify = FALSE)
boots <- lapply(builders, function(f) parallel::mclapply(samples, f, mc.cores = CORES))
stopifnot(all(sapply(boots, function(b) all(sapply(b, is.list)))))

# --- 3. Instability of individual predictions ----
risk_mat <- lapply(boots, function(b) sapply(b, `[[`, "risk"))     # patients x samples
summarise_model <- function(m) {
  o <- original[[m]]$risk; r <- risk_mat[[m]]
  width <- apply(r, 1, function(v) diff(quantile(v, c(0.025, 0.975))))
  data.frame(Model = m, C_original = c_index(ext$y$time, ext$y$event, o),
             C_bootstrap = mean(apply(r, 2, function(v) c_index(ext$y$time, ext$y$event, v))),
             Mean_abs_change = mean(abs(r - o)), Median_width = median(width), Max_width = max(width),
             Switch_side = mean((r > 0.5) != (o > 0.5)))
}
stability <- do.call(rbind, lapply(names(builders), summarise_model))
cat("\n--- Stability of two-year risk in", nrow(ext$y), "external patients,", N_BOOT, "bootstrap models ---\n")
print(stability, digits = 3, row.names = FALSE)

# --- 4. Instability of the selected genes ----
picked <- lapply(boots[[2]], `[[`, "genes")
freq <- sort(table(unlist(picked)) / N_BOOT, decreasing = TRUE)
own <- original[[2]]$genes
overlap <- function(a, b) length(intersect(a, b)) / max(1, length(union(a, b)))
jac <- combn(seq_len(min(100, N_BOOT)), 2, function(k) overlap(picked[[k[1]]], picked[[k[2]]]))
cat(sprintf("\nGenes selected in the full data: %d. Per bootstrap sample: median %d.\n", length(own), median(lengths(picked))))
cat(sprintf("Different genes selected at least once: %d. Selected in more than half of the samples: %d.\n", length(freq), sum(freq > 0.5)))
cat(sprintf("Mean overlap of two signatures (Jaccard index): %.2f\n", mean(jac)))
own_freq <- setNames(as.numeric(freq[own]), own); own_freq[is.na(own_freq)] <- 0
cat("Selection frequency of the original genes:\n"); print(round(sort(own_freq, decreasing = TRUE), 2))

# --- 5. Figures ----
inst <- do.call(rbind, lapply(names(builders), function(m) data.frame(
  Model = m, Original = rep(original[[m]]$risk, 50), Bootstrap = as.vector(risk_mat[[m]][, 1:50]))))
inst$Model <- factor(inst$Model, names(builders))
p1 <- ggplot(inst, aes(Original, Bootstrap)) + geom_point(alpha = 0.08, size = 0.6) + geom_abline(color = "firebrick") +
  facet_wrap(~ Model) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "The Same Patient Under 50 Resampled Models", subtitle = "Each point: one external patient in one bootstrap model",
       x = "Two-year risk, original model", y = "Two-year risk, bootstrap models") + clinical_theme()
save_plot_both(p1, "Lesson39_Prediction_Instability", width = 9, height = 5)
fr <- head(data.frame(Gene = names(freq), Frequency = as.numeric(freq)), 25)
fr$In <- ifelse(fr$Gene %in% own, "In the original signature", "Not in it")
p2 <- ggplot(fr, aes(Frequency, reorder(Gene, Frequency), fill = In)) + geom_col() +
  geom_vline(xintercept = 0.5, linetype = "dashed") + scale_x_continuous(limits = c(0, 1)) +
  scale_fill_manual(values = c("In the original signature" = "steelblue", "Not in it" = "grey70")) +
  labs(title = "Which Genes Are Selected Again?", x = "Share of bootstrap samples", y = NULL, fill = NULL) + clinical_theme()
save_plot_both(p2, "Lesson39_Gene_Selection", width = 8, height = 6)

# --- Exercises ----
# 1. Use elastic net (alpha = 0.5). Do more genes reappear? Do predictions become more stable?
# 2. Develop in 100 patients. How wide does the interval for a single patient become?
# 3. Reverse the direction: develop in CGGA 693 and test in CGGA 325.
