#' ---
#' title: "Lesson 38: Is a Gene Signature Better Than Random Genes?"
#' ---
#'
#' In glioma, thousands of genes follow grade and IDH status, so almost any set
#' of genes predicts survival. A signature has to beat random sets of the same
#' size, and it has to add something to the clinical model.
#'
#' Develop in CGGA 325, test in CGGA 693. All sets are fitted the same way
#' (ridge Cox with a fixed penalty). Needs the CGGA 693 clinical and RSEM files.

source("R/utils.R")
load_required_packages(c("readxl", "dplyr", "ggplot2", "survival", "glmnet", "msigdbr"))
set.seed(38)
ensure_plots_dir()
N_RANDOM <- 500
N_BOOT <- 1000
CORES <- if (.Platform$OS.type == "windows") 1 else 4

# --- 1. Data ----
pair <- load_cohort_pair()
dev <- pair$dev; ext <- pair$ext
genes <- colnames(dev$z)
cat(sprintf("Development: %d patients, %d deaths. External: %d patients, %d deaths. %d shared genes.\n",
            nrow(dev$y), sum(dev$y$event), nrow(ext$y), sum(ext$y$event), length(genes)))

# --- 2. How many single genes are prognostic? ----
z_dev <- cox_score_test(dev$z, dev$y$time, dev$y$event)
z_ext <- cox_score_test(ext$z, ext$y$time, ext$y$event)
fdr <- p.adjust(2 * pnorm(-abs(z_dev)), "BH")
cat(sprintf("Genes associated with survival at FDR < 0.05 in development: %.0f%%\n", 100 * mean(fdr < 0.05)))

# --- 3. The signatures ----
# a) A LASSO signature built as in Lesson 21, here on the whole development cohort.
top500 <- names(sort(-abs(z_dev)))[1:500]
cv <- cv.glmnet(dev$z[, top500], Surv(dev$y$time, dev$y$event), family = "cox", alpha = 1,
                foldid = sample(rep_len(1:10, nrow(dev$z))),
                nlambda = 50, lambda.min.ratio = 0.05)   # skips the slow, unpenalized end of the path
lasso <- top500[as.numeric(coef(cv, s = "lambda.min")) != 0]
# b) The 50 hallmark gene sets: chosen for biology, not for survival.
h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
hallmark <- lapply(split(h$gene_symbol, sub("HALLMARK_", "", h$gs_name)), function(g) intersect(unique(g), genes))
sets <- c(list(`LASSO signature` = lasso, `Top 20 genes` = top500[1:20]), hallmark)

# --- 4. External C-index of each set, and of random sets of the same size ----
external_score <- function(g) {
  b <- ridge_cox(dev$z[, g, drop = FALSE], dev$y$time, dev$y$event)
  as.numeric(ext$z[, g, drop = FALSE] %*% b)
}
external_c <- function(g) c_index(ext$y$time, ext$y$event, external_score(g))

sizes <- c(5, 10, 20, 50, 100, 200)
draw <- function(n) replicate(N_RANDOM, sample(genes, n), simplify = FALSE)
random_sets <- setNames(lapply(sizes, draw), sizes)
null_c <- lapply(random_sets, function(s) unlist(parallel::mclapply(s, external_c, mc.cores = CORES)))

# Percentile of a set: interpolate the null between the simulated sizes
percentile <- function(c_value, n) {
  below <- sapply(null_c, function(v) mean(v < c_value))
  approx(log(sizes), below, xout = log(n), rule = 2)$y
}
result <- data.frame(Set = names(sets), Genes = lengths(sets), C = sapply(sets, external_c), row.names = NULL)
result$Percentile <- mapply(percentile, result$C, result$Genes)

null_table <- data.frame(Genes = sizes, Median = sapply(null_c, median),
                         P95 = sapply(null_c, quantile, 0.95),
                         Above_0.65 = sapply(null_c, function(v) mean(v > 0.65)), row.names = NULL)
cat("\n--- Random gene sets in external patients ---\n"); print(null_table, digits = 3)
p_random <- unlist(parallel::mclapply(random_sets[["20"]], function(g)
  summary(coxph(Surv(ext$y$time, ext$y$event) ~ external_score(g)))$sctest["pvalue"], mc.cores = CORES))
cat(sprintf("Random 20-gene scores with p < 0.05 in external patients: %.1f%%\n", 100 * mean(p_random < 0.05)))
cat("\n--- Signatures ---\n"); print(result[1:2, ], digits = 3)
hm <- result[-(1:2), ]
cat(sprintf("Hallmark sets above the 95th percentile of random sets: %d of %d\n", sum(hm$Percentile > 0.95), nrow(hm)))
print(head(hm[order(-hm$Percentile), ], 5), digits = 3, row.names = FALSE)

# --- 5. Why do random genes work? ----
# Compare patients only within the same molecular type and grade.
stratum <- interaction(ext$type, ext$grade, drop = TRUE)
within_c <- function(g) concordance(Surv(ext$y$time, ext$y$event) ~ external_score(g) + strata(stratum), reverse = TRUE)$concordance
null_within <- unlist(parallel::mclapply(random_sets[["20"]], within_c, mc.cores = CORES))
within <- data.frame(Set = c("Random 20 genes, median", "Random 20 genes, 95th percentile", "LASSO signature", "Top 20 genes"),
                     Overall = c(median(null_c[["20"]]), quantile(null_c[["20"]], 0.95), result$C[1:2]),
                     Within_type_and_grade = c(median(null_within), quantile(null_within, 0.95), within_c(lasso), within_c(top500[1:20])),
                     row.names = NULL)
cat("\n--- C-index overall and within molecular type and grade ---\n"); print(within, digits = 3)

# --- 6. Added value over clinical variables ----
# The score is a fitted quantity. To avoid counting its training fit as evidence,
# its weight in the combined model comes from cross-validated development scores.
fold <- sample(rep_len(1:10, nrow(dev$z)))
clinical <- coxph(Surv(time, event) ~ ., data = cbind(dev$y, dev$x))
lp_clinical <- predict(clinical, newdata = ext$x)
added <- function(select) {
  oof <- numeric(nrow(dev$z))
  for (k in 1:10) {
    tr <- fold != k; g <- select(tr)
    oof[!tr] <- dev$z[!tr, g, drop = FALSE] %*% ridge_cox(dev$z[tr, g, drop = FALSE], dev$y$time[tr], dev$y$event[tr])
  }
  fit <- coxph(Surv(time, event) ~ ., data = cbind(dev$y, dev$x, score = oof))
  predict(fit, newdata = cbind(ext$x, score = external_score(select(rep(TRUE, nrow(dev$z))))))
}
top20 <- function(tr) names(sort(-abs(cox_score_test(dev$z[tr, ], dev$y$time[tr], dev$y$event[tr]))))[1:20]
lp <- list(`Top 20 genes` = added(top20))
gain <- function(new, i) c_index(ext$y$time[i], ext$y$event[i], new[i]) - c_index(ext$y$time[i], ext$y$event[i], lp_clinical[i])
all_i <- seq_len(nrow(ext$y))
boot <- replicate(N_BOOT, gain(lp[[1]], sample(all_i, replace = TRUE)))
random_gain <- unlist(parallel::mclapply(random_sets[["20"]][1:200], function(g) gain(added(function(tr) g), all_i), mc.cores = CORES))
cat(sprintf("\nClinical model, external C-index: %.3f\n", c_index(ext$y$time, ext$y$event, lp_clinical)))
cat(sprintf("Gain from the top 20 genes: %+.3f (95%% interval %+.3f to %+.3f)\n", gain(lp[[1]], all_i), quantile(boot, 0.025), quantile(boot, 0.975)))
cat(sprintf("Gain from random 20-gene sets: median %+.3f, 95th percentile %+.3f\n", median(random_gain), quantile(random_gain, 0.95)))

# --- 7. Figures ----
null_df <- data.frame(n = factor(rep(sizes, each = N_RANDOM)), C = unlist(null_c))
p1 <- ggplot(null_df, aes(n, C)) + geom_violin(fill = "grey85", color = NA) +
  stat_summary(fun = median, geom = "point", size = 2) +
  stat_summary(fun = function(v) quantile(v, 0.95), geom = "point", shape = 95, size = 9, color = "firebrick") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  labs(title = "Random Genes Predict Survival in Glioma",
       subtitle = sprintf("%d random sets per size, %d external patients. Red: 95th percentile", N_RANDOM, nrow(ext$y)),
       x = "Genes in the set", y = "External C-index") + clinical_theme()
save_plot_both(p1, "Lesson38_Random_Sets", width = 8, height = 5)

band <- data.frame(n = sizes, lo = sapply(null_c, quantile, 0.05), mid = sapply(null_c, median), hi = sapply(null_c, quantile, 0.95))
result$Type <- c("LASSO signature", "Top 20 genes", rep("Hallmark set", length(hallmark)))
p2 <- ggplot(band, aes(n)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") + geom_line(aes(y = mid), color = "grey40") +
  geom_point(data = result, aes(Genes, C, color = Type), size = 2) + scale_x_log10() +
  scale_color_manual(values = c(`Hallmark set` = "steelblue", `LASSO signature` = "firebrick", `Top 20 genes` = "darkorange")) +
  labs(title = "Signatures Against Random Sets of the Same Size", subtitle = "Grey band: 5th to 95th percentile of random sets",
       x = "Genes in the set (log scale)", y = "External C-index", color = NULL) + clinical_theme()
save_plot_both(p2, "Lesson38_Signatures_vs_Random", width = 8, height = 5)

# --- Exercises ----
# 1. Take a published glioma signature and add it to `sets`. Does it exceed the 95th percentile?
# 2. Draw the random genes only from genes with FDR < 0.05. How does the null change, and which question does it now answer?
# 3. Repeat section 4 in IDH-mutant patients only.
