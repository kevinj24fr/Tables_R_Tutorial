#' ---
#' title: "Lesson 40: How Sure Is the Prediction for One Patient?"
#' ---
#'
#' A C-index describes a group. This lesson gives each patient a lower bound:
#' "with 90% confidence, survival is at least this long". Conformal calibration
#' adjusts the bound with patients the model has not seen, so that the 90% holds
#' on average even if the model is wrong.
#'
#' Censoring is handled with inverse probability weights. The result is
#' approximate: it needs a reasonable censoring model.
#' Part 1 is a simulation with known truth. Part 2 needs the CGGA 693 clinical file.

source("R/utils.R")
load_required_packages(c("readxl", "dplyr", "ggplot2", "survival"))
set.seed(40)
ensure_plots_dir()
ALPHA <- 0.10                                    # 90% lower bound
LEVELS <- seq(0.005, 0.60, by = 0.005)           # candidate quantiles of the model

# --- 1. Method ----
#' Cox model as a function that returns quantiles of survival time
#' (rows = patients, columns = levels). Capped at the last observed death.
fit_quantiles <- function(x, y) {
  f <- coxph(Surv(time, event) ~ ., data = cbind(y, x))
  h <- basehaz(f, centered = TRUE); h <- h[!duplicated(h$hazard), ]
  function(new) {
    risk <- exp(predict(f, newdata = new, type = "lp", reference = "sample"))
    need <- outer(1 / risk, -log(1 - LEVELS))
    i <- findInterval(need, h$hazard, left.open = TRUE) + 1
    matrix(h$time[pmin(i, nrow(h))], nrow(need))
  }
}

#' Weight of each observed death: 1 / probability of not being censored before it
censoring_weights <- function(x, y) {
  f <- coxph(Surv(time, 1 - event) ~ ., data = cbind(y, x))
  h <- basehaz(f, centered = TRUE)
  h0 <- c(0, h$hazard)[findInterval(y$time, h$time, left.open = TRUE) + 1]   # just before death
  ifelse(y$event == 1, exp(h0 * exp(predict(f, type = "lp", reference = "sample"))), 0)
}

#' Share of patients who die before their bound, corrected for censoring
miscoverage <- function(bound, y, w) colMeans(w * (y$time < as.matrix(bound)))

#' Largest model quantile whose estimated miscoverage stays below ALPHA
calibrate <- function(q_cal, y_cal, w_cal) {
  n <- nrow(y_cal)
  ok <- (n * miscoverage(q_cal, y_cal, w_cal) + 1) / (n + 1) <= ALPHA
  k <- if (all(ok)) length(ok) else which(!ok)[1] - 1
  k                                               # 0 = no level is safe, bound is zero
}
bound_at <- function(q, k) if (k == 0) rep(0, nrow(q)) else q[, k]
raw <- which.min(abs(LEVELS - ALPHA))             # uncalibrated: the model's own 10% quantile

# --- 2. Check with known truth ----
# Correct: Cox holds. Wrong shape: the effect of x1 is U-shaped, which Cox misses.
# Overfitted: Cox holds, but 30 predictors without any effect are added.
simulate <- function(n, scenario) {
  x <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  wrong <- scenario == "Wrong shape"
  lp <- if (!wrong) 0.8 * x$x1 + 0.5 * x$x2 else 1.2 * (x$x1^2 - 1) + 0.5 * x$x2
  t <- if (!wrong) (rexp(n) / exp(lp))^(1 / 1.3) else exp(-lp / 1.5 + rnorm(n))
  c <- rexp(n, 0.35 * exp(0.3 * x$x2))
  if (scenario == "Overfitted") x <- cbind(x, noise = matrix(rnorm(30 * n), n))
  list(x = x, y = data.frame(time = pmin(t, c), event = as.numeric(t <= c)), truth = t)
}
one_run <- function(scenario) {
  tr <- simulate(150, scenario); ca <- simulate(150, scenario); te <- simulate(5000, scenario)
  f <- fit_quantiles(tr$x, tr$y)
  k <- calibrate(f(ca$x), ca$y, censoring_weights(ca$x[1:2], ca$y))
  q <- f(te$x)
  # The naive approach treats the censoring time as the survival time
  k_naive <- calibrate(f(ca$x), ca$y, rep(1, nrow(ca$y)))
  est <- 1 - miscoverage(bound_at(q, k), te$y, censoring_weights(te$x[1:2], te$y))
  c(`Model quantile` = mean(te$truth >= bound_at(q, raw)),
    `Conformal, censoring ignored` = mean(te$truth >= bound_at(q, k_naive)),
    `Conformal, weighted` = mean(te$truth >= bound_at(q, k)),
    estimated = est, extreme = mean((te$truth >= bound_at(q, k))[abs(te$x$x1) > 1.5]),
    central = mean((te$truth >= bound_at(q, k))[abs(te$x$x1) < 0.5]))
}
scenarios <- c("Correct", "Wrong shape", "Overfitted")
sim <- lapply(setNames(scenarios, scenarios), function(s) replicate(200, one_run(s)))
sim_table <- do.call(rbind, lapply(scenarios, function(s) data.frame(
  Scenario = s, Method = rownames(sim[[s]])[1:3], Coverage = rowMeans(sim[[s]][1:3, ]),
  P05 = apply(sim[[s]][1:3, ], 1, quantile, 0.05), P95 = apply(sim[[s]][1:3, ], 1, quantile, 0.95), row.names = NULL)))
cat("\n--- Simulation: true coverage of a 90% bound, 200 repeats ---\n"); print(sim_table, digits = 3, row.names = FALSE)
cat("Mean error of the censoring-corrected coverage estimate:",
    paste(sprintf("%s %+.3f", scenarios, sapply(sim, function(m) mean(m["estimated", ] - m["Conformal, weighted", ]))), collapse = "; "), "\n")

cat(sprintf("Wrong shape, weighted conformal bound: coverage %.2f for average x1, %.2f for extreme x1\n",
            mean(sim[["Wrong shape"]]["central", ]), mean(sim[["Wrong shape"]]["extreme", ])))

# --- 3. Glioma: develop in CGGA 325, apply to CGGA 693 ----
pair <- load_cohort_pair(expression = FALSE)
dev <- pair$dev; ext <- pair$ext
N_SPLIT <- 200; N_LOCAL <- 100
w_ext <- censoring_weights(ext$x, ext$y)
groups <- factor(ext$grade)
cover <- function(b, i = seq_along(b)) 1 - miscoverage(b[i], ext$y[i, ], w_ext[i])
runs <- lapply(seq_len(N_SPLIT), function(r) {
  i <- sample(nrow(dev$y), floor(nrow(dev$y) / 2))
  f <- fit_quantiles(dev$x[i, ], dev$y[i, ])
  k_dev <- calibrate(f(dev$x[-i, ]), dev$y[-i, ], censoring_weights(dev$x[-i, ], dev$y[-i, ]))
  q <- f(ext$x)
  loc <- sample(nrow(ext$y), N_LOCAL)             # patients of the new hospital used for calibration
  k_loc <- calibrate(q[loc, ], ext$y[loc, ], censoring_weights(ext$x[loc, ], ext$y[loc, ]))
  test <- setdiff(seq_len(nrow(ext$y)), loc)
  b <- list(`Model quantile` = bound_at(q, raw), `Conformal, development patients` = bound_at(q, k_dev),
            `Conformal, local patients` = bound_at(q, k_loc))
  do.call(rbind, lapply(names(b), function(m) data.frame(
    Method = m, Coverage = cover(b[[m]], test), Median_bound = median(b[[m]][test]),
    t(sapply(levels(groups), function(g) cover(b[[m]], intersect(test, which(groups == g))))), check.names = FALSE)))
})
runs <- do.call(rbind, runs)
runs$Method <- factor(runs$Method, unique(runs$Method))
glioma <- aggregate(. ~ Method, runs, mean)
cat("\n--- External coverage of the 90% bound, mean over", N_SPLIT, "splits. Median bound in days ---\n")
print(glioma, digits = 3, row.names = FALSE)

# Sampling error of external coverage: bootstrap patients for one fixed bound
f_all <- fit_quantiles(dev$x, dev$y); b_all <- bound_at(f_all(ext$x), raw)
bs <- replicate(1000, cover(b_all, sample(nrow(ext$y), replace = TRUE)))
cat(sprintf("Model quantile, developed in all %d patients: coverage %.3f (95%% interval %.3f to %.3f)\n",
            nrow(dev$y), cover(b_all), quantile(bs, 0.025), quantile(bs, 0.975)))

# --- 4. Figures ----
sim_table$Method <- factor(sim_table$Method, rev(unique(sim_table$Method)))
p1 <- ggplot(sim_table, aes(Coverage, Method)) + geom_vline(xintercept = 1 - ALPHA, linetype = "dashed") +
  geom_linerange(aes(xmin = P05, xmax = P95)) + geom_point(size = 2.8, color = "steelblue") + facet_wrap(~ Scenario) +
  labs(title = "Does a 90% Bound Hold in 90% of Patients?", subtitle = "Simulation with known survival times. Mean and 5th to 95th percentile of 200 repeats",
       x = "True coverage", y = NULL) + clinical_theme()
save_plot_both(p1, "Lesson40_Simulated_Coverage", width = 11, height = 4)
long <- do.call(rbind, lapply(c("Coverage", levels(groups)), function(g) data.frame(Method = runs$Method, Group = ifelse(g == "Coverage", "All patients", g), Coverage = runs[[g]])))
p2 <- ggplot(long, aes(Group, Coverage, fill = Method)) + geom_hline(yintercept = 1 - ALPHA, linetype = "dashed") +
  geom_boxplot(outlier.size = 0.4) + scale_fill_brewer(palette = "Set2") +
  labs(title = "External Coverage of the 90% Bound", subtitle = sprintf("CGGA 693, %d splits", N_SPLIT), x = NULL, y = "Estimated coverage", fill = NULL) +
  clinical_theme() + theme(legend.position = "bottom")
save_plot_both(p2, "Lesson40_External_Coverage", width = 8, height = 5.5)

# --- Exercises ----
# 1. Calibrate separately within each grade. Does coverage become even? What does it cost?
# 2. Replace the Cox model in `fit_quantiles` with a random survival forest.
# 3. In the simulation, make censoring depend on x1^2. When does the weighted method fail?
