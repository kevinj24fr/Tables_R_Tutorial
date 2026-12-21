#' ---
#' title: "Lesson 41: Emulating a Target Trial"
#' ---
#'
#' Patients who start a treatment must first live long enough to start it. If
#' this is ignored, a useless treatment looks effective (immortal time bias).
#'
#' CGGA records whether a patient was treated, but not when, so the problem
#' cannot be repaired there (Lessons 15 and 16). This lesson uses simulated
#' patients instead: the true effect is known, and each method can be graded.

source("R/utils.R")
load_required_packages(c("dplyr", "ggplot2", "survival"))
set.seed(41)
ensure_plots_dir()
MONTHS <- 24; GRACE <- 3; N <- 1000; N_SIM <- 200

# --- 1. The target trial ----
# Eligibility   newly diagnosed patients
# Strategies    A: start treatment within 3 months.  B: never start treatment
# Time zero     diagnosis, the same for both strategies
# Outcome       death within 24 months
# Confounder    performance status: frail patients start less often and die earlier

# --- 2. Simulated cohort, month by month ----
#' @param effect Hazard ratio of treatment (1 = no effect)
#' @param strategy "observed", or force "start" / "never" to obtain the truth
simulate <- function(n, effect, strategy = "observed") {
  frail <- rbinom(n, 1, 0.4)
  start <- rep(Inf, n); death <- rep(Inf, n); alive <- rep(TRUE, n)
  for (m in seq_len(MONTHS)) {
    p_start <- if (strategy == "never") 0 else ifelse(frail == 1, 0.12, 0.35)
    if (m > GRACE) p_start <- p_start * 0.3
    begins <- alive & is.infinite(start) & runif(n) < p_start
    if (strategy == "start" && m == GRACE) begins <- alive & is.infinite(start)
    start[begins] <- m
    hazard <- 0.05 * ifelse(frail == 1, 2.5, 1) * ifelse(start <= m, effect, 1)
    dies <- alive & runif(n) < 1 - exp(-hazard)
    death[dies] <- m; alive[dies] <- FALSE
  }
  data.frame(frail, start, time = pmin(death, MONTHS), event = as.numeric(is.finite(death)))
}
truth <- function(effect) mean(simulate(1e6, effect, "start")$event == 0) - mean(simulate(1e6, effect, "never")$event == 0)

# --- 3. Five analyses ----
# Each returns the difference in 24-month survival, treated minus untreated.
km24 <- function(time, event, w = rep(1, length(time))) {
  s <- 1; for (m in seq_len(MONTHS)) s <- s * (1 - sum(w[time == m & event == 1]) / sum(w[time >= m])); s
}
standardize <- function(fit, d) {                 # average over the observed mix of patients
  p <- function(a) mean(summary(survfit(fit, newdata = transform(d, treated = a)), times = max(fit$y[, 1]), extend = TRUE)$surv)
  p(1) - p(0)
}
ever_treated <- function(d) { t <- is.finite(d$start); km24(d$time[t], d$event[t]) - km24(d$time[!t], d$event[!t]) }
ever_adjusted <- function(d) {
  d$treated <- as.numeric(is.finite(d$start)); standardize(coxph(Surv(time, event) ~ treated + frail, d), d)
}
landmark <- function(d) {                         # only patients alive after the grace period
  d <- d[d$time > GRACE, ]; d$treated <- as.numeric(d$start <= GRACE); d$time <- d$time - GRACE
  standardize(coxph(Surv(time, event) ~ treated + frail, d), d)
}

# Clone, censor, weight. Every patient enters both arms at time zero. A clone is
# censored when the patient departs from the strategy of that arm. Weights make
# up for the censored clones.
clone_censor_weight <- function(d, adjust = TRUE) {
  long <- d[rep(seq_len(nrow(d)), d$time), ]
  long$id <- rep(seq_len(nrow(d)), d$time); long$month <- sequence(d$time)
  long$dies <- as.numeric(long$month == long$time & long$event == 1)
  long$begins <- as.numeric(long$month == long$start)
  at_risk <- long$month <= long$start             # not yet treated at the start of the month
  form <- if (adjust) begins ~ factor(pmin(month, GRACE + 1)) * frail else begins ~ factor(pmin(month, GRACE + 1))
  long$p <- 0
  fit <- glm(form, binomial, long[at_risk, ])
  long$p[at_risk] <- fitted(fit)
  survival <- function(rows, w) {
    s <- 1; for (m in seq_len(MONTHS)) { k <- rows & long$month == m; s <- s * (1 - sum(w[k] * long$dies[k]) / sum(w[k])) }; s
  }
  # Arm B: stay while untreated. Weight = 1 / probability of still being untreated
  stay <- ave(ifelse(at_risk, 1 - long$p, 1), long$id, FUN = cumprod)
  s_b <- survival(long$start > long$month, 1 / stay)
  # Arm A: patients who have not started at the end of the grace period leave.
  # Those who start in its last month also represent the ones who left.
  p_last <- ave(ifelse(long$month == GRACE & at_risk, long$p, 1), long$id, FUN = cumprod)
  s_a <- survival(long$month < GRACE | long$start <= GRACE, 1 / p_last)
  s_a - s_b
}
methods <- list(`Ever versus never treated` = ever_treated, `Same, adjusted for performance status` = ever_adjusted,
                `Landmark at 3 months, adjusted` = landmark,
                `Clone-censor-weight, no adjustment` = function(d) clone_censor_weight(d, FALSE),
                `Clone-censor-weight, adjusted` = clone_censor_weight)

# --- 4. Results over repeated cohorts ----
scenarios <- c(`No effect (HR 1.0)` = 1, `Real benefit (HR 0.7)` = 0.7)
CORES <- if (.Platform$OS.type == "windows") 1 else 4
RNGkind("L'Ecuyer-CMRG"); set.seed(41)
res <- do.call(rbind, lapply(names(scenarios), function(s) {
  tr <- truth(scenarios[[s]])
  est <- do.call(rbind, parallel::mclapply(seq_len(N_SIM), function(i) { d <- simulate(N, scenarios[[s]]); sapply(methods, function(f) f(d)) }, mc.cores = CORES))
  data.frame(Scenario = s, Method = colnames(est), Truth = tr, Mean = colMeans(est), SD = apply(est, 2, sd),
             Bias = colMeans(est) - tr, SE_bias = apply(est, 2, sd) / sqrt(N_SIM), row.names = NULL)
}))
cat(sprintf("\n--- Difference in 24-month survival: %d simulated cohorts of %d patients ---\n", N_SIM, N))
print(res, digits = 2, row.names = FALSE)

# --- 5. The same problem as a hazard ratio, one large cohort ----
d <- simulate(20000, 1); d$id <- seq_len(nrow(d))
naive <- coxph(Surv(time, event) ~ is.finite(start) + frail, d)
# Time-dependent treatment: each patient counts as untreated until treatment starts.
# Treatment acts from the beginning of the starting month.
before <- transform(d, t0 = 0, t1 = pmin(time, start - 1), on = 0); before$event <- as.numeric(d$event == 1 & d$time <= d$start - 1)
after <- transform(d, t0 = start - 1, t1 = time, on = 1)[is.finite(d$start), ]
split <- rbind(before[before$t1 > before$t0, ], after[after$t1 > after$t0, ])
timedep <- coxph(Surv(t0, t1, event) ~ on + frail, split)
hr <- function(f) sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(f)[1]), exp(confint(f)[1, 1]), exp(confint(f)[1, 2]))
cat("\nUseless treatment, true hazard ratio 1.00, 20,000 patients\n")
cat("Ever versus never treated, adjusted:  ", hr(naive), "\n")
cat("Treatment as a time-dependent variable:", hr(timedep), "\n")

# --- 6. Figure ----
res$Method <- factor(res$Method, rev(names(methods)))
p <- ggplot(res, aes(Mean, Method)) + geom_vline(aes(xintercept = Truth), linetype = "dashed", color = "firebrick") +
  geom_linerange(aes(xmin = Mean - 1.96 * SD, xmax = Mean + 1.96 * SD)) + geom_point(size = 2.8, color = "steelblue") +
  facet_wrap(~ Scenario) +
  labs(title = "Which Analysis Recovers the Truth?", subtitle = sprintf("Red: true effect. Lines: range covering 95%% of %d simulated cohorts", N_SIM),
       x = "Difference in 24-month survival", y = NULL) + clinical_theme()
save_plot_both(p, "Lesson41_Target_Trial", width = 10, height = 4.5)

# --- Exercises ----
# 1. Hide the confounder: remove `frail` from the last two methods. How large is the bias?
# 2. Lengthen the grace period to 6 months. What happens to the naive estimate?
# 3. Write the target trial table for a treatment question in your own registry (TARGET items).
