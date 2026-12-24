# Sensitivity-block comparisons, outcome thresholds, time horizon, network variation, Monte Carlo error.

# Smaller GAM for the 125-scenario sensitivity blocks.
# Fewer basis functions (k = 4) and only one interaction (testing x transmissibility), because
# 125 scenarios cannot support the full model of metamodel.R.
fit_gam_small <- function(sc, y = "y50") {
  d <- sc; d$Y <- d[[y]]
  mgcv::gam(cbind(Y, n - Y) ~ s(u_theta, k = 4) + s(u_tau, k = 4) + s(u_piL, k = 4) + s(u_asym, k = 4) +
              s(u_share, k = 4) + ti(u_theta, u_tau, k = 3), family = stats::quasibinomial, method = "REML", data = d)
}

# 4-vs-0 tests/week effect with every moderator at its midpoint.
# Returns the predicted risks p0 and p4, ARD = p0 - p4 and RR = p4 / p0.
effect_at_mid <- function(model) {
  mid <- data.frame(u_tau = 0.5, u_piL = 0.5, u_asym = 0.5, u_share = 0.5)
  p0 <- predict_p(model, cbind(mid, u_theta = 0)); p4 <- predict_p(model, cbind(mid, u_theta = 1))
  c(p0 = p0, p4 = p4, ard = p0 - p4, rr = p4 / p0)
}

# Paired comparison of a sensitivity block with the main run on the same scenarios.
# sc_main_sub: scenario summaries of the matching main runs (same scenarios and seeds);
# sc_block: the sensitivity block's. For each scenario, d = outbreak probability in the block
# minus in the main runs; reports mean(d) with a t-based 95% interval, and the testing effect at
# the midpoint from small GAMs fitted separately to each (a row of Table 3 and Supplementary Figure S4).
block_compare <- function(sc_main_sub, sc_block, label, fitter = fit_gam_small) {
  m <- merge(sc_main_sub[, c("scenario_id", "y50", "n")], sc_block[, c("scenario_id", "y50", "n")],
             by = "scenario_id", suffixes = c("_m", "_b"))
  d <- m$y50_b / m$n_b - m$y50_m / m$n_m
  h <- stats::qt(0.975, length(d) - 1) * stats::sd(d) / sqrt(length(d))   # half-width of the 95% interval
  em <- effect_at_mid(fitter(sc_main_sub)); eb <- effect_at_mid(fitter(sc_block))
  data.frame(block = label, p50_main = mean(m$y50_m / m$n_m), p50_block = mean(m$y50_b / m$n_b),
             mean_diff = mean(d), diff_lo = mean(d) - h, diff_hi = mean(d) + h,
             ard_main = em[["ard"]], ard_block = eb[["ard"]], rr_main = em[["rr"]], rr_block = eb[["rr"]])
}

# Testing effect (4 vs 0, moderators at midpoint) for each outbreak-size threshold.
# Refits the main GAM with the outbreak defined as >= 10, 20, 25, 50 or 100 infections, with
# bootstrap intervals as in testing_effects().
threshold_effects <- function(sc_main, thresholds = c(10, 20, 25, 50, 100), B = 200L, seed = 20261205,
                              fitter = fit_gam, cores = 1L, rm = NULL) {
  mid <- data.frame(moderator = "all_mid", q = 0.5, u_tau = 0.5, u_piL = 0.5, u_asym = 0.5, u_share = 0.5)
  do.call(rbind, lapply(thresholds, function(th) {
    f <- function(d, ...) fitter(d, y = paste0("y", th))      # the fitter, with this threshold's counts
    te <- testing_effects(sc_main, grid = mid, freq = c(0, 4), B = B, seed = seed, fitter = f, cores = cores, rm = rm)
    r <- te[te$freq == 4, ]
    data.frame(threshold = th, p0 = te$p[te$freq == 0], p4 = r$p, ard = r$ard, ard_lo = r$ard_lo, ard_hi = r$ard_hi,
               rr = r$rr, rr_lo = r$rr_lo, rr_hi = r$rr_hi, n_failed = r$n_failed)
  }))
}

# Day-100 versus day-200 outcomes on the same scenarios: does testing prevent or delay outbreaks?
# (If testing only delayed outbreaks, its effect would shrink with the longer horizon.)
horizon_compare <- function(sc_main_sub, sc_h200, fitter = fit_gam_small) {
  e1 <- effect_at_mid(fitter(sc_main_sub)); e2 <- effect_at_mid(fitter(sc_h200))
  data.frame(p50_day100 = mean(sc_main_sub$y50 / sc_main_sub$n), p50_day200 = mean(sc_h200$y50 / sc_h200$n),
             ard_day100 = e1[["ard"]], ard_day200 = e2[["ard"]], rr_day100 = e1[["rr"]], rr_day200 = e2[["rr"]])
}

# Network-to-network variation within scenarios (binomial GLM on scenario x network counts).
# Counts outbreaks for each scenario on each of the 10 networks, then compares two logistic
# models: scenario only, and scenario + network. The likelihood-ratio test asks whether outbreak
# risk differs between networks beyond chance. Also returns each network's odds ratio against
# network 1, and share_var, the network effects' share of the variance of the scenario and
# network effects on the log-odds scale.
network_variation <- function(runs_main) {
  runs_main$o <- runs_main$cum_inf >= 50
  a <- stats::aggregate(o ~ scenario_id + network_id, data = runs_main, FUN = function(x) c(y = sum(x), n = length(x)))
  agg <- data.frame(scenario_id = a$scenario_id, network_id = a$network_id, y = a$o[, "y"], n = a$o[, "n"])
  full <- stats::glm(cbind(y, n - y) ~ factor(scenario_id) + factor(network_id), family = stats::binomial, data = agg)
  red <- stats::glm(cbind(y, n - y) ~ factor(scenario_id), family = stats::binomial, data = agg)
  lr <- red$deviance - full$deviance; df <- red$df.residual - full$df.residual    # LR statistic and its df (9)
  co <- summary(full)$coefficients; nets <- sort(unique(agg$network_id))
  rows <- paste0("factor(network_id)", nets[-1])
  b <- co[rows, "Estimate"]; se <- co[rows, "Std. Error"]
  or <- data.frame(network_id = nets, or = c(1, exp(b)), lo = c(1, exp(b - 1.96 * se)), hi = c(1, exp(b + 1.96 * se)))
  net_eff <- c(0, b)
  sc_rows <- grep("^factor\\(scenario_id\\)", rownames(co)); sc_eff <- c(0, co[sc_rows, "Estimate"])
  list(or = or, lr_stat = lr, df = df, p_value = stats::pchisq(lr, df, lower.tail = FALSE),
       share_var = stats::var(net_eff) / (stats::var(net_eff) + stats::var(sc_eff)))
}

# Running outbreak-probability estimates over the first n runs of selected scenarios.
# (Supplementary Figure S3: how the estimate settles as runs are added, with Wilson intervals.)
mc_convergence <- function(runs, ids, ns = c(25, 50, 100, 200, 400, 600, 800, 1000)) {
  do.call(rbind, lapply(ids, function(id) {
    d <- runs[runs$scenario_id == id, ]; d <- d[order(d$run), ]
    ns_ok <- ns[ns <= nrow(d)]
    y <- vapply(ns_ok, function(k) sum(d$cum_inf[seq_len(k)] >= 50), 0)
    w <- wilson_ci(y, ns_ok)
    data.frame(scenario_id = id, n = ns_ok, p = y / ns_ok, lo = w[, "lo"], hi = w[, "hi"])
  }))
}

# Largest and median binomial standard error of the scenarios' outbreak probabilities.
mc_se_summary <- function(sc_main) data.frame(max_se = max(sc_main$se50), median_se = stats::median(sc_main$se50))

# Main runs that share seeds with a block's runs (each block reuses main runs' seeds), checked by
# the index case's degree (skip the check for the hub block, where placement changes the index case).
# With the same seed, network and random placement, a main run and a block run start from the
# same index case, so its number of contacts must match; a mismatch means the runs are not paired.
matched_main <- function(runs_main, runs_block, check_pairing = TRUE) {
  key <- unique(runs_block[, c("scenario_id", "run")])
  m <- merge(runs_main, key, by = c("scenario_id", "run"))
  if (nrow(m) != nrow(key)) stop("main runs are missing for ", nrow(key) - nrow(m), " block runs")
  if (check_pairing) {
    p <- merge(m[, c("scenario_id", "run", "index_degree")], runs_block[, c("scenario_id", "run", "index_degree")],
               by = c("scenario_id", "run"))
    bad <- sum(p$index_degree.x != p$index_degree.y)
    if (bad) stop(bad, " block runs have a different index case degree from the main run with the same seed: runs are not paired")
  }
  m[order(m$scenario_id, m$run), ]
}

# Distribution of final outbreak size across every run, in log-spaced bins (Supplementary Figure S5).
# The outcome is strongly bimodal: a run either dies out while cases are in single digits or escapes
# and sweeps hundreds of people, so almost none ends between 10 and 100 infections. That is why the
# choice of outbreak threshold barely changes the results (Supplementary Table S8).
final_size_dist <- function(runs, breaks = c(1, 2, 3, 5, 10, 20, 25, 50, 100, 200, 300, 500, Inf)) {
  n <- as.integer(table(cut(runs$cum_inf, breaks = breaks, right = FALSE)))
  data.frame(lower = utils::head(breaks, -1), upper = breaks[-1], n = n,
             pct = 100 * n / nrow(runs))
}
