# Supplementary Table S3 (time to isolation), Table S4 (secondary outcomes) and the degree columns of Table S9.

# Daily probability of isolation by testing, equation (2): q = 1 / (1 / (theta_L * sigma * m) + d), with
# theta_L = f / 7. The mean time to test-driven isolation is 1/q days, for a person who stays in the stage.
isolation_timing <- function(sigma = 0.75, d = 1, freq = c(1, 2, 4, 7),
                             m = c("Exposed (not yet infectious)" = 0.15, "Presymptomatic" = 0.48,
                                   "Symptomatic" = 1, "Asymptomatic" = 0.8)) {
  # One row per stage x testing frequency; effective sensitivity = sigma * m (e.g. 0.75 x 0.48 = 0.36).
  g <- expand.grid(tests_per_week = freq, stage = names(m), stringsAsFactors = FALSE)
  g$effective_sensitivity <- sigma * m[g$stage]
  q <- 1 / (1 / (g$tests_per_week / 7 * g$effective_sensitivity) + d)
  out <- data.frame(tests_per_week = g$tests_per_week, stage = g$stage, effective_sensitivity = unname(g$effective_sensitivity),
                    daily_prob_test_isolation = unname(q), mean_days_to_test_isolation = unname(1 / q))
  rownames(out) <- NULL
  out
}

# Degree summary of each contact network. hub20_mean_deg is the mean degree of nodes 1-20, where the hub-placement
# sensitivity analysis puts the laboratory workers (the network's oldest nodes; R/run.R uses 1:20).
network_degrees <- function(nets, hub = 1:20) {
  do.call(rbind, lapply(seq_along(nets), function(k) {
    deg <- as.numeric(Matrix::rowSums(nets[[k]]))      # number of contacts of each node
    data.frame(network = k, mean_deg = mean(deg), median_deg = stats::median(deg), max_deg = max(deg),
               hub20_mean_deg = mean(deg[hub]))
  }))
}

# Secondary outcomes for each representative profile and test frequency, from the profile runs.
# Medians are over runs with an outbreak (>= 50 infections) or with a confirmed positive, so NA when there are none.
secondary_outcomes <- function(runs, prof) {
  # Attach each run's profile (R0, archetype) and testing frequency, then summarize the runs of each
  # profile x frequency (columns described in Supplementary Table S4's footnote). Archetypes keep
  # the order in which prof lists them (mild, intermediate, severe).
  d <- merge(runs, prof[, c("scenario_id", "R0", "archetype", "freq_per_week")], by = "scenario_id")
  g <- unique(d[, c("R0", "archetype", "freq_per_week")])
  g <- g[order(g$R0, match(g$archetype, unique(prof$archetype)), g$freq_per_week), ]
  out <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
    x <- d[d$R0 == g$R0[i] & d$archetype == g$archetype[i] & d$freq_per_week == g$freq_per_week[i], ]
    # ob: total infections in runs with an outbreak; fp: day of the first confirmed positive, where any.
    ob <- x$cum_inf[x$cum_inf >= 50]; fp <- x$first_pos_day[!is.na(x$first_pos_day)]
    data.frame(R0 = g$R0[i], archetype = g$archetype[i], tests_per_week = g$freq_per_week[i],
               n = nrow(x), p_any_secondary = mean(x$any_secondary), p_community = mean(x$any_community),
               p_outbreak50 = mean(x$cum_inf >= 50), mean_total_infections = mean(x$cum_inf),
               median_total_if_outbreak = if (length(ob)) stats::median(ob) else NA_real_,
               p_active_at_day100 = mean(x$active_end > 0),
               median_first_positive_day = if (length(fp)) stats::median(fp) else NA_real_,
               p_any_positive = mean(!is.na(x$first_pos_day)))
  }))
  rownames(out) <- NULL
  out
}
