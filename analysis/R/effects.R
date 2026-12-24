# Testing effects (risk at 0/1/2/4 tests per week) at pre-specified moderator settings.
#
# Effect measures, comparing f tests per week with none (Methods, "Statistical analysis"):
#   ARD = p(0) - p(f)  absolute risk difference: outbreak risk prevented per LAI
#   RR  = p(f) / p(0)  relative risk; relative risk reduction RRR = 1 - RR
#   1 / ARD            LAIs per outbreak prevented
# p(f) is the outbreak probability predicted by the metamodel.

# Each moderator at quantiles q of its range, the others at the midpoint.
# 4 moderators x 3 quantiles = 12 rows (on the unit scale, quantile q is simply u = q).
mod_grid <- function(q = c(0.1, 0.5, 0.9)) {
  do.call(rbind, lapply(U4, function(v) {
    d <- data.frame(moderator = v, q = q, u_tau = 0.5, u_piL = 0.5, u_asym = 0.5, u_share = 0.5)
    d[[v]] <- q
    d
  }))
}

# Predicted risk for every grid row (rows) x testing frequency (columns).
# Testing frequency f tests/week is u_theta = f / 4 on the unit scale.
risk_matrix <- function(model, grid, freq) {
  matrix(vapply(freq, function(f) predict_p(model, cbind(grid[, U4, drop = FALSE], u_theta = f / 4)),
                numeric(nrow(grid))), nrow = nrow(grid), ncol = length(freq))
}

# Risks, ARDs and RRs at every grid row and testing frequency, with 95% bootstrap percentile
# intervals from B refits of the metamodel (see bootstrap.R). freq must start with 0 (the
# comparator). Returns one row per moderator x quantile x frequency; n_failed counts replicates
# whose fit failed or did not converge (they are left out).
testing_effects <- function(sc, grid = mod_grid(), freq = c(0, 1, 2, 4), B = 200L, seed = 20261205,
                            fitter = fit_gam, cores = 1L, rm = NULL) {
  stopifnot(freq[1] == 0)
  plan <- boot_plan(nrow(sc), B, seed, rm)
  P <- risk_matrix(fitter(sc), grid, freq)          # point estimates from the full-data fit
  one <- function(b) tryCatch({
    mb <- fitter(boot_data(sc, plan, b, rm))
    if (isFALSE(mb$converged)) stop("not converged")
    risk_matrix(mb, grid, freq)
  }, error = function(e) NULL)
  reps <- Filter(Negate(is.null), if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores) else lapply(seq_len(B), one))
  arr <- array(unlist(reps), dim = c(nrow(grid), length(freq), length(reps)))   # grid x freq x replicates
  q <- function(x, p) if (length(x)) unname(stats::quantile(x, p)) else NA_real_
  # For each grid row i and frequency j: the risk, ARD and RR, each with the 2.5th and 97.5th
  # percentiles of its bootstrap distribution (ARD and RR are computed within each replicate).
  out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) do.call(rbind, lapply(seq_along(freq), function(j) {
    pb <- arr[i, j, ]; p0b <- arr[i, 1, ]
    data.frame(moderator = grid$moderator[i], q = grid$q[i], freq = freq[j],
               p = P[i, j], p_lo = q(pb, 0.025), p_hi = q(pb, 0.975),
               ard = P[i, 1] - P[i, j], ard_lo = q(p0b - pb, 0.025), ard_hi = q(p0b - pb, 0.975),
               rr = P[i, j] / P[i, 1], rr_lo = q(pb / p0b, 0.025), rr_hi = q(pb / p0b, 0.975))
  }))))
  out$n_failed <- B - length(reps)
  out
}

# Predicted outbreak risk against testing frequency (0 to 4 tests/week in steps of 0.25) for one
# moderator at its 10th, 50th and 90th percentiles, the others at their midpoints (the curves of
# Figure 3).
marginal_curves <- function(model, moderator, q = c(0.1, 0.5, 0.9), freq = seq(0, 4, by = 0.25)) {
  g <- mod_grid(q); g <- g[g$moderator == moderator, ]
  do.call(rbind, lapply(seq_len(nrow(g)), function(i)
    data.frame(moderator = moderator, q = g$q[i], freq = freq,
               p = predict_p(model, cbind(g[rep(i, length(freq)), U4], u_theta = freq / 4)))))
}
