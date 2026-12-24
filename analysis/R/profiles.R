# Risk tables for the representative profiles (direct simulation), the mild-versus-severe archetype
# contrast, and the metamodel check.
#
# Unlike the main analysis, profile results come straight from the simulations (1,000 runs per
# profile and testing frequency), not from the metamodel (Methods, "Representative profiles").

# Wilson score interval for a proportion y / n (Wilson 1927): better than p +/- 1.96 SE when p is
# near 0 or 1. Returns a matrix with columns lo and hi.
wilson_ci <- function(y, n, conf = 0.95) {
  z <- stats::qnorm(1 - (1 - conf) / 2); p <- y / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  cbind(lo = centre - half, hi = centre + half)
}

# One row per profile x frequency (1, 2, 4 per week) against that profile's 0-per-week baseline.
# Columns: p0 (risk with no routine testing) and p (risk with testing), each with a Wilson
# interval; ard = p0 - p with a Newcombe interval; rr = p / p0 with a log-scale interval;
# nns = 1 / ard, the number of LAIs per outbreak prevented; note flags special cases.
# (Table 2 and Figure 2.)
profile_table <- function(sc_prof, profiles) {
  d <- merge(profiles[, c("scenario_id", "profile_id", "R0", "archetype", "freq_per_week")],
             sc_prof[, c("scenario_id", "n", "y50")], by = "scenario_id")
  out <- do.call(rbind, lapply(split(d, d$profile_id), function(g) {
    # g = the four scenarios (0, 1, 2, 4 tests/week) of one profile; b = its 0-per-week baseline.
    b <- g[g$freq_per_week == 0, ]; stopifnot(nrow(b) == 1)
    w0 <- wilson_ci(b$y50, b$n); p0 <- b$y50 / b$n
    do.call(rbind, lapply(which(g$freq_per_week > 0), function(i) {
      y <- g$y50[i]; n <- g$n[i]; p <- y / n; w <- wilson_ci(y, n)
      ard <- p0 - p
      note <- character()
      # Relative risk with a 95% interval on the log scale, SE(log RR) = sqrt(1/y - 1/n + 1/y0 - 1/n0).
      # Not defined if the baseline had no outbreaks; if testing had none, y = 0.5 is used for
      # the interval so its log is finite.
      if (b$y50 == 0) { rr <- NA_real_; rr_lo <- NA_real_; rr_hi <- NA_real_; note <- c(note, "no outbreaks at baseline") }
      else {
        yy <- if (y == 0) 0.5 else y
        if (y == 0) note <- c(note, "no outbreaks with testing (RR interval uses a 0.5 correction)")
        rr <- p / p0; se <- sqrt(1 / yy - 1 / n + 1 / b$y50 - 1 / b$n)
        rr_lo <- (yy / n) / p0 * exp(-1.96 * se); rr_hi <- (yy / n) / p0 * exp(1.96 * se)
      }
      nns <- if (ard > 0) 1 / ard else { note <- c(note, "no reduction"); Inf }
      # The ARD interval is Newcombe's (1998) hybrid score interval, built from the two Wilson
      # intervals: each side of the ARD gets the square root of the summed squared distances.
      data.frame(profile_id = g$profile_id[i], R0 = g$R0[i], archetype = g$archetype[i], freq = g$freq_per_week[i],
                 p0 = p0, p0_lo = w0[1, "lo"], p0_hi = w0[1, "hi"], p = p, p_lo = w[1, "lo"], p_hi = w[1, "hi"],
                 ard = ard,
                 ard_lo = ard - sqrt((p0 - w0[1, "lo"])^2 + (w[1, "hi"] - p)^2),
                 ard_hi = ard + sqrt((w0[1, "hi"] - p0)^2 + (p - w[1, "lo"])^2),
                 rr = rr, rr_lo = rr_lo, rr_hi = rr_hi, nns = nns, note = paste(note, collapse = "; "))
    }))
  }))
  rownames(out) <- NULL
  out[order(out$profile_id, out$freq), ]
}

# How much more testing reduces outbreak risk for the mild archetype than for the severe one, at each
# R0 and testing frequency: diff = ARD(mild) - ARD(severe), with ARD = p(0/wk) - p(f/wk), from the
# profile runs. Run j uses the same seed and network in every scenario, so the four risks in a
# contrast are correlated; the 95% interval therefore comes from a bootstrap that resamples networks,
# then runs within each network, and applies the same draw to every scenario (as in bootstrap.R).
archetype_contrast <- function(runs, prof, B = 2000L, seed = 20261205, fav = "Mild", unfav = "Severe") {
  sc <- prof[, c("scenario_id", "R0", "archetype", "freq_per_week")]
  rm <- run_matrices(runs, sc, thresholds = 50)                    # outbreak (>= 50 infections) per scenario x run
  o <- rm$om$y50
  plan <- boot_plan(nrow(sc), B, seed, rm)                         # only the run draws (plan$ridx) are used
  row_of <- function(R0, a, f) which(sc$R0 == R0 & sc$archetype == a & sc$freq_per_week == f)
  q <- function(x, p) unname(stats::quantile(x, p))
  grid <- unique(sc[sc$freq_per_week > 0, c("R0", "freq_per_week")])
  out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(k) {
    R0 <- grid$R0[k]; f <- grid$freq_per_week[k]
    i <- c(row_of(R0, fav, 0), row_of(R0, fav, f), row_of(R0, unfav, 0), row_of(R0, unfav, f))
    contrast <- function(p) c(p[1] - p[2], p[3] - p[4], (p[1] - p[2]) - (p[3] - p[4]))
    est <- contrast(rowMeans(o[i, , drop = FALSE]))
    bs <- vapply(plan$ridx, function(cols) contrast(rowMeans(o[i, cols, drop = FALSE]))[3], 0)
    data.frame(R0 = R0, freq = f, ard_mild = est[1], ard_severe = est[2], diff = est[3],
               diff_lo = q(bs, 0.025), diff_hi = q(bs, 0.975))
  }))
  rownames(out) <- NULL
  out[order(out$R0, out$freq), ]
}

# Metamodel predictions at the profile points versus direct simulation.
# Converts each profile's inputs to the unit scale used by the metamodel (the inverse of the maps
# in R/design.R), predicts its outbreak probability, and compares with the simulated one. This is
# the check against "the 36 directly simulated profile points" in the Methods.
metamodel_vs_profiles <- function(model, sc_prof, profiles, tau_range) {
  d <- merge(profiles, sc_prof[, c("scenario_id", "n", "y50")], by = "scenario_id")
  u <- data.frame(u_theta = d$freq_per_week / 4, u_tau = (d$tau - tau_range[1]) / diff(tau_range),
                  u_piL = (d$piL - 0.2) / 0.4, u_asym = (d$pA - 0.33) / 0.27, u_share = (d$InfTime_share_PS - 0.1) / 0.8)
  p_meta <- predict_p(model, u); p_sim <- d$y50 / d$n
  data.frame(scenario_id = d$scenario_id, profile_id = d$profile_id, freq = d$freq_per_week,
             p_sim = p_sim, p_meta = p_meta, diff = p_meta - p_sim)
}
