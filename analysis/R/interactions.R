# Three-way interaction checks for the submitted paper's claims about self-isolation: does the
# self-isolation rate change how the asymptomatic share (term "asym") or the presymptomatic share of the
# infectious period (term "share") moderates the 4-vs-0 tests/week effect?
# (Methods, "Statistical analysis", paragraph on three-way interactions.)
INTERACTION_TERMS <- list(asym = c("u_piL", "u_asym"), share = c("u_piL", "u_share"))

# The main GAM plus one three-way tensor interaction ti(u_theta, a, b).
# e.g. pair = c("u_piL", "u_asym") adds ti(u_theta, u_piL, u_asym, k = 4): a smooth surface that
# lets the testing x asymptomatic-share interaction itself change with self-isolation.
fit_gam3 <- function(sc, pair, y = "y50") {
  d <- sc; d$Y <- d[[y]]
  f <- stats::update(GAM_FORMULA, stats::as.formula(sprintf(". ~ . + ti(u_theta, %s, %s, k = 4)", pair[1], pair[2])))
  mgcv::gam(f, family = stats::quasibinomial, method = "REML", data = d)
}

# Testing effect at the 2 x 2 corners (10th/90th percentile) of the self-isolation rate and the other moderator.
# Other inputs at their midpoints. p0, p4 = predicted risk at 0 and 4 tests/week (u_theta 0, 1).
ix_cells <- function(model, pair, q = c(0.1, 0.9)) {
  g <- expand.grid(qa = q, qb = q)
  nd <- data.frame(u_tau = 0.5, u_piL = 0.5, u_asym = 0.5, u_share = 0.5)[rep(1, nrow(g)), ]
  nd[[pair[1]]] <- g$qa; nd[[pair[2]]] <- g$qb
  p0 <- predict_p(model, cbind(nd, u_theta = 0)); p4 <- predict_p(model, cbind(nd, u_theta = 1))
  data.frame(piL_q = g$qa, other_q = g$qb, p0 = p0, p4 = p4, ard = p0 - p4, rr = p4 / p0)
}

# Change in the testing effect from low to high of the other moderator, at low and high self-isolation,
# and the difference between the two (the interaction contrast), on the ARD and log-RR scales.
# In terms of the 2 x 2 table of ARDs:
#   d_ard_at_piL_low  = ARD(piL low,  other high) - ARD(piL low,  other low)
#   d_ard_at_piL_high = ARD(piL high, other high) - ARD(piL high, other low)
#   interaction_ard   = d_ard_at_piL_high - d_ard_at_piL_low  (0 if self-isolation does not
#                       change how the other moderator modifies the testing effect)
ix_contrasts <- function(cells) {
  at <- function(qa, qb, v) cells[[v]][cells$piL_q == qa & cells$other_q == qb]   # value v at one corner
  lo <- min(cells$piL_q); hi <- max(cells$piL_q)
  d_ard_lo <- at(lo, hi, "ard") - at(lo, lo, "ard"); d_ard_hi <- at(hi, hi, "ard") - at(hi, lo, "ard")
  d_lrr_lo <- log(at(lo, hi, "rr")) - log(at(lo, lo, "rr")); d_lrr_hi <- log(at(hi, hi, "rr")) - log(at(hi, lo, "rr"))
  c(d_ard_at_piL_low = d_ard_lo, d_ard_at_piL_high = d_ard_hi, interaction_ard = d_ard_hi - d_ard_lo,
    d_logrr_at_piL_low = d_lrr_lo, d_logrr_at_piL_high = d_lrr_hi, interaction_logrr = d_lrr_hi - d_lrr_lo)
}

# F test of each three-way term against the main GAM, plus corner effects and contrasts with
# scenario-bootstrap percentile intervals (same resample indices as the other bootstraps).
# Returns three tables: tests (F statistic, p-value, deviance explained with and without the
# term), cells (the 2 x 2 corners with intervals) and contrasts (with intervals).
interaction_check <- function(sc, B = 200L, seed = 20261205, cores = 1L, y = "y50", rm = NULL) {
  base <- fit_gam(sc, y)
  plan <- boot_plan(nrow(sc), B, seed, rm)
  qq <- function(x, p) if (length(x)) unname(stats::quantile(x, p)) else NA_real_
  res <- lapply(names(INTERACTION_TERMS), function(term) {
    pair <- INTERACTION_TERMS[[term]]
    # F test: does adding the three-way term reduce the deviance by more than chance would?
    m3 <- fit_gam3(sc, pair, y); a <- stats::anova(base, m3, test = "F")
    cells <- ix_cells(m3, pair); est <- ix_contrasts(cells)
    # Bootstrap: refit the three-way model to each resampled data set.
    reps <- parallel::mclapply(seq_len(B), function(b) tryCatch({
      mb <- fit_gam3(boot_data(sc, plan, b, rm), pair, y)
      if (!isTRUE(mb$converged)) stop("not converged")
      cb <- ix_cells(mb, pair); list(cells = cb, con = ix_contrasts(cb))
    }, error = function(e) NULL), mc.cores = cores)
    ok <- Filter(Negate(is.null), reps); nf <- B - length(ok)
    # Percentile intervals for each corner's ARD and RR, and for each contrast.
    ard_m <- vapply(ok, function(r) r$cells$ard, numeric(4)); rr_m <- vapply(ok, function(r) r$cells$rr, numeric(4))
    cm <- if (length(ok)) do.call(rbind, lapply(ok, `[[`, "con")) else matrix(NA_real_, 0, length(est), dimnames = list(NULL, names(est)))
    cells <- cbind(term = term, cells,
                   ard_lo = apply(ard_m, 1, qq, 0.025), ard_hi = apply(ard_m, 1, qq, 0.975),
                   rr_lo = apply(rr_m, 1, qq, 0.025), rr_hi = apply(rr_m, 1, qq, 0.975))
    list(test = data.frame(term = term, F = a$F[2], p_value = a[2, "Pr(>F)"],
                           dev_expl_base = summary(base)$dev.expl, dev_expl_3way = summary(m3)$dev.expl),
         cells = cells,
         contrasts = data.frame(term = term, contrast = names(est), est = unname(est),
                                lo = apply(cm, 2, qq, 0.025), hi = apply(cm, 2, qq, 0.975), n_failed = nf))
  })
  list(tests = do.call(rbind, lapply(res, `[[`, "test")), cells = do.call(rbind, lapply(res, `[[`, "cells")),
       contrasts = do.call(rbind, lapply(res, `[[`, "contrasts")))
}
