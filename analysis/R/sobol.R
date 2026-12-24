# Variance-based (Sobol) sensitivity indices computed on the fitted metamodel.
#
# WHAT SOBOL INDICES MEASURE (equation 3 of the Methods). Let Y = f(X_1, ..., X_k) be an output
# (e.g. predicted outbreak probability) and let every input vary uniformly over its range.
#   First-order index S_i = Var(E[Y | X_i]) / Var(Y): the share of the variance of Y explained by
#     X_i alone (how much Y moves, on average, when only X_i is known).
#   Total index S_Ti = E[Var(Y | X_-i)] / Var(Y): the share left unexplained if every input but
#     X_i were known, i.e. X_i alone plus every interaction involving X_i.
#   S_Ti - S_i measures how much X_i acts through interactions. sum(S_i) <= 1, with equality when
#     f has no interactions.
# The indices are computed on the metamodel (a cheap function) rather than the simulation.

# Input names in the order the functions below expect (unit-scale inputs; see metamodel.R).
U5 <- c("u_theta", "u_tau", "u_piL", "u_asym", "u_share")   # testing frequency + four others
U4 <- c("u_tau", "u_piL", "u_asym", "u_share")              # the four others ("moderators" incl. tau)

# First-order (Saltelli 2010) and total-order (Jansen) indices for f on the unit cube.
# f maps an n x k matrix of unit inputs to a numeric vector. Values are not clamped.
# (So Monte Carlo error can give an estimate slightly below 0 or above 1.)
# How the estimators work:
#   A, B   two independent N x k matrices of random inputs (each row is a random point).
#   AB_i   A with its column i replaced by B's column i: it shares input i with B and every
#          other input with A.
#   S1_i = mean(f(B) * (f(AB_i) - f(A))) / V   (Saltelli 2010): f(B) and f(AB_i) share only
#          X_i, so how strongly they move together estimates Var(E[Y | X_i]).
#   ST_i = mean((f(A) - f(AB_i))^2) / (2 V)    (Jansen 1999): f(A) and f(AB_i) differ only in
#          X_i, so their mean squared difference estimates E[Var(Y | X_-i)] (times 2).
#   V = variance of all f(A) and f(B) values.
sobol_indices <- function(f, k, N, names = paste0("x", seq_len(k))) {
  A <- matrix(stats::runif(N * k), N, k); B <- matrix(stats::runif(N * k), N, k)
  ABs <- lapply(seq_len(k), function(i) { M <- A; M[, i] <- B[, i]; M })
  y <- f(do.call(rbind, c(list(A, B), ABs)))                     # one evaluation for all (k + 2) N points
  # y holds f(A) in rows 1..N, f(B) in rows N+1..2N, then f(AB_1), ..., f(AB_k), N rows each.
  fA <- y[seq_len(N)]; fB <- y[N + seq_len(N)]
  V <- stats::var(c(fA, fB))
  out <- t(vapply(seq_len(k), function(i) {
    fABi <- y[(1 + i) * N + seq_len(N)]
    c(S1 = mean(fB * (fABi - fA)) / V, ST = mean((fA - fABi)^2) / (2 * V))
  }, numeric(2)))
  data.frame(param = names, S1 = out[, "S1"], ST = out[, "ST"], row.names = NULL)
}

# Predicted outbreak probability over all five unit inputs.
# (Returns the function f(U) used by sobol_indices(): one predicted probability per row of U.)
g_outbreak <- function(model) function(U) predict_p(model, stats::setNames(as.data.frame(U), U5))

# Testing effect (4 vs 0 tests/week) over the four moderators.
# u_theta = 0 is 0 tests/week and u_theta = 1 is 4 tests/week.
#   "ard"   absolute risk difference p0 - p4 (outbreak risk prevented by testing)
#   "logrr" log relative risk log(p4 / p0) (relative effect of testing)
g_effect <- function(model, scale = c("ard", "logrr")) {
  scale <- match.arg(scale)
  function(U) {
    d <- stats::setNames(as.data.frame(U), U4)
    p0 <- predict_p(model, cbind(d, u_theta = 0)); p1 <- predict_p(model, cbind(d, u_theta = 1))
    if (scale == "ard") p0 - p1 else log(p1 / p0)
  }
}

# Point estimate from the full-data fit; percentile intervals over B scenario-bootstrap refits.
# Each replicate b uses set.seed(seed + b) for its Sobol sample, so results do not depend on cores.
#   which    output: "outbreak" (5 inputs), or the testing effect "ard" or "logrr" (4 inputs)
#   N_point  base sample size for the point estimate (50,000)
#   N_boot   base sample size inside each bootstrap replicate (10,000, to save time)
#   rm       run matrices from run_matrices(); if given, the bootstrap also resamples networks and
#            runs (see bootstrap.R)
# Returns point estimates, 95% percentile intervals, and the number of replicates that failed.
sobol_boot <- function(sc, which = c("outbreak", "ard", "logrr"), B = 200L, N_boot = 10000L,
                       N_point = 50000L, seed = 20261205, fitter = fit_gam, cores = 1L, rm = NULL) {
  which <- match.arg(which)
  nm <- if (which == "outbreak") U5 else U4
  g <- function(m) if (which == "outbreak") g_outbreak(m) else g_effect(m, which)
  plan <- boot_plan(nrow(sc), B, seed, rm)
  # Point estimate: metamodel fitted to all scenarios.
  m <- fitter(sc)
  set.seed(seed); point <- sobol_indices(g(m), length(nm), N_point, nm)
  # Bootstrap replicate b: refit the metamodel to resampled data and recompute the indices
  # (NULL if the fit fails or does not converge).
  one <- function(b) tryCatch({
    mb <- fitter(boot_data(sc, plan, b, rm))
    if (isFALSE(mb$converged)) stop("not converged")
    set.seed(seed + b); sobol_indices(g(mb), length(nm), N_boot, nm)
  }, error = function(e) NULL)
  reps <- if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores) else lapply(seq_len(B), one)
  ok <- Filter(Negate(is.null), reps)
  # 95% percentile interval: the 2.5th and 97.5th percentiles over the replicates.
  q <- function(v, p) if (length(v)) unname(stats::quantile(v, p)) else NA_real_
  ci <- do.call(rbind, lapply(seq_along(nm), function(i) {
    s1 <- vapply(ok, function(r) r$S1[i], 0); st <- vapply(ok, function(r) r$ST[i], 0)
    data.frame(param = nm[i], S1_lo = q(s1, 0.025), S1_hi = q(s1, 0.975), ST_lo = q(st, 0.025), ST_hi = q(st, 0.975))
  }))
  list(point = point, ci = ci, n_failed = B - length(ok))
}
