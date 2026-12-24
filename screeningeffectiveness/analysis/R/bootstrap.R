# Two-level bootstrap. Every scenario reuses the same run seeds and networks, so Monte Carlo error is shared
# across scenarios and resampling scenarios alone cannot see it. With run matrices supplied, each replicate
# also resamples networks, then runs within each network, and applies that one draw to every scenario.
#
# In each bootstrap replicate (Methods, "Statistical analysis"):
#   1. resample the scenarios with replacement (625 of 625);
#   2. resample the 10 networks with replacement, then, within each network drawn, resample its
#      100 runs with replacement, giving 1,000 run numbers; the same run numbers are used for
#      every scenario, because run j used the same seed and network in every scenario;
#   3. recount each resampled scenario's outbreaks over those resampled runs;
#   4. refit the metamodel (done by the callers: effects.R, sobol.R, interactions.R).
# Percentile intervals over 200 replicates then include both sources of uncertainty.

# Outbreak indicators (scenario x run) for each threshold, rows aligned with sc, plus each run's network.
# Returns list(om = one TRUE/FALSE matrix per threshold, [scenario, run] = TRUE if that run had
# >= threshold infections; net = network of each run; run = run numbers). Stops if scenarios do
# not share the same runs, or a run's network differs between scenarios.
run_matrices <- function(runs, sc, thresholds = c(10, 20, 25, 50, 100)) {
  r <- runs[runs$scenario_id %in% sc$scenario_id, ]
  run_ids <- sort(unique(r$run)); per <- table(factor(r$scenario_id, levels = sc$scenario_id))
  if (any(per != length(run_ids))) stop("run_matrices: scenarios do not share identical run sets")
  i <- match(r$scenario_id, sc$scenario_id); j <- match(r$run, run_ids)   # row, column of each run
  if (anyDuplicated(cbind(i, j))) stop("run_matrices: duplicated scenario-run pairs, so run sets differ")
  if (any(tapply(r$network_id, r$run, function(x) length(unique(x))) > 1)) stop("run_matrices: a run's network differs between scenarios")
  om <- lapply(thresholds, function(th) { m <- matrix(FALSE, nrow(sc), length(run_ids)); m[cbind(i, j)] <- r$cum_inf >= th; m })
  names(om) <- paste0("y", thresholds)
  list(om = om, net = r$network_id[match(run_ids, r$run)], run = run_ids)
}

# Resample indices: scenarios exactly as before (set.seed(seed)); runs from a separate stream when rm is given.
# idx:  n_scen x B matrix; column b = the scenario rows drawn for replicate b.
# ridx: list of B vectors; element b = the run columns drawn for replicate b (step 2 above).
# (The run draws use their own seed, seed + 100003, so the scenario draws are the same whether or
# not runs are also resampled.)
boot_plan <- function(n_scen, B, seed, rm = NULL) {
  set.seed(seed); idx <- replicate(B, sample(n_scen, replace = TRUE))
  ridx <- NULL
  if (!is.null(rm)) {
    set.seed(seed + 100003L)
    pools <- lapply(sort(unique(rm$net)), function(k) which(rm$net == k))   # run columns of each network
    ridx <- replicate(B, unlist(lapply(sample.int(length(pools), length(pools), replace = TRUE), function(k) {
      p <- pools[[k]]; p[sample.int(length(p), length(p), replace = TRUE)]
    })), simplify = FALSE)
  }
  list(idx = idx, ridx = ridx)
}

# Replicate b's data: resampled scenario rows, with outbreak counts recomputed from the resampled runs.
# (Without rm, only the scenarios are resampled and each keeps its original counts.)
boot_data <- function(sc, plan, b, rm = NULL) {
  d <- sc[plan$idx[, b], , drop = FALSE]
  if (!is.null(rm)) {
    cols <- plan$ridx[[b]]
    for (y in intersect(names(rm$om), names(d))) d[[y]] <- rowSums(rm$om[[y]][plan$idx[, b], cols, drop = FALSE])
    d$n <- length(cols)
  }
  d
}

# How much the shared Monte Carlo error widens the intervals (Methods, "Statistical analysis").
# two:  testing_effects() for one grid row with freq = c(0, 4), bootstrapping scenarios, networks and runs
# one:  the same call without run matrices, so only scenarios are resampled
# Returns one row per scale (ard, rr): the estimate, both 95% intervals, their widths, and the ratio
# of widths (two-level / scenarios only).
bootstrap_comparison <- function(two, one) {
  a <- two[two$freq == 4, ]; b <- one[one$freq == 4, ]
  if (nrow(a) != 1L || nrow(b) != 1L) stop("bootstrap_comparison: give one grid row with freq 0 and 4")
  if (!isTRUE(all.equal(two$p, one$p))) stop("bootstrap_comparison: the two tables must share the same point estimates")
  out <- data.frame(scale = c("ard", "rr"), estimate = c(a$ard, a$rr),
                    two_level_lo = c(a$ard_lo, a$rr_lo), two_level_hi = c(a$ard_hi, a$rr_hi),
                    scenarios_only_lo = c(b$ard_lo, b$rr_lo), scenarios_only_hi = c(b$ard_hi, b$rr_hi))
  out$two_level_width <- out$two_level_hi - out$two_level_lo
  out$scenarios_only_width <- out$scenarios_only_hi - out$scenarios_only_lo
  out$width_ratio <- out$two_level_width / out$scenarios_only_width
  out
}
