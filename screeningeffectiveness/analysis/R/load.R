# Loading run outputs and per-scenario summaries.
#
# The analysis starts here: load_block() reads every scenario file of a block (one row per run)
# and checks it; scenario_summary() turns the runs into one row per scenario (outbreak counts);
# add_design() attaches each scenario's inputs. The metamodel is then fitted to those rows.

# Fingerprints of the model code (R/*.R) that the analysis accepts in a scenario file:
# - published_runs: what every scenario file of the paper's runs (Dec 2026) records, the md5 of the
#   raw R/*.R files, which code_fingerprint() hashed until Dec 11, 2026;
# - comment_free: what code_fingerprint() records now that it ignores comments. The code it covers
#   differs from the published runs' code only in code_fingerprint() itself, plus comments;
# - archetype_profiles: the code the archetype profile runs (Dec 2026) record. It differs from
#   comment_free only in make_profiles() and ARCHETYPES (R/design.R), which build the profile
#   scenarios and do not change how a scenario is simulated;
# - generation_table: the current code. It differs from archetype_profiles only in calibrate_tau()
#   and r0_generations() (R/r0.R), which return the per-generation reproduction numbers of
#   Supplementary Table S1. Neither is called by sim_lai(), so no scenario is simulated differently;
#   the pooled generation 1-3 values reproduce the published ones exactly.
MODEL_CODE_MD5 <- c(published_runs = "96061a35006377906e26688aeb41f0fd",
                    comment_free = "c1e235f1f1256849de493b7cd2bafe6c",
                    archetype_profiles = "100f537059bd84f54d8d6e092ea09d4a",
                    generation_table = "1dfd9ac5a22497d7a7db486d1ca5918e")

# All runs of one block, row-bound, with provenance checks.
# meta: named list of expected run_info fields (e.g. placement, t_max, overrides); every file must match.
# md5: the accepted code fingerprints; a file must carry one of them.
load_block <- function(base, block, n_expected, md5 = MODEL_CODE_MD5, ids = NULL, meta = NULL) {
  dir <- file.path(base, block)
  # Check 1: every expected scenario file is present (when ids is given).
  files <- list.files(dir, "^scn_\\d+\\.rds$", full.names = TRUE)
  have <- as.integer(sub("^scn_(\\d+)\\.rds$", "\\1", basename(files)))
  if (!is.null(ids)) {
    miss <- setdiff(ids, have)
    if (length(miss)) stop("block '", block, "': missing scenario files: ", paste(miss, collapse = ", "))
    files <- files[have %in% ids]
  }
  x <- lapply(files, readRDS)
  # Check 2: each file holds the scenario its name says. Check 3: each has n_expected runs.
  fid <- as.integer(sub("^scn_(\\d+)\\.rds$", "\\1", basename(files)))
  bad_id <- basename(files)[!mapply(function(d, i) all(d$scenario_id == i), x, fid)]
  if (length(bad_id)) stop("block '", block, "': scenario_id differs from the file name in ", paste(head(bad_id, 5), collapse = ", "))
  bad_n <- basename(files)[vapply(x, nrow, 1L) != n_expected]
  if (length(bad_n)) stop("block '", block, "': run count differs from ", n_expected, " in ", paste(head(bad_n, 5), collapse = ", "))
  # Check 4: each file was made by an accepted version of the model code (MODEL_CODE_MD5).
  fp <- vapply(x, function(d) { m <- attr(d, "run_info")$code_md5; if (is.null(m)) NA_character_ else m }, "")
  bad_fp <- basename(files)[is.na(fp) | !fp %in% md5]
  if (length(bad_fp)) stop("block '", block, "': code fingerprint differs from ", paste(md5, collapse = " or "),
                           " in ", paste(head(bad_fp, 5), collapse = ", "))
  # Check 5: each file's run settings (placement, t_max, overrides, ...) are the expected ones.
  for (k in names(meta)) {
    bad <- basename(files)[!vapply(x, function(d) isTRUE(all.equal(attr(d, "run_info")[[k]], meta[[k]])), TRUE)]
    if (length(bad)) stop("block '", block, "': run_info$", k, " differs from the expected value in ", paste(head(bad, 5), collapse = ", "))
  }
  # Stack the files into one data frame (one row per run), dropping the run_info records.
  out <- do.call(rbind, lapply(x, function(d) { attr(d, "run_info") <- NULL; d }))
  rownames(out) <- NULL
  out
}

# One row per scenario: outbreak counts at each threshold and simple shares.
#   n          runs                     y10 ... y100  runs with >= 10 ... >= 100 infections
#   p50, se50  outbreak probability (>= 50 infections) and its binomial standard error
#   p_secondary, p_community, p_escalated  share of runs with any onward infection, any community
#              infection, and escalation to daily lab testing
scenario_summary <- function(runs, thresholds = c(10, 20, 25, 50, 100)) {
  sp <- split(runs, runs$scenario_id)
  out <- do.call(rbind, lapply(sp, function(d) {
    r <- data.frame(scenario_id = d$scenario_id[1], n = nrow(d))
    for (th in thresholds) r[[paste0("y", th)]] <- sum(d$cum_inf >= th)
    r$mean_cum_inf <- mean(d$cum_inf)
    r$p_secondary <- mean(d$any_secondary)
    r$p_community <- mean(d$any_community)
    r$p_escalated <- mean(!is.na(d$escalation_day))
    r
  }))
  out$p50 <- out$y50 / out$n
  out$se50 <- sqrt(out$p50 * (1 - out$p50) / out$n)
  rownames(out) <- NULL
  out
}

# Index-case R0 as a function of tau (isotonic fit of the calibration table, then monotone spline).
# (Same smoothing as calibrate_tau() in R/r0.R; used to report each scenario's R0.)
make_R0_of_tau <- function(r0_table) {
  yf <- stats::isoreg(r0_table$tau, r0_table$R_index)$yf
  stats::splinefun(r0_table$tau, yf, method = "monoH.FC")
}

# Join scenario summaries to the design; add R0 and keep natural-unit columns.
# The result has the outbreak counts, the inputs in natural units (thetaL, tau, piL, pA,
# InfTime_share_PS, freq_per_week, R0) and on the unit scale (u_*), one row per scenario.
add_design <- function(sc, design, R0_of_tau) {
  keep <- c("scenario_id", "thetaL", "tau", "piL", "pA", "InfTime_share_PS", "freq_per_week",
            grep("^u_", names(design), value = TRUE))
  out <- merge(sc, design[, intersect(keep, names(design))], by = "scenario_id", sort = TRUE)
  out$R0 <- R0_of_tau(out$tau)
  out
}
