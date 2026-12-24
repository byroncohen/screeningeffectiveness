# Paper 3 analysis orchestrator: loads every simulation block, fits the metamodels, computes Sobol indices,
# testing effects, profile tables and robustness checks, and writes tables, figures, results.rds and log.txt.
# Script form (from the repo root): Rscript analysis/run_analysis.R
# (analysis/reproduce.R calls run_analysis() with the run folder and output folder.)
#
# Order of work: load the main runs -> one row per scenario -> fit the GAM and the old logistic
# model, cross-validate -> Sobol indices -> testing effects -> profiles -> sensitivity blocks ->
# outcome thresholds -> three-way interactions -> network variation, Monte Carlo error -> figures.
# Every table is written to <out>/tables, every figure to <out>/figures.

# Plain-language description of each sensitivity block (used in block_compare.csv and Figure S4).

BLOCK_LABEL <- c(hub = "Lab workers at network hubs (main: random)",
                 sig060 = "Peak test sensitivity 60% (main: 75%)",
                 sig090 = "Peak test sensitivity 90% (main: 75%)",
                 delay0 = "Isolation delay 0 days (main: 1)",
                 delay2 = "Isolation delay 2 days (main: 1)",
                 iota0 = "Isolated cases not infectious (main: 20%)",
                 iota050 = "Isolated cases 50% as infectious (main: 20%)")

# Expected run_info for each block (load_block stops on any mismatch).
META_MAIN <- list(placement = "random", t_max = 100, overrides = list())
BLOCK_META <- list(hub = list(placement = "hub", t_max = 100, overrides = list()),
                   sig060 = modifyList(META_MAIN, list(overrides = list(sigma = 0.60))),
                   sig090 = modifyList(META_MAIN, list(overrides = list(sigma = 0.90))),
                   delay0 = modifyList(META_MAIN, list(overrides = list(isolationdelay = 0))),
                   delay2 = modifyList(META_MAIN, list(overrides = list(isolationdelay = 2))),
                   iota0 = modifyList(META_MAIN, list(overrides = list(iota = 0))),
                   iota050 = modifyList(META_MAIN, list(overrides = list(iota = 0.5))),
                   horizon200 = list(placement = "random", t_max = 200, overrides = list()))

# Find the repository root: the nearest folder at or above `start` holding output/designs/design_main.csv.
find_repo <- function(start = getwd()) {
  d <- normalizePath(start)
  while (!file.exists(file.path(d, "output", "designs", "design_main.csv"))) {
    p <- dirname(d); if (p == d) stop("repo root not found above ", start); d <- p
  }
  d
}

#   base    folder holding the simulation output blocks (output/main, output/hub, ...)
#   out     folder for tables, figures, results.rds and log.txt
#   B       bootstrap replicates (200); N_boot, N_point: Sobol base samples (see sobol.R)
#   quick   TRUE for a fast check: 120 main scenarios, B = 3 and small Sobol samples
#   cores   parallel processes for the bootstraps
run_analysis <- function(base = "/home/claude/runs/output", out = "analysis/output", B = 200L, N_boot = 10000L,
                         N_point = 50000L, quick = FALSE, cores = 2L, repo = find_repo()) {
  t0 <- Sys.time()
  # Output folders, a log file, and helpers: say() writes a timed line to the log and the console;
  # wcsv() writes a table to <out>/tables.
  tab <- file.path(out, "tables"); figd <- file.path(out, "figures")
  dir.create(tab, recursive = TRUE, showWarnings = FALSE); dir.create(figd, recursive = TRUE, showWarnings = FALSE)
  logf <- file.path(out, "log.txt"); cat("", file = logf)
  say <- function(...) {
    msg <- sprintf("[%7.1f s] %s", as.numeric(difftime(Sys.time(), t0, units = "secs")), paste0(...))
    cat(msg, "\n", sep = "", file = logf, append = TRUE); message(msg)
  }
  wcsv <- function(x, name) utils::write.csv(x, file.path(tab, name), row.names = FALSE)
  if (quick) { B <- 3L; N_boot <- 2000L; N_point <- 2000L }
  say(R.version.string, "; mgcv ", as.character(utils::packageVersion("mgcv")), "; quick = ", quick,
      "; B = ", B, "; N_boot = ", N_boot, "; N_point = ", N_point, "; cores = ", cores)

  # --- inputs ---
  # Designs, calibration table and tau range made by scripts/01_calibrate.R and 02_designs.R.
  rd <- function(...) utils::read.csv(file.path(repo, "output", ...))
  des <- rd("designs", "design_main.csv"); sub <- rd("designs", "design_sub125.csv"); prof <- rd("designs", "profiles.csv")
  r0_table <- rd("calibration", "r0_table.csv"); rg13 <- rd("calibration", "r_gen13_table.csv")
  tau_range <- readRDS(file.path(repo, "output", "calibration", "tau_range.rds"))$tau_range
  R0f <- make_R0_of_tau(r0_table)

  # Main runs: every scenario (or the first 120 in quick mode), plus the 125 subsample scenarios,
  # which the sensitivity comparisons need. Then one row per scenario with its inputs, and the
  # outbreak matrices for the two-level bootstrap.
  main_ids <- if (quick) des$scenario_id[1:120] else des$scenario_id
  runs_main <- load_block(base, "main", 1000, ids = sort(union(main_ids, sub$scenario_id)), meta = META_MAIN)
  sc_all <- add_design(scenario_summary(runs_main), des, R0f)
  sc_main <- sc_all[sc_all$scenario_id %in% main_ids, ]
  rm <- run_matrices(runs_main, sc_main)  # two-level bootstrap: resample networks and runs as well as scenarios
  say("main: ", nrow(sc_main), " scenarios, ", sum(sc_main$n), " runs; mean p50 = ", sprintf("%.7f", mean(sc_main$p50)))
  wcsv(sc_main, "scenario_summary_main.csv")
  wcsv(sc_main[, c("scenario_id", "tau", "R0")], "r0_by_scenario.csv")

  # --- metamodel and cross-validation ---
  # The GAM (main metamodel) and the submitted paper's logistic model, each with 10-fold
  # cross-validation (Supplementary Table S10) and the GAM's deviance explained.
  m_gam <- fit_gam(sc_main); m_log <- fit_logit(sc_main)
  cv_g <- cv_metamodel(sc_main, fit_gam); cv_l <- cv_metamodel(sc_main, fit_logit)
  met <- function(m) as.data.frame(as.list(m))
  cv <- rbind(cbind(model = "gam", met(cv_g$metrics), dev_expl = summary(m_gam)$dev.expl),
              cbind(model = "logit", met(cv_l$metrics), dev_expl = 1 - m_log$deviance / m_log$null.deviance))
  wcsv(cv, "cv_metrics.csv")
  say("CV RMSE: gam ", sprintf("%.4f", cv$rmse[1]), ", logit ", sprintf("%.4f", cv$rmse[2]),
      "; GAM deviance explained ", sprintf("%.4f", cv$dev_expl[1]))

  # --- Sobol indices ---
  # For outbreak risk (5 inputs) and the testing effect on the ARD and log-RR scales (4 inputs);
  # Supplementary Table S5 and Figure 4.
  sob <- list()
  for (w in c("outbreak", "ard", "logrr")) {
    s <- sobol_boot(sc_main, which = w, B = B, N_boot = N_boot, N_point = N_point, cores = cores, rm = rm)
    sob[[w]] <- s
    wcsv(cbind(merge(s$point, s$ci, by = "param"), n_failed = s$n_failed), paste0("sobol_", w, ".csv"))
    say("Sobol ", w, ": n_failed = ", s$n_failed, " of ", B)
  }

  # --- testing effects and marginal curves ---
  # Risk, ARD and RR at 0/1/2/4 tests per week with each moderator at its 10th/50th/90th
  # percentile (Supplementary Table S6), and the curves for Figure 3.
  te <- testing_effects(sc_main, B = B, cores = cores, rm = rm)
  wcsv(te, "testing_effects.csv"); say("testing effects: n_failed = ", te$n_failed[1], " of ", B)
  # The same effect at every input's midpoint with scenarios resampled alone, to show how much the
  # shared Monte Carlo error widens the intervals (Methods, "Statistical analysis").
  mid <- mod_grid(0.5)[1, ]
  te_scen <- testing_effects(sc_main, grid = mid, freq = c(0, 4), B = B, cores = cores)
  bcmp <- bootstrap_comparison(te[te$moderator == mid$moderator & te$q == mid$q & te$freq %in% c(0, 4), ], te_scen)
  wcsv(bcmp, "bootstrap_comparison.csv")
  say("interval width, two-level / scenarios only: ARD ", sprintf("%.1f", bcmp$width_ratio[1]), ", RR ", sprintf("%.1f", bcmp$width_ratio[2]))
  curves <- do.call(rbind, lapply(c("u_tau", "u_piL", "u_asym", "u_share"), function(v) marginal_curves(m_gam, v)))

  # --- profiles ---
  # Direct-simulation risks for the nine profiles, three archetypes at three R0 values, 5,000 runs
  # each (Table 2, Figure 2); the mild-versus-severe contrast in the benefit of testing; the
  # metamodel checked against the profiles; and Supplementary Tables S3, S4 and the degree columns of S9.
  runs_prof <- load_block(base, "profiles", 5000, ids = prof$scenario_id, meta = META_MAIN)
  sc_prof <- scenario_summary(runs_prof)
  ptab <- profile_table(sc_prof, prof); wcsv(ptab, "profile_table.csv")
  ac <- archetype_contrast(runs_prof, prof, B = if (quick) 50L else 2000L); wcsv(ac, "archetype_contrast.csv")
  mvp <- metamodel_vs_profiles(m_gam, sc_prof, prof, tau_range); wcsv(mvp, "metamodel_vs_profiles.csv")
  say("profiles: ", nrow(sc_prof), " scenarios; metamodel vs simulation max |diff| = ", sprintf("%.4f", max(abs(mvp$diff))))
  so <- secondary_outcomes(runs_prof, prof); wcsv(so, "secondary_outcomes_profiles.csv")    # Supplementary Table S4
  it <- isolation_timing(); wcsv(it, "isolation_timing.csv")                                # Supplementary Table S3
  nd <- network_degrees(readRDS(file.path(repo, "output", "networks", "networks.rds")))
  wcsv(nd, "network_degrees.csv")                                                           # Supplementary Table S9 degrees
  say("secondary outcomes, isolation timing and network degrees written")

  # --- sensitivity blocks and horizon ---
  # Each block reuses the seeds of main runs 1-200, so it is compared with exactly those main runs.
  block_pair <- function(b) {
    rb <- load_block(base, b, 200, ids = sub$scenario_id, meta = BLOCK_META[[b]])
    mm <- matched_main(runs_main, rb, check_pairing = b != "hub")
    list(main = add_design(scenario_summary(mm), des, R0f), block = add_design(scenario_summary(rb), sub, R0f))
  }
  bc <- do.call(rbind, lapply(names(BLOCK_LABEL), function(b) { bp <- block_pair(b); block_compare(bp$main, bp$block, b) }))
  bc$description <- unname(BLOCK_LABEL[bc$block]); wcsv(bc, "block_compare.csv")
  hp <- block_pair("horizon200"); hz <- horizon_compare(hp$main, hp$block); wcsv(hz, "horizon_compare.csv")
  say("blocks compared: ", nrow(bc), "; horizon p50 day 100 / 200 = ", sprintf("%.4f / %.4f", hz$p50_day100, hz$p50_day200))

  # --- outcome thresholds ---
  # Testing effect with outbreaks defined as >= 10, 20, 25, 50 or 100 infections (Supplementary Table S8).
  th <- threshold_effects(sc_main, B = B, cores = cores, rm = rm); wcsv(th, "threshold_effects.csv")
  say("threshold effects: n_failed = ", paste(th$n_failed, collapse = ", "), " of ", B)

  # --- three-way interactions (submitted paper's claims on self-isolation) ---
  # Supplementary Table S7.
  ix <- interaction_check(sc_main, B = B, cores = cores, rm = rm)
  wcsv(ix$tests, "interaction_tests.csv"); wcsv(ix$cells, "interaction_cells.csv"); wcsv(ix$contrasts, "interaction_contrasts.csv")
  say("interaction checks: n_failed = ", paste(unique(ix$contrasts$n_failed), collapse = ", "), " of ", B)

  # --- network variation and Monte Carlo error ---
  # Network odds ratios and likelihood-ratio test (Supplementary Table S9); standard errors; and
  # running estimates for the scenarios whose outbreak probability is nearest 0.1, 0.5 and 0.9.
  nv <- network_variation(runs_main[runs_main$scenario_id %in% main_ids, ])
  wcsv(cbind(nv$or, lr_stat = nv$lr_stat, df = nv$df, p_value = nv$p_value, share_var = nv$share_var), "network_or.csv")
  say("network LR = ", sprintf("%.1f", nv$lr_stat), " on ", nv$df, " df; share of logit variance = ", sprintf("%.4f", nv$share_var))
  mcse <- mc_se_summary(sc_main); wcsv(mcse, "mc_se.csv")
  mc_ids <- sc_main$scenario_id[vapply(c(0.1, 0.5, 0.9), function(p) which.min(abs(sc_main$p50 - p)), 1L)]
  mc <- mc_convergence(runs_main, mc_ids)
# Final-size distribution on equal-width log bins, for Supplementary Figure S5: the outcome is
# bimodal, which is why the outbreak threshold barely matters (Supplementary Table S8).
fs_breaks <- 10^seq(0, 3, length.out = 16)
fsd <- final_size_dist(runs_main, breaks = c(utils::head(fs_breaks, -1), Inf))
wcsv(fsd, "final_size_dist.csv")

  # --- figures ---
  # Figures 2-4 and Supplementary Figures S1-S5 (Figure 1, the model diagram, is drawn by
  # analysis/fig_model.py).
  fig_marginal(curves, file.path(figd, "fig_marginal.png"), R0_of_tau = R0f, tau_range = tau_range)
  fig_sobol(sob$outbreak, sob$ard, sob$logrr, file.path(figd, "fig_sobol.png"))
  fig_profiles(ptab, file.path(figd, "fig_profiles.png"))
  cb_g <- calibration_bins(cv_g$pred); cb_l <- calibration_bins(cv_l$pred)
  fig_calibration(cb_g, cb_l, file.path(figd, "fig_calibration.png"))
  fig_sensitivity(transform(bc, block = description), file.path(figd, "fig_sensitivity.png"))
  fig_r0(r0_table, rg13, file.path(figd, "fig_r0.png"))
  fig_convergence(mc, file.path(figd, "fig_convergence.png"))
fig_final_size(fsd, file.path(figd, "fig_final_size.png"))
  say("figures written")

  # Keep every result object in one file, for checks and for the results memo.
  res <- list(sc_main = sc_main, cv = cv, cv_pred = list(gam = cv_g$pred, logit = cv_l$pred), sobol = sob,
              testing_effects = te, bootstrap_comparison = bcmp, curves = curves, profiles = ptab, archetype_contrast = ac, metamodel_vs_profiles = mvp,
              block_compare = bc, horizon = hz, thresholds = th, interactions = ix, network = nv, mc_se = mcse, mc = mc,
              calibration_bins = list(gam = cb_g, logit = cb_l), tau_range = tau_range,
              settings = list(B = B, N_boot = N_boot, N_point = N_point, quick = quick, cores = cores))
  saveRDS(res, file.path(out, "results.rds"))
  say("done")
  invisible(res)
}

# When run as a script (not sourced), load all code and run with the default settings.
if (sys.nframe() == 0L) {
  for (f in c(list.files("R", "\\.R$", full.names = TRUE), list.files("analysis/R", "\\.R$", full.names = TRUE))) source(f)
  run_analysis()
}
