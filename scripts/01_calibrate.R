# Calibrate transmissibility (tau) to index-case R0 = 1.2-4 (no testing or isolation).
# Run from the repository root: Rscript scripts/01_calibrate.R
# Step 1 of the simulation pipeline (then 02_designs.R, run_main.R, run_cloud_blocks.R).
# Writes output/calibration/: r0_table.csv (Supplementary Table S1), r_gen13_table.csv and
# r0_corners.csv (Supplementary Table S2), and tau_range.rds, which 02_designs.R reads.

# Load the model code (every file in R/).
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
cores <- max(1L, parallel::detectCores())
nets <- build_networks()                                  # 10 networks, seeds 1001-1010
# Natural-history parameters for calibration. No testing or isolation parameters are needed,
# because r0_generations() has neither. delta = gamma = 1/5.65 is a presymptomatic share of 0.5.
base <- list(epsilonL = 0.19, delta = 1/5.65, gamma = 1/5.65, gammaIA = 1/11.3, psi = 1, zeta = 1,
             pA = 0.465)                                  # mid-range moderators (share 0.5)
t0 <- Sys.time()
# R0 for tau = 0.005, 0.010, ..., 0.150 (1,000 index cases each, generation 0 only), and the
# tau values that give R0 = 1.2 and R0 = 4 (the design's tau range).
cal <- calibrate_tau(nets, base, tau_grid = seq(0.005, 0.15, by = 0.005), n_index = 1000L,
                     cores = cores, gens = 0L)
stopifnot(all(is.finite(cal$tau_range)))
cat("tau_range for R0 1.2-4:", round(cal$tau_range, 4), "\n")
# Generation 1-3 reproduction numbers (descriptive: network amplification and depletion)
g13cal <- calibrate_tau(nets, base, tau_grid = c(0.01, 0.02, 0.03, 0.05, 0.075, 0.1), n_index = 300L,
                        cores = cores, gens = 3L)
g13 <- g13cal$table[, c("tau", "R_gen13", "n")]
gens <- g13cal$gen_table           # per-generation means behind the pooled value
# How R0 varies with the moderators (corners of pA x presymptomatic share) at mid-range tau
# (each corner sets pA and the share s to an end of its range; delta and gamma follow from s).
# calibrate_tau() needs a grid of at least two tau values, so a near-duplicate is added and only
# the second row (tau = mid) is kept.
mid <- mean(cal$tau_range)
corners <- expand.grid(pA = c(0.33, 0.60), share = c(0.1, 0.9))
corners$R_index <- apply(corners, 1, function(cn) {
  pp <- base; pp$pA <- cn[["pA"]]; pp$delta <- 1/(11.3*cn[["share"]]); pp$gamma <- 1/(11.3*(1 - cn[["share"]]))
  calibrate_tau(nets, pp, tau_grid = c(mid * 0.999, mid), n_index = 1000L, cores = cores, gens = 0L)$table$R_index[2]
})
corners$tau <- mid
# Save the results.
write.csv(cal$table, "output/calibration/r0_table.csv", row.names = FALSE)
write.csv(g13, "output/calibration/r_gen13_table.csv", row.names = FALSE)
write.csv(gens, "output/calibration/r_generations_table.csv", row.names = FALSE)
write.csv(corners, "output/calibration/r0_corners.csv", row.names = FALSE)
saveRDS(list(tau_range = cal$tau_range, target = c(1.2, 4), table = cal$table), "output/calibration/tau_range.rds")
print(cal$table); print(g13); print(corners)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
