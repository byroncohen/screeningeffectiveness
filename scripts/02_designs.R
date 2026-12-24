# Build the scenario designs from the original LHS unit draws and the calibrated tau range.
# Run from the repository root: Rscript scripts/02_designs.R
# Step 2 of the simulation pipeline. Writes output/designs/:
#   design_main.csv   625 scenarios (main block)
#   design_sub125.csv 125 of them, spread over the input space (sensitivity blocks)
#   profiles.csv      36 representative-profile scenarios (9 profiles x 4 testing frequencies)

# Load the model code, the calibration (from 01_calibrate.R) and the original design's values.
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
cal <- readRDS("output/calibration/tau_range.rds")
pt <- read.csv("tests/oracle/par_tab_original.csv")
d_main <- make_design(pt, tau_range = cal$tau_range)
d_sub <- subsample_design(d_main, n = 125L, seed = 2026L)
# tau for a given R0: invert the calibration curve (index-case R0)
# (the same smoothing as in calibrate_tau(): isotonic fit, then a monotone spline)
Rfit <- stats::isoreg(cal$table$tau, cal$table$R_index)$yf
fR <- stats::splinefun(cal$table$tau, Rfit, method = "monoH.FC")
tau_for_R0 <- function(R) stats::uniroot(function(x) fR(x) - R, range(cal$table$tau))$root
prof <- make_profiles(d_main, tau_for_R0)
# Save the three designs and print a check.
dir.create("output/designs", recursive = TRUE, showWarnings = FALSE)
write.csv(d_main, "output/designs/design_main.csv", row.names = FALSE)
write.csv(d_sub, "output/designs/design_sub125.csv", row.names = FALSE)
write.csv(prof, "output/designs/profiles.csv", row.names = FALSE)
cat("rows:", nrow(d_main), nrow(d_sub), nrow(prof), "\n")
cat("tau range main:", round(range(d_main$tau), 4), " pA range:", round(range(d_main$pA), 3), "\n")
cat("profile tau by R0:\n"); print(unique(prof[, c("R0", "tau")]))
