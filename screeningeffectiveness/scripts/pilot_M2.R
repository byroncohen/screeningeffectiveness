# PILOT: run this first. 16 scenarios x 50 runs; prints the projected time for the main run.
# RStudio: Session > Set Working Directory > Choose Directory... -> the 'code' folder, then
#   source("scripts/pilot_M2.R")
# Terminal: cd <code folder>; Rscript scripts/pilot_M2.R
# Results go to output/pilot (deleted and remade each time); nothing else is changed.
# Find the 'code' folder (works with Rscript from that folder, or source() of this file from anywhere)
local({
  if (!file.exists("R/setup.R")) {
    of <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
    root <- if (!is.null(of)) normalizePath(file.path(dirname(of), "..")) else ""
    if (!file.exists(file.path(root, "R", "setup.R")))
      stop("Set the working directory to the 'code' folder (Session > Set Working Directory), then run again.")
    setwd(root)
  }
})
# Load the model code, check R, and read the main design and the networks.
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
check_setup()
cores <- max(1L, parallel::detectCores() - 1L)      # leave one core free for the computer
design <- read.csv("output/designs/design_main.csv")
nets <- load_networks()
unlink("output/pilot", recursive = TRUE)
# Time 16 scenarios x 50 runs = 800 runs.
t0 <- Sys.time()
run_block(design[1:16, ], "pilot", nsim = 50L, cores = cores, networks = nets, code_dir = "R")
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
res <- collect_block("output", "pilot")
stopifnot(nrow(res) == 16 * 50, all(res$cum_inf >= 1))
# Projected time for the main run: seconds per run x 625,000 runs.
hours <- el / (16 * 50) * 625000 / 3600
cat(sprintf("\nPILOT OK: %d runs in %.0f s on %d cores -> projected main run: %.1f hours\n", nrow(res), el, cores, hours))
cat(sprintf("Outbreak (>=50 infections) share in pilot: %.2f\n", mean(res$cum_inf >= 50)))
cat("R", as.character(getRversion()), "| Matrix", as.character(packageVersion("Matrix")), "| cores used", cores, "\n")
