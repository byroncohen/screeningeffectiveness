# MAIN RUN: 625 scenarios x 1,000 runs. Safe to stop and restart at any time: finished
# scenarios are kept and skipped. Results: output/main/scn_0001.rds ... scn_0625.rds
# Terminal (recommended; stops the Mac sleeping):
#   cd <code folder>; caffeinate -i Rscript scripts/run_main.R
# RStudio: set the working directory to the 'code' folder, then source("scripts/run_main.R")
# Step 3 of the simulation pipeline (after 01_calibrate.R and 02_designs.R).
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
# Load the model code, check R, and read the main design.
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
check_setup()
cores <- max(1L, parallel::detectCores() - 1L)      # leave one core free for the computer
design <- read.csv("output/designs/design_main.csv")
smoke <- identical(Sys.getenv("SMOKE"), "1")          # SMOKE=1: 2 scenarios x 4 runs, for testing only
out <- if (smoke) "output/smoke" else "output"
# Run every scenario of the main design 1,000 times (random lab-worker placement, 100 days).
run_block(if (smoke) design[1:2, ] else design, "main", out_dir = out, nsim = if (smoke) 4L else 1000L,
          cores = cores, networks = load_networks(), code_dir = "R")
n <- length(list.files(file.path(out, "main"), "^scn_\\d+\\.rds$"))
cat(sprintf("\nMAIN RUN: %d of 625 scenario files present.\n", n))
