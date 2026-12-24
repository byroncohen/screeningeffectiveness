# Called by reproduce.sh (run from the repository root): every table and the R-drawn figures.
# Settings come from environment variables set by reproduce.sh: LAI_RUNS (simulation output),
# LAI_OUT (where tables and figures go) and QUICK (1 for the fast check).
# Load the model code (R/) and the analysis functions (analysis/R/), then run the analysis.
for (f in c(list.files("R", "\\.R$", full.names = TRUE), list.files("analysis/R", "\\.R$", full.names = TRUE))) source(f)
source("analysis/run_analysis.R")
invisible(run_analysis(base = Sys.getenv("LAI_RUNS", "output"), out = Sys.getenv("LAI_OUT", "analysis/output"),
                       quick = Sys.getenv("QUICK", "0") == "1"))
