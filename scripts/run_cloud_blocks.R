# Sensitivity, horizon and profile blocks (run after the main run, on the Mac). Resumable.
# SMOKE=1 runs 2 scenarios x 4 runs per block into output/smoke for a quick check.
# Each block reruns the 125 subsample scenarios (200 runs each) with ONE assumption changed
# (Methods, "Sensitivity analyses"), except "profiles", which runs the 36 archetype profile
# scenarios 5,000 times each (Methods, "Representative profiles"). Run j of every block uses seed j, so a
# sensitivity run can be paired with main run j of the same scenario.

# Load the model code, the designs and the networks.
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
smoke <- identical(Sys.getenv("SMOKE"), "1")
cores <- max(1L, parallel::detectCores())
sub <- read.csv("output/designs/design_sub125.csv"); prof <- read.csv("output/designs/profiles.csv")
nets <- load_networks()
out <- if (smoke) "output/smoke" else "output"
# One entry per block: its name (= output folder), design, runs per scenario, and what changes.
blocks <- list(
  list(name = "hub",        design = sub,  nsim = 200L,  placement = "hub"),              # lab workers on nodes 1-20
  list(name = "sig060",     design = sub,  nsim = 200L,  overrides = list(sigma = 0.60)), # peak sensitivity 60%
  list(name = "sig090",     design = sub,  nsim = 200L,  overrides = list(sigma = 0.90)), # peak sensitivity 90%
  list(name = "delay0",     design = sub,  nsim = 200L,  overrides = list(isolationdelay = 0)),
  list(name = "delay2",     design = sub,  nsim = 200L,  overrides = list(isolationdelay = 2)),
  list(name = "iota0",      design = sub,  nsim = 200L,  overrides = list(iota = 0)),     # isolation stops all transmission
  list(name = "iota050",    design = sub,  nsim = 200L,  overrides = list(iota = 0.5)),
  list(name = "horizon200", design = sub,  nsim = 200L,  t_max = 200L),                    # 200 days instead of 100
  list(name = "profiles",   design = prof, nsim = 5000L))                                # 3 archetypes x 3 R0 x 4 frequencies
# Run each block; settings not given above take their defaults (random placement, 100 days,
# no overrides). A block already complete is skipped; a half-finished one resumes.
for (b in blocks) {
  d <- if (smoke) b$design[1:2, ] else b$design
  run_block(d, b$name, out_dir = out, nsim = if (smoke) 4L else b$nsim,
            placement = if (is.null(b$placement)) "random" else b$placement,
            t_max = if (is.null(b$t_max)) 100L else b$t_max,
            overrides = if (is.null(b$overrides)) list() else b$overrides,
            cores = cores, networks = nets, code_dir = "R")
}
cat("ALL CLOUD BLOCKS DONE\n")
