# Synthetic scenario-level data with a known non-linear outbreak surface (shared by analysis tests)
synth <- function(n_scen = 400, n = 1000, seed = 1) {
  set.seed(seed); U <- matrix(runif(n_scen * 5), ncol = 5, dimnames = list(NULL, c("u_theta","u_tau","u_piL","u_asym","u_share")))
  eta <- -1 + 3 * U[, "u_tau"]^2 - 1.5 * U[, "u_theta"] * (1 - U[, "u_share"]) - 0.8 * U[, "u_piL"]
  p <- plogis(eta); data.frame(scenario_id = seq_len(n_scen), U, n = n, y50 = rbinom(n_scen, n, p), p_true = p)
}

# Common-random-numbers synthetic data: every scenario reuses the same run seeds, so run j's uniform draw V[j]
# and its network's shift are shared by all scenarios (as in the real design). Returns the scenario table and runs.
synth_crn <- function(n_scen = 150, n_runs = 400, n_net = 10, seed = 11) {
  s <- synth(n_scen, n = n_runs, seed = seed)
  set.seed(seed + 1); V <- runif(n_runs); net <- ((seq_len(n_runs) - 1) %% n_net) + 1; e <- rnorm(n_net, 0, 0.4)
  eta <- qlogis(s$p_true)
  o <- outer(eta, e[net], "+"); o <- plogis(o) > matrix(V, n_scen, n_runs, byrow = TRUE)
  runs <- data.frame(scenario_id = rep(s$scenario_id, times = n_runs), run = rep(seq_len(n_runs), each = n_scen),
                     network_id = rep(net, each = n_scen), cum_inf = as.vector(o) * 100)
  for (th in c(10, 20, 25, 50, 100)) s[[paste0("y", th)]] <- rowSums(o)
  list(sc = s, runs = runs)
}
