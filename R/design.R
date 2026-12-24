# Scenario designs: the 625-point Latin hypercube (same unit draws as the original par_tab.csv,
# remapped to the revised ranges), a space-filling 125-point subsample for sensitivity blocks,
# and representative profiles for direct simulation.
#
# A design is a data frame with one row per scenario: scenario_id, the five varied inputs
# (thetaL, tau, piL, pA, InfTime_share_PS), every fixed parameter, and the unit-scale
# coordinates u_* (each in [0, 1]) that the analysis uses as metamodel inputs.

# Parameters that are the same in every scenario (Table 1). See the PARAMETER KEY in R/model.R.
FIXED <- list(sigma = 0.75, isolationdelay = 1, epsilonL = 0.19, chiG = 0.01, piG = 0.02,
              iota = 0.2, psi = 1, zeta = 1, mu = 0.15, nu = 0.48, gammaIA = 1/11.3,
              thetaG = 0, omegaG = 0,
              epsilonIS = 0.19, gammaIS = 0.1, epsilonIA = NA_real_)   # last three: legacy-only
X_INF <- 11.3   # total infectious time (days), presymptomatic + symptomatic

# Inverse of the original LHS transforms (Paper3_Main_Script_Generator.R)
# The original design (randomLHS, seed 1234) mapped unit draws u to parameter values, e.g.
# tau = 0.005 + 0.01 u. Inverting those maps recovers the original u for each scenario, so the
# revised design reuses exactly the same Latin hypercube points.
recover_unit <- function(par_tab) {
  data.frame(u_theta = par_tab$thetaL / (4/7),
             u_tau   = (par_tab$tau - 0.005) / 0.01,
             u_piL   = (par_tab$piL - 0.2) / 0.4,
             u_asym  = (par_tab$epsilonIA - 0.095) / 0.19,
             u_share = (par_tab$InfTime_share_PS - 0.1) / 0.8)
}

# Add delta/gamma from the presymptomatic share and the fixed parameters; check probabilities.
# delta = 1/(11.3 s) and gamma = 1/(11.3 (1 - s)), where s = InfTime_share_PS, so the mean
# presymptomatic plus symptomatic time is always 11.3 days (Methods, "Natural history").
complete_params <- function(d) {
  for (nm in names(FIXED)) d[[nm]] <- FIXED[[nm]]
  d$delta <- 1 / (X_INF * d$InfTime_share_PS)
  d$gamma <- 1 / (X_INF * (1 - d$InfTime_share_PS))
  d$freq_per_week <- 7 * d$thetaL
  # Every daily probability must lie in [0, 1]. The isolation probabilities (equation 2) are
  # checked at thetaL = 1, the highest testing probability (daily testing after escalation),
  # for the exposed (mu), presymptomatic (nu), asymptomatic (0.8) and symptomatic (1) stages.
  probs <- with(d, cbind(delta, gamma, gammaIA, epsilonL, piL, piG, pA, thetaL,
                         1/(1/(1 * sigma * mu) + isolationdelay), 1/(1/(1 * sigma * nu) + isolationdelay),
                         1/(1/(1 * sigma * 0.8) + isolationdelay), 1/(1/(1 * sigma) + isolationdelay)))
  bad <- which(apply(probs, 1, function(r) any(r > 1 | r < 0)))
  if (length(bad)) stop("make_design: daily probabilities > 1 (or < 0) in row(s) ",
                        paste(head(bad, 10), collapse = ", "))
  d
}

# The main design: the original 625 Latin hypercube points mapped to the revised ranges
# (Methods, "Scenario design"):
#   thetaL  0 to 4/7 (0-4 tests per week)       tau  tau_range (calibrated so R0 = 1.2-4)
#   piL     0.2 to 0.6                          pA   0.33 to 0.60
#   InfTime_share_PS (s)  0.1 to 0.9
# par_tab: the original par_tab.csv; tau_range: from calibrate_tau() (R/r0.R).
make_design <- function(par_tab, tau_range, pA_range = c(0.33, 0.60)) {
  u <- recover_unit(par_tab)
  d <- data.frame(scenario_id = seq_len(nrow(par_tab)),
                  thetaL = (4/7) * u$u_theta,
                  tau = tau_range[1] + diff(tau_range) * u$u_tau,
                  piL = 0.2 + 0.4 * u$u_piL,
                  pA = pA_range[1] + diff(pA_range) * u$u_asym,
                  InfTime_share_PS = 0.1 + 0.8 * u$u_share)
  cbind(complete_params(d), u)
}

# Greedy maximin subsample on the unit-cube coordinates, from a seeded random start.
# Picks n scenarios that spread out over the five-dimensional input space: start from one random
# scenario, then repeatedly add the scenario farthest from all those already picked. Used for the
# 125-scenario sensitivity blocks.
subsample_design <- function(design, n = 125L, seed = 2026L) {
  U <- as.matrix(design[, grep("^u_", names(design))])
  set.seed(seed)
  sel <- sample(nrow(U), 1)
  dmin <- sqrt(colSums((t(U) - U[sel, ])^2))        # distance from each scenario to the nearest picked one
  while (length(sel) < n) {
    nxt <- which.max(dmin)
    sel <- c(sel, nxt)
    dmin <- pmin(dmin, sqrt(colSums((t(U) - U[nxt, ])^2)))
  }
  out <- design[sort(sel), ]
  rownames(out) <- NULL
  out
}

# Pathogen archetypes for the representative profiles (Methods, "Representative profiles").
# Each archetype sets the presymptomatic share, the asymptomatic share and the self-isolation rate to
# percentiles of their design ranges (0.1 = 10th, 0.5 = 50th, 0.9 = 90th), moving together as symptom
# severity would move them:
#   Mild:         mostly presymptomatic and often asymptomatic spread, slow self-isolation
#   Intermediate: every input at its median
#   Severe:       little presymptomatic or asymptomatic spread, fast self-isolation
ARCHETYPES <- data.frame(archetype = c("Mild", "Intermediate", "Severe"),
                         q_share = c(0.9, 0.5, 0.1), q_asym = c(0.9, 0.5, 0.1), q_piL = c(0.1, 0.5, 0.9))

# Representative profiles: R0 level x archetype x testing frequency (per week).
# 3 R0 values x 3 archetypes = 9 profiles, each at 0, 1, 2 and 4 tests per week = 36 scenarios.
# tau_for_R0: function giving the tau that produces a target R0 (inverse of the calibration).
make_profiles <- function(design, tau_for_R0, R0 = c(1.5, 2.5, 3.5), archetypes = ARCHETYPES,
                          freq = c(0, 1, 2, 4), pA_range = c(0.33, 0.60)) {
  g <- expand.grid(freq_per_week = freq, k = seq_len(nrow(archetypes)), R0 = R0)
  a <- archetypes[g$k, ]                                  # the archetype of each scenario
  d <- data.frame(scenario_id = seq_len(nrow(g)), R0 = g$R0, archetype = a$archetype,
                  thetaL = g$freq_per_week / 7,
                  tau = vapply(g$R0, tau_for_R0, numeric(1)),
                  piL = 0.2 + 0.4 * a$q_piL,
                  pA = pA_range[1] + diff(pA_range) * a$q_asym,
                  InfTime_share_PS = 0.1 + 0.8 * a$q_share)
  # profile_id numbers the 9 (R0, archetype) combinations; the 4 testing frequencies share an id.
  key <- paste(d$R0, d$archetype)
  d$profile_id <- as.integer(factor(key, levels = unique(key)))
  complete_params(d)
}
