# Base parameter list for tests: fixed values from the plan's Global Constraints,
# mid-range moderators, plus legacy-only fields.
p_base <- function() list(
  tau = 0.02, epsilonL = 0.19, thetaL = 1/7, delta = 1/5.65, gamma = 1/5.65, piL = 0.4,
  thetaG = 0, omegaG = 0, chiG = 0.01, piG = 0.02, epsilonIS = 0.19, gammaIS = 0.1,
  epsilonIA = 0.19, gammaIA = 1/11.3, iota = 0.2, psi = 1, zeta = 1, sigma = 0.75,
  mu = 0.15, nu = 0.48, isolationdelay = 1, pA = 0.465, InfTime_share_PS = 0.5)
