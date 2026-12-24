# Scenario-level metamodels of outbreak probability, and their cross-validation.
#
# WHAT A METAMODEL IS. The simulation gives, for each of the 625 scenarios, an outbreak count
# Y out of n = 1,000 runs. A metamodel is a smooth statistical model of how the outbreak
# probability depends on the five inputs, fitted to those 625 counts. It lets the analysis
# predict the probability at any input values (e.g. one moderator at its 10th percentile, the
# others at their midpoints) and compute Sobol indices, without running more simulations.
#
# Inputs are on the unit scale, u in [0, 1] (the Latin hypercube coordinates from R/design.R):
#   u_theta  testing frequency: 0 = 0 tests/week, 1 = 4 tests/week (so f tests/week is u = f/4)
#   u_tau    transmissibility (R0 1.2 to 4)        u_piL    self-isolation probability
#   u_asym   asymptomatic share                    u_share  presymptomatic share of infectious time

# The GAM (generalized additive model) of Methods, "Statistical analysis":
#   cbind(Y, n - Y) ~ ...   grouped binomial response: Y outbreaks and n - Y non-outbreaks per
#                           scenario; the model is for logit(outbreak probability).
#   s(x, k = 5)             a smooth curve in input x (a penalized spline with 5 basis functions),
#                           one for each of the five inputs: the main effects.
#   ti(u_theta, x, k = 4)   a smooth surface for the interaction between testing frequency and
#                           input x, on top of the two main effects ("ti" = tensor interaction,
#                           4 basis functions per input). These terms let the effect of testing
#                           differ by transmissibility and by each moderator.
GAM_FORMULA <- cbind(Y, n - Y) ~ s(u_theta, k = 5) + s(u_tau, k = 5) + s(u_piL, k = 5) + s(u_asym, k = 5) +
  s(u_share, k = 5) + ti(u_theta, u_tau, k = 4) + ti(u_theta, u_piL, k = 4) + ti(u_theta, u_asym, k = 4) +
  ti(u_theta, u_share, k = 4)

# GAM on the unit-cube LHS coordinates; y names the outbreak-count column.
# (y50 = runs with 50 or more infections; y10, y20, y25, y100 for the other thresholds.)
# family = quasibinomial: binomial mean, with variance phi * n * p * (1 - p), where the
#   dispersion phi is estimated from the data rather than fixed at 1, so extra variation between
#   scenarios widens the standard errors instead of being ignored.
# method = "REML": how wiggly each smooth may be is chosen by restricted maximum likelihood.
fit_gam <- function(sc, y = "y50") {
  d <- sc; d$Y <- d[[y]]
  mgcv::gam(GAM_FORMULA, family = stats::quasibinomial, method = "REML", data = d)
}

# Linear-logit metamodel in the style of the submitted paper (moderator x frequency interactions).
# logit(p) = straight-line effects of the five inputs + each moderator x testing frequency.
# Fitted only to compare its cross-validated accuracy with the GAM's.
fit_logit <- function(sc, y = "y50") {
  d <- sc; d$Y <- d[[y]]
  stats::glm(cbind(Y, n - Y) ~ (u_tau + u_piL + u_asym + u_share) * u_theta, family = stats::quasibinomial, data = d)
}

# Predicted outbreak probability (not log-odds) at the input values in newdata.
predict_p <- function(model, newdata) as.numeric(stats::predict(model, newdata = newdata, type = "response"))

# k-fold cross-validation over scenarios: split the scenarios at random into k groups ("folds");
# for each fold, fit the model to the other k - 1 folds and predict the left-out scenarios.
# Every scenario is thus predicted by a model that never saw it. Compares predicted and
# simulated (observed) outbreak probabilities:
#   rmse  root mean squared error        mae      mean absolute error
#   brier_n mean squared error weighted by runs per scenario   max_abs  largest absolute error
cv_metamodel <- function(sc, fitter, k = 10L, y = "y50", seed = 20261205) {
  set.seed(seed)
  fold <- sample(rep(seq_len(k), length.out = nrow(sc)))   # fold number of each scenario
  p_pred <- numeric(nrow(sc))
  for (f in seq_len(k)) {
    m <- fitter(sc[fold != f, ], y = y)
    p_pred[fold == f] <- predict_p(m, sc[fold == f, ])
  }
  p_obs <- sc[[y]] / sc$n
  e <- p_obs - p_pred
  list(metrics = data.frame(rmse = sqrt(mean(e^2)), mae = mean(abs(e)),
                            brier_n = stats::weighted.mean(e^2, sc$n), max_abs = max(abs(e))),
       pred = data.frame(scenario_id = sc$scenario_id, fold = fold, p_obs = p_obs, p_pred = p_pred))
}

# Calibration check of cross-validated predictions: group scenarios into `bins` groups of equal
# size by predicted probability, and compare the mean predicted with the mean observed
# probability in each group. A well-calibrated model has the two close in every bin.
calibration_bins <- function(pred, bins = 10L) {
  br <- unique(stats::quantile(pred$p_pred, probs = seq(0, 1, length.out = bins + 1)))
  b <- cut(pred$p_pred, br, include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(sort(unique(b)), function(i) data.frame(
    bin = i, p_pred_mean = mean(pred$p_pred[b == i]), p_obs_mean = mean(pred$p_obs[b == i]), n_scen = sum(b == i))))
}
