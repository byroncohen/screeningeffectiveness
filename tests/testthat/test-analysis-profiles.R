test_that("profile_table: exact values, Wilson and Newcombe intervals, edge cases", {
  pr <- data.frame(scenario_id = 1:8, profile_id = rep(1:2, each = 4), R0 = rep(c(2.5, 1.5), each = 4),
                   archetype = rep(c("Mild", "Severe"), each = 4), freq_per_week = rep(c(0, 1, 2, 4), 2))
  sc <- data.frame(scenario_id = 1:8, n = 1000, y50 = c(600, 500, 400, 300, 0, 0, 0, 0))
  t <- profile_table(sc, pr)
  expect_equal(t$archetype, rep(c("Mild", "Severe"), each = 3)); expect_false("q" %in% names(t))
  r <- t[t$profile_id == 1 & t$freq == 4, ]
  expect_equal(r$p0, 0.6); expect_equal(r$p, 0.3); expect_equal(r$ard, 0.3); expect_equal(r$rr, 0.5); expect_equal(r$nns, 1/0.3)
  expect_equal(unname(wilson_ci(600, 1000)[1, ]), c(0.5693, 0.6299), tolerance = 1e-3)
  expect_true(r$ard_lo < 0.3 && r$ard_hi > 0.3 && r$rr_lo < 0.5 && r$rr_hi > 0.5)
  z <- t[t$profile_id == 2, ]; expect_true(all(is.na(z$rr))); expect_true(all(is.infinite(z$nns)))
  expect_true(all(z$note != ""))
})
test_that("metamodel_vs_profiles maps profiles to unit coordinates and compares", {
  s <- synth(300); m <- fit_gam(s)
  pr <- data.frame(scenario_id = 1:2, profile_id = 1, freq_per_week = c(0, 4), tau = 0.0159 + 0.0721 * 0.5,
                   piL = 0.4, pA = 0.465, InfTime_share_PS = 0.5)
  sp <- data.frame(scenario_id = 1:2, n = 1000, y50 = c(500, 300))
  v <- metamodel_vs_profiles(m, sp, pr, c(0.0159, 0.088))
  u <- data.frame(u_theta = c(0, 1), u_tau = 0.5, u_piL = 0.5, u_asym = 0.5, u_share = 0.5)
  expect_equal(v$p_meta, predict_p(m, u), tolerance = 1e-6); expect_equal(v$p_sim, c(0.5, 0.3)); expect_equal(v$diff, v$p_meta - v$p_sim)
})

test_that("archetype_contrast: mild minus severe risk reduction, with a bootstrap over networks and runs", {
  # 2 archetypes x 2 frequencies at one R0; 100 runs on 10 networks; seeds shared across scenarios
  prof <- data.frame(scenario_id = 1:4, R0 = 1.5, archetype = rep(c("Mild", "Severe"), each = 2), freq_per_week = rep(c(0, 4), 2))
  out <- function(p) { set.seed(round(p * 1000)); runif(100) < p }       # outbreak indicators for 100 runs
  o <- list(out(0.6), out(0.3), out(0.5), out(0.4))                         # mild 0.6 -> 0.3, severe 0.5 -> 0.4
  runs <- data.frame(scenario_id = rep(1:4, each = 100), run = rep(1:100, 4), network_id = rep(((1:100) - 1) %% 10 + 1, 4),
                     cum_inf = ifelse(unlist(o), 60, 1))
  ac <- archetype_contrast(runs, prof, B = 300L)
  expect_equal(nrow(ac), 1); expect_equal(ac$R0, 1.5); expect_equal(ac$freq, 4)
  ard <- function(k0, k4) mean(o[[k0]]) - mean(o[[k4]])
  expect_equal(ac$ard_mild, ard(1, 2)); expect_equal(ac$ard_severe, ard(3, 4))
  expect_equal(ac$diff, ard(1, 2) - ard(3, 4))
  expect_true(ac$diff_lo < ac$diff && ac$diff < ac$diff_hi)
  expect_identical(archetype_contrast(runs, prof, B = 300L), ac)        # seeded: same answer twice
})
