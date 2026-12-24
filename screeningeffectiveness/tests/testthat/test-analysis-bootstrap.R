test_that("run_matrices align with the scenario table and refuse unequal run sets", {
  s <- synth_crn(n_scen = 30, n_runs = 50); rm <- run_matrices(s$runs, s$sc)
  expect_equal(unname(rowSums(rm$om$y50)), s$sc$y50); expect_equal(length(rm$net), 50L)
  expect_error(run_matrices(s$runs[-1, ], s$sc), "run sets")
})

test_that("resampling runs as well as scenarios widens intervals when scenarios share run seeds", {
  s <- synth_crn(); rm <- run_matrices(s$runs, s$sc); g <- mod_grid(0.5)[1, ]
  a <- testing_effects(s$sc, grid = g, freq = c(0, 4), B = 30L)
  b <- testing_effects(s$sc, grid = g, freq = c(0, 4), B = 30L, rm = rm)
  w <- function(te) with(te[te$freq == 4, ], ard_hi - ard_lo)
  expect_gt(w(b), 1.5 * w(a)); expect_equal(a$p, b$p); expect_equal(b$n_failed[1], 0L)
})

test_that("Sobol, threshold and interaction bootstraps accept run matrices", {
  s <- synth_crn(n_scen = 200, n_runs = 200); rm <- run_matrices(s$runs, s$sc)
  so <- sobol_boot(s$sc, "ard", B = 4L, N_boot = 500L, N_point = 500L, rm = rm)
  so0 <- sobol_boot(s$sc, "ard", B = 4L, N_boot = 500L, N_point = 500L)
  expect_equal(so$point, so0$point); expect_equal(so$n_failed, 0L)
  th <- threshold_effects(s$sc, thresholds = c(10, 50), B = 4L, rm = rm); expect_true(all(th$n_failed == 0))
  ix <- interaction_check(s$sc, B = 4L, rm = rm); expect_true(all(ix$contrasts$n_failed == 0))
})

test_that("bootstrap_comparison gives both intervals for the 4-vs-0 effect, their widths and the ratio", {
  s <- synth_crn(); rm <- run_matrices(s$runs, s$sc); g <- mod_grid(0.5)[1, ]
  two <- testing_effects(s$sc, grid = g, freq = c(0, 4), B = 30L, rm = rm)   # scenarios, networks and runs
  one <- testing_effects(s$sc, grid = g, freq = c(0, 4), B = 30L)            # scenarios only
  bc <- bootstrap_comparison(two, one)
  r4 <- function(te) te[te$freq == 4, ]
  expect_equal(bc$scale, c("ard", "rr"))
  expect_equal(bc$estimate, c(r4(two)$ard, r4(two)$rr))
  expect_equal(bc$two_level_lo, c(r4(two)$ard_lo, r4(two)$rr_lo)); expect_equal(bc$scenarios_only_hi, c(r4(one)$ard_hi, r4(one)$rr_hi))
  expect_equal(bc$two_level_width, c(r4(two)$ard_hi - r4(two)$ard_lo, r4(two)$rr_hi - r4(two)$rr_lo))
  expect_equal(bc$scenarios_only_width, c(r4(one)$ard_hi - r4(one)$ard_lo, r4(one)$rr_hi - r4(one)$rr_lo))
  expect_equal(bc$width_ratio, bc$two_level_width / bc$scenarios_only_width)
  expect_true(all(bc$width_ratio > 1))
  # Both must describe the same effect from the same fit
  expect_error(bootstrap_comparison(two, transform(one, p = p + 0.01)), "same point estimates")
})
