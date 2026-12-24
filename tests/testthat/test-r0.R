ring <- function(N) { m <- matrix(0L, N, N); for (i in 1:N) { m[i, i %% N + 1] <- 1L; m[i %% N + 1, i] <- 1L }; m }
test_that("tau = 1 on a ring: index infects 2, later generations infect 1", {
  p <- p_base(); p$tau <- 1; set.seed(1); g <- r0_generations(ring(60), p, lw = 1:20)
  expect_equal(g$mean_secondary[g$gen == 0], 2); expect_equal(g$mean_secondary[g$gen %in% 1:2], c(1, 1))
})
test_that("tau = 0 gives zero secondary cases", {
  p <- p_base(); p$tau <- 0; set.seed(1); g <- r0_generations(ring(60), p, lw = 1:20)
  expect_equal(g$mean_secondary[g$gen == 0], 0)
})
test_that("calibrate_tau returns increasing R and a range bracketing the targets", {
  nets <- build_networks(1001:1002); p <- p_base()
  cal <- calibrate_tau(nets, p, tau_grid = c(0.01, 0.03, 0.06, 0.1), n_index = 40L)
  expect_true(all(diff(cal$table$R_index) > 0)); expect_length(cal$tau_range, 2); expect_lt(cal$tau_range[1], cal$tau_range[2])
})
