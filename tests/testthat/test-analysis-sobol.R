ishigami <- function(U) { X <- -pi + 2 * pi * U; sin(X[, 1]) + 7 * sin(X[, 2])^2 + 0.1 * X[, 3]^4 * sin(X[, 1]) }
test_that("sobol_indices reproduces the Ishigami analytic indices", {
  set.seed(20261205); s <- sobol_indices(ishigami, 3, 100000)
  expect_equal(s$S1, c(0.314, 0.442, 0.000), tolerance = 0.02, scale = 1)
  expect_equal(s$ST, c(0.558, 0.442, 0.244), tolerance = 0.02, scale = 1)
})
test_that("sobol_boot: point, intervals, failures counted, reproducible", {
  sc <- synth(200)
  r1 <- sobol_boot(sc, "outbreak", B = 6L, N_boot = 2000L, N_point = 4000L)
  r2 <- sobol_boot(sc, "outbreak", B = 6L, N_boot = 2000L, N_point = 4000L)
  expect_identical(r1, r2); expect_equal(r1$point$param, c("u_theta","u_tau","u_piL","u_asym","u_share"))
  expect_equal(r1$point$param[which.max(r1$point$ST)], "u_tau"); expect_true(all(r1$ci$ST_lo <= r1$ci$ST_hi))
  bad <- local({ i <- 0; function(d, ...) { i <<- i + 1; if (i %% 3 == 0) stop("boom"); fit_gam(d, ...) } })
  r3 <- sobol_boot(sc, "outbreak", B = 6L, N_boot = 1000L, N_point = 2000L, fitter = bad)
  expect_equal(r3$n_failed, 2)
})
test_that("effect Sobol runs on four moderators", {
  sc <- synth(200); r <- sobol_boot(sc, "ard", B = 3L, N_boot = 1000L, N_point = 2000L)
  expect_equal(r$point$param, c("u_tau","u_piL","u_asym","u_share"))
})
test_that("sobol_boot gives identical results on 1 and 2 cores", {
  sc <- synth(200)
  a <- sobol_boot(sc, "logrr", B = 4L, N_boot = 1000L, N_point = 2000L, cores = 1L)
  b <- sobol_boot(sc, "logrr", B = 4L, N_boot = 1000L, N_point = 2000L, cores = 2L)
  expect_identical(a, b)
})
