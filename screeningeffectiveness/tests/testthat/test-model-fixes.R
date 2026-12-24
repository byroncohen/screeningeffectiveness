ring <- function(N) { m <- matrix(0L, N, N); for (i in 1:N) { m[i, i %% N + 1] <- 1L; m[i %% N + 1, i] <- 1L }; m }
mean_days <- function(n, f) mean(vapply(1:n, function(j) { set.seed(j); f() }, numeric(1)))

test_that("latent period ~1/epsilonL and infectious time ~11.3 d on both paths (no transmission)", {
  net <- ring(25); p <- p_base(); p$tau <- 0; p$thetaL <- 0; p$piL <- 0
  for (pa in c(0, 1)) { p$pA <- pa
    d <- mean_days(2000, function() { r <- sim_lai(net, p, fixes = fixes_all(), daily = TRUE)$daily; sum(r$ENL) })
    expect_equal(d, 1/0.19, tolerance = 0.05)
    it <- mean_days(2000, function() { s <- sim_lai(net, p, fixes = fixes_all()); s$PT_notiso + s$PT_iso })
    expect_equal(it, 11.3, tolerance = 0.06) }
})
test_that("isolation never changes total infectious time (iso_history)", {
  net <- ring(25); p <- p_base(); p$tau <- 0; p$thetaL <- 1; p$piL <- 0.5
  for (pa in c(0, 1)) { p$pA <- pa
    it <- mean_days(2000, function() { s <- sim_lai(net, p, fixes = fixes_all()); s$PT_notiso + s$PT_iso })
    expect_equal(it, 11.3, tolerance = 0.06) }
})
test_that("self-isolation without a confirmed test never escalates; legacy does", {
  net <- ring(25); p <- p_base(); p$tau <- 0; p$thetaL <- 0; p$chiG <- 0; p$piG <- 0; p$piL <- 1; p$pA <- 0
  f <- fixes_all(); p0 <- p; p0$sigma <- 0
  for (j in 1:50) { set.seed(j); r <- sim_lai(net, p0, fixes = f, daily = TRUE)
    expect_equal(r$summary$cum_pos, 0); expect_true(all(r$daily$thetaL_t == 0)); expect_true(is.na(r$summary$first_pos_day)) }
  esc <- vapply(1:50, function(j) { set.seed(j); r <- sim_lai(net, p0, fixes = fixes_none(), daily = TRUE); any(r$daily$thetaL_t == 1) }, logical(1))
  expect_true(any(esc))
})
test_that("escalation timing: day after first positive (lag=FALSE), two days (lag=TRUE)", {
  net <- ring(25); p <- p_base(); p$tau <- 0; p$thetaL <- 0; p$chiG <- 0; p$piG <- 0; p$piL <- 1; p$sigma <- 1; p$pA <- 0
  n_checked <- 0
  for (lag in c(FALSE, TRUE)) { f <- fixes_all(); f$lag <- lag
    for (j in 1:30) { set.seed(j); s <- sim_lai(net, p, fixes = f, daily = TRUE)$summary
      if (!is.na(s$first_pos_day)) { n_checked <- n_checked + 1
        expect_equal(s$escalation_day - s$first_pos_day, if (lag) 2 else 1) } } }
  expect_gt(n_checked, 40)
})
test_that("conservation and non-negativity at high tau, all fixes", {
  net <- build_networks(1001)[[1]]; p <- p_base(); p$tau <- 0.08
  for (j in 1:5) { set.seed(j); r <- sim_lai(net, p, lw = sample_lw(1000L), daily = TRUE)
    comp <- r$daily[, c("SL","SG","ENL","ENG","ENISO","IPL","IPG","IPISO","IAL","IAG","ISL","ISG","ISISO","IAISO","R")]
    expect_true(all(comp >= 0)); expect_true(all(rowSums(comp) == 1000))
    expect_equal(r$summary$cum_inf, r$summary$R + r$summary$active_end) }
})
test_that("each switch alone changes results relative to legacy (switches are wired)", {
  net <- build_networks(1001)[[1]]; p <- p_base(); p$tau <- 0.03; p$epsilonIA <- 0.19
  base <- lapply(1:20, function(j) { set.seed(j); sim_lai(net, p, fixes = fixes_none()) })
  for (nm in names(fixes_all())) { f <- fixes_none(); f[[nm]] <- fixes_all()[[nm]]
    alt <- lapply(1:20, function(j) { set.seed(j); sim_lai(net, p, fixes = f) })
    expect_false(identical(base, alt), info = nm) }
})
