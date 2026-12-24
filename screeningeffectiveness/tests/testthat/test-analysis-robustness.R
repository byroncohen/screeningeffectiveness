test_that("network_variation detects a planted network effect and not a null one", {
  set.seed(3); mkruns <- function(eff) do.call(rbind, lapply(1:60, function(s) {
    net <- rep(1:10, 100); p <- plogis(-0.5 + 0.02 * s + eff * (net == 3))
    data.frame(scenario_id = s, network_id = net, cum_inf = ifelse(runif(1000) < p, 60, 1)) }))
  v1 <- network_variation(mkruns(1)); v0 <- network_variation(mkruns(0))
  expect_lt(v1$p_value, 1e-6); expect_gt(v0$p_value, 0.01); expect_equal(nrow(v1$or), 10)
  expect_gt(v1$or$or[3], 2)
})
test_that("mc_convergence running estimates end at the full-sample proportion", {
  r <- data.frame(scenario_id = 1, run = 1:1000, cum_inf = rep(c(60, 1, 1, 1), 250))
  m <- mc_convergence(r, ids = 1); expect_equal(m$p[m$n == 1000], 0.25); expect_equal(m$p[m$n == 25], mean(r$cum_inf[1:25] >= 50))
})
test_that("block_compare and horizon_compare return paired summaries", {
  a <- synth(125); b <- a; b$y50 <- pmin(b$n, b$y50 + 20)
  bc <- block_compare(a, b, "plus"); expect_equal(bc$mean_diff, mean(b$y50/b$n - a$y50/a$n)); expect_true(bc$diff_lo < bc$mean_diff)
  hc <- horizon_compare(a, b); expect_true(hc$p50_day200 >= hc$p50_day100)
})
test_that("threshold_effects: one row per threshold", {
  s <- synth(300); s$y10 <- pmin(s$n, s$y50 + 50); s$y20 <- pmin(s$n, s$y50 + 20); s$y25 <- pmin(s$n, s$y50 + 10); s$y100 <- pmax(0, s$y50 - 30)
  te <- threshold_effects(s, B = 3L); expect_equal(te$threshold, c(10, 20, 25, 50, 100)); expect_true(all(te$p0 >= te$p4))
})

test_that("block comparisons use the main runs that share the block's seeds", {
  set.seed(3); runs_main <- expand.grid(run = 1:1000, scenario_id = 1:40)
  runs_main$index_degree <- (runs_main$run * 7) %% 13
  runs_main$cum_inf <- ifelse(runif(nrow(runs_main)) < ifelse(runs_main$run <= 200, 0.7, 0.5), 60, 0)  # shared-seed shift
  runs_block <- runs_main[runs_main$run <= 200, ]
  mm <- matched_main(runs_main, runs_block)
  expect_equal(nrow(mm), nrow(runs_block)); expect_true(all(mm$run <= 200))
  expect_equal(mean(runs_block$cum_inf >= 50) - mean(mm$cum_inf >= 50), 0)
  expect_gt(abs(mean(runs_block$cum_inf >= 50) - mean(runs_main$cum_inf >= 50)), 0.1)
  runs_block$index_degree[5] <- runs_block$index_degree[5] + 1
  expect_error(matched_main(runs_main, runs_block), "index")
  expect_equal(nrow(matched_main(runs_main, runs_block, check_pairing = FALSE)), nrow(runs_block))
})
test_that("final_size_dist bins every run once and exposes the bimodal gap", {
  r <- data.frame(scenario_id = 1, run = 1:100,
                  cum_inf = c(rep(1, 40), rep(5, 10), rep(30, 2), rep(800, 48)))
  d <- final_size_dist(r)
  expect_equal(sum(d$n), 100L)
  expect_equal(sum(d$pct), 100)
  expect_equal(d$n[d$lower == 1], 40L)
  expect_equal(d$n[d$lower == 5], 10L)
  expect_equal(d$n[d$lower == 25], 2L)
  expect_equal(d$n[d$lower == 500], 48L)
  expect_equal(sum(d$n[d$lower >= 10 & d$upper <= 100]), 2L)
  expect_true(all(diff(d$lower) > 0))
})
