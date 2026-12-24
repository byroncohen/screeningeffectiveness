pt <- read.csv("../oracle/par_tab_original.csv")
test_that("unit draws recovered exactly and design spans stated ranges", {
  u <- recover_unit(pt); expect_true(all(u >= 0 & u <= 1)); expect_equal(nrow(u), 625)
  d <- make_design(pt, tau_range = c(0.02, 0.09))
  expect_equal(d$scenario_id, 1:625); expect_equal(range(d$pA), c(0.33, 0.60), tolerance = 0.01)
  expect_equal(range(d$tau), c(0.02, 0.09), tolerance = 0.002); expect_lte(max(d$thetaL), 4/7)
  expect_equal(d$delta, 1/(11.3 * d$InfTime_share_PS)); expect_equal(d$gamma, 1/(11.3 * (1 - d$InfTime_share_PS)))
  expect_true(all(d$sigma == 0.75 & d$gammaIA == 1/11.3 & d$isolationdelay == 1))
})
test_that("make_design refuses parameters giving probabilities > 1", {
  bad <- pt; bad$InfTime_share_PS[1] <- 0.05   # P = 0.565 d -> delta > 1
  expect_error(make_design(bad, tau_range = c(0.02, 0.09)), "probabilit")
})
test_that("subsample is deterministic, unique and space-filling", {
  d <- make_design(pt, c(0.02, 0.09)); s1 <- subsample_design(d); s2 <- subsample_design(d)
  expect_identical(s1, s2); expect_equal(nrow(s1), 125); expect_false(any(duplicated(s1$scenario_id)))
  for (cc in grep("^u_", names(s1), value = TRUE)) { expect_lt(min(s1[[cc]]), 0.1); expect_gt(max(s1[[cc]]), 0.9) }
})
test_that("profiles: 36 rows, frequencies 0/1/2/4 per week", {
  d <- make_design(pt, c(0.02, 0.09)); pr <- make_profiles(d, function(r) 0.02 + 0.01 * r)
  expect_equal(nrow(pr), 36); expect_setequal(unique(pr$freq_per_week), c(0, 1, 2, 4))
})
test_that("profiles are three archetypes (mild, intermediate, severe) at three R0 values", {
  d <- make_design(pt, c(0.02, 0.09)); pr <- make_profiles(d, function(r) 0.02 + 0.01 * r)
  expect_equal(unique(pr$archetype), c("Mild", "Intermediate", "Severe"))
  expect_equal(length(unique(pr$profile_id)), 9)
  expect_true(all(table(pr$profile_id) == 4))
  a <- unique(pr[, c("archetype", "InfTime_share_PS", "pA", "piL")]); rownames(a) <- a$archetype
  expect_equal(nrow(a), 3)
  # mild: presymptomatic and asymptomatic shares at their 90th percentiles, self-isolation at its 10th
  expect_equal(unlist(a["Mild", -1]), c(InfTime_share_PS = 0.82, pA = 0.33 + 0.27 * 0.9, piL = 0.24))
  expect_equal(unlist(a["Intermediate", -1]), c(InfTime_share_PS = 0.50, pA = 0.33 + 0.27 * 0.5, piL = 0.40))
  # severe: the reverse
  expect_equal(unlist(a["Severe", -1]), c(InfTime_share_PS = 0.18, pA = 0.33 + 0.27 * 0.1, piL = 0.56))
  expect_false("q" %in% names(pr))
})
