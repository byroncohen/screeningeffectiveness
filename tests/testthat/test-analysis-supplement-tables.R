# Supplementary Table S3 (time to isolation), Table S4 (secondary outcomes) and the degree columns of Table S9.
# The fixtures hold the values published in the Supplementary Material (Dec 9, 2026).
fx <- function(f) utils::read.csv(file.path("fixtures", f), stringsAsFactors = FALSE)

test_that("isolation_timing: mean days to test-driven isolation follows equation (2)", {
  it <- isolation_timing()
  sym4 <- it[it$stage == "Symptomatic" & it$tests_per_week == 4, ]
  expect_equal(sym4$effective_sensitivity, 0.75)
  expect_equal(sym4$daily_prob_test_isolation, 1 / (1 / (4 / 7 * 0.75) + 1))
  expect_equal(sym4$mean_days_to_test_isolation, 1 / (4 / 7 * 0.75) + 1)
  exp4 <- it[it$stage == "Exposed (not yet infectious)" & it$tests_per_week == 4, ]
  expect_equal(exp4$mean_days_to_test_isolation, 1 / (4 / 7 * 0.75 * 0.15) + 1)
  expect_equal(unique(it$stage), c("Exposed (not yet infectious)", "Presymptomatic", "Symptomatic", "Asymptomatic"))
  expect_equal(unique(it$tests_per_week), c(1, 2, 4, 7))
})

test_that("isolation_timing reproduces the published Supplementary Table S3 values", {
  expect_equal(isolation_timing(), fx("isolation_timing_published.csv"))
})

test_that("network_degrees: mean, median and maximum degree, and mean degree of nodes 1-20 (hub placement)", {
  m <- matrix(0, 25, 25); m[1, 2:25] <- m[2:25, 1] <- 1   # a star centred on node 1
  nd <- network_degrees(list(m))
  expect_equal(nd$network, 1)
  expect_equal(nd$mean_deg, 2 * 24 / 25); expect_equal(nd$median_deg, 1); expect_equal(nd$max_deg, 24)
  expect_equal(nd$hub20_mean_deg, (24 + 19) / 20)
})

test_that("network_degrees reproduces the published Supplementary Table S9 degrees on the ten study networks", {
  nets <- readRDS(file.path("..", "..", "output", "networks", "networks.rds"))
  expect_equal(network_degrees(nets), fx("network_degrees_published.csv"))
})

test_that("secondary_outcomes summarises runs by profile and test frequency", {
  prof <- data.frame(scenario_id = 1:4, R0 = 1.5, archetype = rep(c("Mild", "Severe"), each = 2), freq_per_week = rep(c(0, 4), 2))
  runs <- data.frame(scenario_id = rep(1:4, each = 4),
                     cum_inf = c(1, 3, 60, 100,  1, 1, 2, 50,  1, 1, 1, 1,  70, 90, 1, 1),
                     any_community = c(FALSE, FALSE, TRUE, TRUE,  FALSE, FALSE, TRUE, TRUE,  rep(FALSE, 4),  TRUE, TRUE, FALSE, FALSE),
                     active_end = c(0, 0, 5, 0,  0, 0, 0, 1,  0, 0, 0, 0,  3, 0, 0, 0),
                     first_pos_day = c(NA, 4, 10, NA,  1, NA, 2, 3,  rep(NA, 4),  5, 6, NA, NA),
                     cum_pos = c(0, 1, 3, 0,  1, 0, 1, 2,  0, 0, 0, 0,  2, 1, 0, 0))
  runs$any_secondary <- runs$cum_inf > 1
  so <- secondary_outcomes(runs, prof)
  expect_equal(names(so), c("R0", "archetype", "tests_per_week", "n", "p_any_secondary", "p_community", "p_outbreak50",
                            "mean_total_infections", "median_total_if_outbreak", "p_active_at_day100",
                            "median_first_positive_day", "p_any_positive"))
  expect_equal(so$archetype, c("Mild", "Mild", "Severe", "Severe"))
  expect_equal(so$tests_per_week, c(0, 4, 0, 4))
  r <- so[1, ]
  expect_equal(c(r$n, r$p_any_secondary, r$p_community, r$p_outbreak50, r$mean_total_infections, r$median_total_if_outbreak,
                 r$p_active_at_day100, r$median_first_positive_day, r$p_any_positive),
               c(4, 0.75, 0.5, 0.5, 41, 80, 0.25, 7, 0.5))
  z <- so[3, ]   # no outbreak and no positive test: medians undefined, not zero
  expect_true(is.na(z$median_total_if_outbreak)); expect_true(is.na(z$median_first_positive_day)); expect_equal(z$p_any_positive, 0)
})

test_that("secondary_outcomes reproduces the published Supplementary Table S4 from the profile runs", {
  base <- Sys.getenv("LAI_RUNS")
  skip_if(base == "" || !dir.exists(file.path(base, "profiles")), "set LAI_RUNS to the simulation output folder")
  prof <- utils::read.csv(file.path("..", "..", "output", "designs", "profiles.csv"))
  runs <- load_block(base, "profiles", 5000, ids = prof$scenario_id,
                     meta = list(placement = "random", t_max = 100, overrides = list()))
  expect_equal(secondary_outcomes(runs, prof), fx("secondary_outcomes_published.csv"))
})
