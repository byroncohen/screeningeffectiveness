mk <- function(dir, id, n, md5 = "96061a35006377906e26688aeb41f0fd", cum = rep(60, n)) {
  d <- data.frame(scenario_id = id, run = seq_len(n), cum_inf = cum, any_secondary = cum > 1,
                  any_community = FALSE, escalation_day = NA_integer_)
  attr(d, "run_info") <- list(code_md5 = md5); saveRDS(d, file.path(dir, sprintf("scn_%04d.rds", id)))
}
test_that("load_block checks ids, run counts and code fingerprint", {
  b <- tempfile(); dir.create(file.path(b, "x"), recursive = TRUE)
  mk(file.path(b, "x"), 1, 4); mk(file.path(b, "x"), 2, 4)
  expect_equal(nrow(load_block(b, "x", 4L, ids = 1:2)), 8)
  expect_error(load_block(b, "x", 4L, ids = 1:3), "missing scenario files: 3")
  mk(file.path(b, "x"), 3, 5); expect_error(load_block(b, "x", 4L), "run count")
  unlink(file.path(b, "x", "scn_0003.rds")); mk(file.path(b, "x"), 3, 4, md5 = "zz")
  expect_error(load_block(b, "x", 4L), "code fingerprint")
})
test_that("scenario_summary counts thresholds and shares", {
  r <- data.frame(scenario_id = rep(1:2, each = 4), cum_inf = c(1, 12, 30, 120, 50, 49, 9, 100),
                  any_secondary = TRUE, any_community = c(TRUE, FALSE, FALSE, FALSE, rep(TRUE, 4)),
                  escalation_day = c(NA, 5L, NA, 7L, NA, NA, NA, NA))
  s <- scenario_summary(r)
  expect_equal(s$y10, c(3, 3)); expect_equal(s$y50, c(1, 2)); expect_equal(s$y100, c(1, 1))
  expect_equal(s$p50, c(0.25, 0.5)); expect_equal(s$p_community, c(0.25, 1)); expect_equal(s$p_escalated, c(0.5, 0))
})
test_that("R0_of_tau reproduces the calibration targets", {
  f <- make_R0_of_tau(read.csv("../../output/calibration/r0_table.csv"))
  cal <- readRDS("../../output/calibration/tau_range.rds")
  expect_equal(f(cal$tau_range), c(1.2, 4), tolerance = 0.01)
})

test_that("load_block stops on wrong run metadata or a file whose scenario_id differs from its name", {
  b <- tempfile(); dir.create(file.path(b, "x"), recursive = TRUE); md5 <- "96061a35006377906e26688aeb41f0fd"
  put <- function(id, placement = "random", overrides = list(), sid = id) {
    d <- data.frame(scenario_id = sid, run = 1:2, cum_inf = c(1, 60))
    attr(d, "run_info") <- list(code_md5 = md5, placement = placement, t_max = 100, overrides = overrides)
    saveRDS(d, file.path(b, "x", sprintf("scn_%04d.rds", id)))
  }
  put(1); put(2, placement = "hub")
  expect_error(load_block(b, "x", 2L, meta = list(placement = "random")), "placement.*scn_0002")
  put(2); expect_equal(nrow(load_block(b, "x", 2L, meta = list(placement = "random", t_max = 100, overrides = list()))), 4)
  put(2, overrides = list(sigma = 0.6)); expect_error(load_block(b, "x", 2L, meta = list(overrides = list())), "overrides.*scn_0002")
  put(2, sid = 7); expect_error(load_block(b, "x", 2L), "scenario_id.*scn_0002")
})
test_that("load_block accepts every recorded fingerprint of the model code, and the code matches the newest", {
  b <- tempfile(); dir.create(file.path(b, "x"), recursive = TRUE)
  expect_named(MODEL_CODE_MD5, c("published_runs", "comment_free", "archetype_profiles", "generation_table"))
  for (k in seq_along(MODEL_CODE_MD5)) mk(file.path(b, "x"), k, 2, md5 = MODEL_CODE_MD5[[k]])
  expect_equal(nrow(load_block(b, "x", 2L)), 2 * length(MODEL_CODE_MD5))
  expect_identical(code_fingerprint(normalizePath("../../R")), MODEL_CODE_MD5[["generation_table"]])
})
