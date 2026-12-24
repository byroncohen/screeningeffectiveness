source("../../analysis/run_analysis.R")

test_that("quick analysis runs end to end and is reproducible", {
  o1 <- tempfile(); o2 <- tempfile()
  run_analysis(out = o1, quick = TRUE); run_analysis(out = o2, quick = TRUE)
  f <- list.files(file.path(o1, "tables")); expect_true(all(c("sobol_ard.csv", "profile_table.csv", "testing_effects.csv",
                                                                   "isolation_timing.csv", "secondary_outcomes_profiles.csv", "network_degrees.csv",
                                                                   "archetype_contrast.csv", "bootstrap_comparison.csv") %in% f))
  for (x in f) expect_identical(read.csv(file.path(o1, "tables", x)), read.csv(file.path(o2, "tables", x)), info = x)
})
