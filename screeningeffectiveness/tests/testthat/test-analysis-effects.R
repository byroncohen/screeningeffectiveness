test_that("testing_effects: structure, identities and known direction", {
  sc <- synth(300); te <- testing_effects(sc, B = 20L)
  expect_equal(nrow(te), 4 * 3 * 4); expect_true(all(te$ard[te$freq == 0] == 0)); expect_true(all(te$rr[te$freq == 0] == 1))
  # synthetic truth: testing helps more when presymptomatic share is low (u_share = 0.1)
  a <- te$ard[te$moderator == "u_share" & te$freq == 4]; expect_gt(a[1], a[3])
  expect_true(all(te$p_lo <= te$p_hi)); expect_gte(mean(te$p_lo <= te$p & te$p <= te$p_hi), 0.8)
  expect_equal(unique(te$n_failed), 0)
})
test_that("marginal_curves returns a full frequency grid", {
  m <- fit_gam(synth(300)); mc <- marginal_curves(m, "u_tau")
  expect_equal(nrow(mc), 3 * 17); expect_true(all(mc$p > 0 & mc$p < 1))
})
