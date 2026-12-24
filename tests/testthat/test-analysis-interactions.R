test_that("interaction_check returns tests, cells and contrasts with ordered intervals", {
  sc <- synth(300); r <- interaction_check(sc, B = 8L)
  expect_setequal(r$tests$term, c("asym", "share")); expect_true(all(r$tests$p_value >= 0 & r$tests$p_value <= 1))
  expect_equal(nrow(r$cells), 8L); expect_true(all(r$cells$ard_lo <= r$cells$ard_hi))
  expect_true(all(r$contrasts$lo <= r$contrasts$hi)); expect_true(all(r$contrasts$n_failed == 0))
})

test_that("interaction_check detects a planted testing x self-isolation x asymptomatic-share interaction", {
  set.seed(7); sc <- synth(400)
  eta <- qlogis(sc$p_true) + 3 * sc$u_theta * sc$u_piL * sc$u_asym - 1.5 * sc$u_theta
  sc$y50 <- rbinom(nrow(sc), sc$n, plogis(eta))
  r <- interaction_check(sc, B = 8L)
  expect_lt(r$tests$p_value[r$tests$term == "asym"], 0.001)
  ic <- r$contrasts[r$contrasts$term == "asym" & r$contrasts$contrast == "interaction_logrr", ]
  expect_true(ic$lo > 0 || ic$hi < 0)
})
