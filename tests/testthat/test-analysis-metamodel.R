test_that("fit_gam recovers a known non-linear surface", {
  sc <- synth(); m <- fit_gam(sc); expect_lt(mean(abs(predict_p(m, sc) - sc$p_true)), 0.02)
})
test_that("cross-validation: k folds, GAM beats linear logit on a non-linear truth", {
  sc <- synth(); cg <- cv_metamodel(sc, fit_gam); cl <- cv_metamodel(sc, fit_logit)
  expect_equal(sort(unique(cg$pred$fold)), 1:10); expect_equal(nrow(cg$pred), nrow(sc))
  expect_lt(cg$metrics$rmse, cl$metrics$rmse)
  expect_identical(cv_metamodel(sc, fit_gam)$pred, cg$pred)          # reproducible
})
test_that("calibration_bins summarises deciles", {
  sc <- synth(); cb <- calibration_bins(cv_metamodel(sc, fit_gam)$pred)
  expect_equal(nrow(cb), 10); expect_equal(sum(cb$n_scen), nrow(sc)); expect_lt(max(abs(cb$p_pred_mean - cb$p_obs_mean)), 0.05)
})
