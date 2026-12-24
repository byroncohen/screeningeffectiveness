test_that("every figure function returns a ggplot and writes a PNG", {
  d <- tempfile(); dir.create(d); sc <- synth(200); m <- fit_gam(sc)
  curves <- do.call(rbind, lapply(c("u_tau","u_piL","u_asym","u_share"), function(v) marginal_curves(m, v)))
  g <- fig_marginal(curves, file.path(d, "m.png")); expect_s3_class(g, "ggplot"); expect_true(file.size(file.path(d, "m.png")) > 10000)
  s <- data.frame(param = c("u_tau","u_piL"), S1 = c(.5, .1), ST = c(.6, .2)); ci <- data.frame(param = s$param, S1_lo = s$S1 - .05, S1_hi = s$S1 + .05, ST_lo = s$ST - .05, ST_hi = s$ST + .05)
  g2 <- fig_sobol(list(point = s, ci = ci), list(point = s, ci = ci), list(point = s, ci = ci), file.path(d, "s.png")); expect_s3_class(g2, "ggplot")
  pr <- data.frame(scenario_id = 1:8, profile_id = rep(1:2, each = 4), R0 = rep(c(2.5, 1.5), each = 4), archetype = c("Mild", "Severe")[rep(1:2, each = 4)], freq_per_week = rep(c(0, 1, 2, 4), 2))
  pt <- profile_table(data.frame(scenario_id = 1:8, n = 1000, y50 = c(600, 500, 400, 300, 300, 250, 200, 150)), pr)
  for (g3 in list(fig_profiles(pt, file.path(d, "p.png")),
                  fig_calibration(calibration_bins(cv_metamodel(sc, fit_gam)$pred), calibration_bins(cv_metamodel(sc, fit_logit)$pred), file.path(d, "c.png")),
                  fig_sensitivity(data.frame(block = c("hub", "sig060"), mean_diff = c(.2, .01), diff_lo = c(.18, -.01), diff_hi = c(.22, .03), ard_main = .1, ard_block = c(.15, .09)), file.path(d, "b.png")),
                  fig_r0(read.csv("../../output/calibration/r0_table.csv"), read.csv("../../output/calibration/r_gen13_table.csv"), file.path(d, "r.png")),
                  fig_convergence(data.frame(scenario_id = rep(1:2, each = 3), n = rep(c(25, 100, 1000), 2), p = c(.5, .45, .44, .2, .22, .21), lo = c(.3, .35, .41, .08, .15, .19), hi = c(.7, .55, .47, .4, .31, .24)), file.path(d, "v.png"))))
    expect_s3_class(g3, "ggplot")
  expect_length(list.files(d, "\\.png$"), 7)
})

test_that("Figure 2 tells the archetypes apart by marker shape as well as colour, with overlapping points offset", {
  pr <- data.frame(scenario_id = 1:8, profile_id = rep(1:2, each = 4), R0 = 1.5, archetype = c("Mild", "Severe")[rep(1:2, each = 4)], freq_per_week = rep(c(0, 1, 2, 4), 2))
  pt <- profile_table(data.frame(scenario_id = 1:8, n = 1000, y50 = c(450, 380, 330, 280, 380, 320, 290, 250)), pr)
  pts <- ggplot2::ggplot_build(fig_profiles(pt, NULL))$data
  pts <- pts[[which(vapply(pts, function(x) "shape" %in% names(x) && "ymin" %in% names(x), logical(1)))[1]]]
  expect_equal(length(unique(pts$shape)), 2)            # one marker shape per archetype
  expect_equal(length(unique(round(pts$x, 6))), 8)      # same frequency, different archetype: offset, not stacked
})

test_that("figure text meets the plan's 11-pt base and the calibration key says the logit is a refit", {
  expect_gte(theme_lai()$text$size, 11)
  cb <- data.frame(p_pred_mean = c(0.2, 0.8), p_obs_mean = c(0.25, 0.75))
  expect_true(any(grepl("refit", unique(fig_calibration(cb, cb, NULL)$data$model))))
})
