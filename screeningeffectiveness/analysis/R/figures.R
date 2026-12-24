# Figures (static PNGs for the manuscript and memo). Palettes validated with the dataviz skill's
# validator: ordered settings use a single blue ramp; two-series comparisons use blue/orange with
# shape as a second channel (orange is below 3:1 contrast on white, so it never carries identity alone).

# Colors: ORDINAL3 for low / middle / high settings; CAT2 for two-series comparisons; INK, INK2 text.
# MOD_LABEL: plain-language names of the four moderators, used in panel headers and axes.
ORDINAL3 <- c("#84b9f3", "#257de0", "#0f4a96")      # low -> high
CAT2 <- c("#257de0", "#f47230")
INK <- "#191919"; INK2 <- "#666666"
MOD_LABEL <- c(u_tau = "Transmissibility (R0)", u_piL = "Daily self-isolation probability",
               u_asym = "Asymptomatic share", u_share = "Presymptomatic share of infectious period")
FREQ_LABEL <- "Routine tests per week"

# Type ladder (pt) at final print size: base (axis titles, panel headers), one step down (legend,
# annotations), ticks one further. Figures are drawn at their print width: 7.2 in page, 3.5 in column.
SIZES <- c(11, 10, 9)  # plan: base font >= 11 pt

# Shared ggplot2 theme: light grid, left-aligned panel headers, legend on top, white background.
theme_lai <- function() {
  ggplot2::theme_minimal(base_size = SIZES[1]) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#e6e6e6", linewidth = 0.3),
                   axis.text = ggplot2::element_text(colour = INK2, size = SIZES[3]),
                   axis.title = ggplot2::element_text(colour = INK, size = SIZES[1]),
                   strip.text = ggplot2::element_text(colour = INK, size = SIZES[1], hjust = 0),
                   legend.title = ggplot2::element_text(colour = INK, size = SIZES[2]),
                   legend.text = ggplot2::element_text(colour = INK, size = SIZES[2]),
                   legend.position = "top", legend.justification = "left",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# Save a figure as a 300-dpi PNG at its print size in inches (skipped when file is NULL, for tests).
save_fig <- function(g, file, width = 7.2, height = 4.5) {
  if (!is.null(file)) ggplot2::ggsave(file, g, width = width, height = height, dpi = 300, bg = "white")
  g
}

# Natural-unit label for a moderator at unit value q.
# Natural-unit value of a moderator at unit value q (used in the marginal figure's panel headers).
q_label <- function(moderator, q, R0_of_tau = NULL, tau_range = c(0.0159, 0.088)) {
  switch(moderator,
         u_tau = if (is.null(R0_of_tau)) sprintf("q = %.1f", q) else sprintf("%.1f", R0_of_tau(tau_range[1] + diff(tau_range) * q)),
         u_piL = sprintf("%.2f", 0.2 + 0.4 * q),
         u_asym = sprintf("%d%%", as.integer(floor(100 * (0.33 + 0.27 * q) + 0.5))),
         u_share = sprintf("%.0f%%", 100 * (0.1 + 0.8 * q)))
}

# Break long labels into lines of at most `width` characters.
wrap_label <- function(x, width) vapply(x, function(z) paste(strwrap(z, width), collapse = "\n"), "")

# Figure 3: predicted outbreak risk against tests per week, one panel per moderator, with lines for
# the moderator at its 10th, 50th and 90th percentiles (others at their midpoints).
# curves: output of marginal_curves() for the four moderators.
fig_marginal <- function(curves, file, R0_of_tau = NULL, tau_range = c(0.0159, 0.088)) {
  d <- curves
  lv <- c("Low (10th pct)", "Middle", "High (90th pct)")
  d$level <- factor(lv[match(d$q, c(0.1, 0.5, 0.9))], levels = lv)
  mods <- names(MOD_LABEL)
  vals <- vapply(mods, function(m) paste(vapply(c(0.1, 0.5, 0.9), function(q) q_label(m, q, R0_of_tau, tau_range), ""),
                                          collapse = " / "), "")
  strip <- paste0(wrap_label(MOD_LABEL, 34), "\n", vals); names(strip) <- mods
  d$panel <- factor(strip[d$moderator], levels = strip)
  g <- ggplot2::ggplot(d, ggplot2::aes(freq, p, colour = level)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~panel, ncol = 2) +
    ggplot2::scale_colour_manual(values = ORDINAL3, name = "Moderator (others at middle)") +
    ggplot2::scale_x_continuous(FREQ_LABEL, breaks = 0:4) +
    ggplot2::scale_y_continuous("Probability of an outbreak (≥50 infections by day 100)", limits = c(0, 1)) +
    theme_lai()
  save_fig(g, file, height = 6.2)
}

# Figure 4: first-order and total Sobol indices with 95% bootstrap intervals, for outbreak risk
# and for the testing effect on the absolute and relative scales (outputs of sobol_boot()).
fig_sobol <- function(s_outbreak, s_ard, s_logrr, file) {
  # Reshape one sobol_boot() result into long form: one row per input x index type.
  one <- function(s, title) {
    d <- merge(s$point, s$ci, by = "param")
    rbind(data.frame(param = d$param, index = "First-order (S1)", est = d$S1, lo = d$S1_lo, hi = d$S1_hi, panel = title),
          data.frame(param = d$param, index = "Total (ST)", est = d$ST, lo = d$ST_lo, hi = d$ST_hi, panel = title))
  }
  d <- rbind(one(s_outbreak, "Outbreak risk"), one(s_ard, "Testing effect (absolute)"), one(s_logrr, "Testing effect (relative)"))
  d$panel <- factor(d$panel, levels = c("Outbreak risk", "Testing effect (absolute)", "Testing effect (relative)"),
                    labels = c("Outbreak risk", "Testing effect\n(absolute)", "Testing effect\n(relative)"))
  labs <- wrap_label(c(FREQ_LABEL, MOD_LABEL), 22); names(labs) <- c("u_theta", names(MOD_LABEL))
  d$label <- factor(labs[d$param], levels = rev(labs))
  g <- ggplot2::ggplot(d, ggplot2::aes(est, label, colour = index, shape = index)) +
    ggplot2::geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = lo, xmax = hi), position = ggplot2::position_dodge(width = 0.5), size = 0.35, linewidth = 0.6) +
    ggplot2::facet_wrap(~panel, ncol = 3) +
    ggplot2::scale_colour_manual(values = CAT2, name = NULL) + ggplot2::scale_shape_manual(values = c(16, 17), name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    ggplot2::labs(x = "Sobol index (share of variance)", y = NULL) + theme_lai()
  save_fig(g, file, width = 7.2, height = 3.6)
}

# Figure 2: simulated outbreak risk at 0, 1, 2 and 4 tests per week for the nine profiles (three
# archetypes at three R0 values), one panel per R0, with Wilson intervals (ptab: output of profile_table()).
fig_profiles <- function(ptab, file) {
  # profile_table() has one row per tested frequency, with the 0-per-week risk as p0; add the
  # 0-per-week points as rows of their own.
  base <- unique(ptab[, c("profile_id", "R0", "archetype", "p0", "p0_lo", "p0_hi")])
  d <- rbind(data.frame(profile_id = base$profile_id, R0 = base$R0, archetype = base$archetype, freq = 0, p = base$p0, lo = base$p0_lo, hi = base$p0_hi),
             data.frame(profile_id = ptab$profile_id, R0 = ptab$R0, archetype = ptab$archetype, freq = ptab$freq, p = ptab$p, lo = ptab$p_lo, hi = ptab$p_hi))
  d$panel <- factor(sprintf("R0 ≈ %.1f", d$R0), levels = sprintf("R0 ≈ %.1f", sort(unique(d$R0))))
  d$level <- factor(d$archetype, levels = unique(ptab$archetype))      # mild, intermediate, severe
  # Archetypes with similar risks would hide one another, so each has its own marker shape as well
  # as colour, and the three are offset slightly along x at each testing frequency.
  k <- seq_along(levels(droplevels(d$level)))
  dodge <- ggplot2::position_dodge(width = 0.3)
  g <- ggplot2::ggplot(d, ggplot2::aes(freq, p, colour = level, shape = level, group = level)) +
    ggplot2::geom_line(linewidth = 0.8, position = dodge) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = lo, ymax = hi), size = 0.4, position = dodge) +
    ggplot2::facet_wrap(~panel) +
    ggplot2::scale_colour_manual(values = ORDINAL3[k], drop = TRUE, name = "Symptom archetype") +
    ggplot2::scale_shape_manual(values = c(16, 17, 15)[k], drop = TRUE, name = "Symptom archetype") +
    ggplot2::scale_x_continuous(FREQ_LABEL, breaks = c(0, 1, 2, 4)) +
    ggplot2::scale_y_continuous("Probability of an outbreak", limits = c(0, 1)) + theme_lai()
  save_fig(g, file, width = 7.2, height = 3.4)
}

# Supplementary Figure S2: cross-validated predicted vs observed outbreak probability, by decile of
# prediction, for the GAM and the submitted paper's logistic metamodel (dashed line: perfect agreement).
fig_calibration <- function(cb_gam, cb_logit, file) {
  d <- rbind(cbind(cb_gam, model = "GAM (smooth metamodel)"), cbind(cb_logit, model = "Logistic, submitted form (refit)"))
  g <- ggplot2::ggplot(d, ggplot2::aes(p_pred_mean, p_obs_mean, colour = model, shape = model)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.3, linetype = 2) +
    ggplot2::geom_line(linewidth = 0.6) + ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = CAT2, name = NULL) + ggplot2::scale_shape_manual(values = c(16, 17), name = NULL) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1), shape = ggplot2::guide_legend(ncol = 1)) +
    ggplot2::labs(x = "Predicted outbreak probability\n(cross-validated)", y = "Observed outbreak probability") +
    theme_lai() + ggplot2::theme(legend.position = "bottom")
  save_fig(g, file, width = 3.5, height = 4.6)
}

# Supplementary Figure S4: change in outbreak probability in each sensitivity block vs the matched
# main runs, with t-based 95% intervals (bc: output of block_compare()).
fig_sensitivity <- function(bc, file) {
  d <- bc; d$block <- factor(d$block, levels = rev(d$block))
  g <- ggplot2::ggplot(d, ggplot2::aes(mean_diff, block)) +
    ggplot2::geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = diff_lo, xmax = diff_hi), colour = CAT2[1], size = 0.4) +
    ggplot2::labs(x = "Change in outbreak probability vs main analysis\n(same scenarios, same seeds)", y = NULL) + theme_lai()
  save_fig(g, file, width = 7.2, height = 3.3)
}

# Supplementary Figure S1: reproduction number against tau, for the index case (the calibration)
# and for generations 1-3; dashed lines mark the target range R0 = 1.2 to 4.
fig_r0 <- function(r0_table, rgen13_table, file) {
  d <- rbind(data.frame(tau = r0_table$tau, R = r0_table$R_index, measure = "Index case (calibration)"),
             data.frame(tau = rgen13_table$tau, R = rgen13_table$R_gen13, measure = "Generations 1–3 (network)"))
  g <- ggplot2::ggplot(d, ggplot2::aes(tau, R, colour = measure, shape = measure)) +
    ggplot2::geom_hline(yintercept = c(1.2, 4), colour = INK2, linewidth = 0.3, linetype = 2) +
    ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 1.8) +
    ggplot2::scale_colour_manual(values = CAT2, name = NULL) + ggplot2::scale_shape_manual(values = c(16, 17), name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1), shape = ggplot2::guide_legend(ncol = 1)) +
    ggplot2::labs(x = "Per-contact daily transmission\nprobability (τ)", y = "Reproduction number") +
    theme_lai() + ggplot2::theme(legend.position = "bottom")
  save_fig(g, file, width = 3.5, height = 4.2)
}

# Supplementary Figure S3: running outbreak-probability estimate over the first 25 to 1,000 runs of
# three scenarios, with Wilson intervals (mc: output of mc_convergence()).
fig_convergence <- function(mc, file) {
  d <- mc; d$scenario <- factor(paste("Scenario", d$scenario_id))
  g <- ggplot2::ggplot(d, ggplot2::aes(n, p, group = scenario)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "#cce3fd") +
    ggplot2::geom_line(colour = CAT2[1], linewidth = 0.7) + ggplot2::facet_wrap(~scenario) +
    ggplot2::scale_x_log10("Number of simulation runs") +
    ggplot2::scale_y_continuous("Estimated outbreak probability", limits = c(0, 1)) + theme_lai()
  save_fig(g, file, width = 7.2, height = 3.2)
}

# Supplementary Figure S5: distribution of final outbreak size over all runs, on log axes, with the
# range of outbreak thresholds examined in Supplementary Table S8 marked (fsd: output of
# final_size_dist() on equal-width log bins, so bin width does not distort the shape). A log count
# axis is used because the two modes are three orders of magnitude above the trough between them.
fig_final_size <- function(fsd, file) {
  d <- fsd[fsd$n > 0, ]
  d$upper[!is.finite(d$upper)] <- 1000          # the population size bounds the final size
  d$mid <- sqrt(d$lower * d$upper)              # bin midpoint on the log scale
  floor_pct <- min(d$pct) / 3
  g <- ggplot2::ggplot(d, ggplot2::aes(mid, pct)) +
    ggplot2::annotate("rect", xmin = 10, xmax = 100, ymin = floor_pct, ymax = Inf,
                      fill = "#f9dca4", alpha = 0.45) +
    ggplot2::annotate("text", x = 31.6, y = max(d$pct) * 0.75, label = "outbreak thresholds\ntested (S8)",
                      size = 2.5, colour = "grey30", lineheight = 0.95) +
    ggplot2::geom_line(colour = CAT2[1], linewidth = 0.6) +
    ggplot2::geom_point(colour = CAT2[1], size = 1.5) +
    ggplot2::scale_x_log10("Final outbreak size (cumulative infections)",
                           breaks = c(1, 3, 10, 30, 100, 300, 1000),
                           labels = c("1", "3", "10", "30", "100", "300", "1,000")) +
    ggplot2::scale_y_log10("Runs (%)", breaks = c(0.01, 0.1, 1, 10, 100),
                           labels = c("0.01", "0.1", "1", "10", "100")) +
    theme_lai()
  save_fig(g, file, width = 7.2, height = 3.2)
}
