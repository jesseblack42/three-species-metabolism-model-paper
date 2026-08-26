# R/plots.R -----------------------------------------------------------------
#
# Figure generators. Each function returns a ggplot object so they can be
# arranged with patchwork in the manuscript-ready figures.
#
# All figures address R1's specific requests:
#   * No figure titles (R1 didn't want them)
#   * Color legends instead of caption descriptions
#   * Repositioned y-axis labels for facet rows
#   * Confidence intervals (ribbons / pointranges) wherever R1 asked
# ----------------------------------------------------------------------------

#' Figure 1: data distributions across mass, temperature, swim speed, MR,
#' faceted by species, colored by operational life stage.
plot_fig1_data_distributions <- function(focal_data) {
  d <- focal_data
  d_long <- tidyr::pivot_longer(
    d,
    cols      = c(mass_g, temperature_c, swimspeed_bls, met_j_per_day),
    names_to  = "var", values_to = "value"
  )
  var_labs <- c(
    mass_g          = "Mass (g)",
    temperature_c   = "Temperature (°C)",
    swimspeed_bls   = "Swim speed (BL/s)",
    met_j_per_day   = "Metabolic rate (J/day)"
  )
  d_long$var <- factor(d_long$var, levels = names(var_labs))

  ggplot2::ggplot(d_long,
                  ggplot2::aes(x = value, fill = life_stage_op)) +
    ggplot2::geom_histogram(bins = 30, position = "stack", alpha = 0.85) +
    ggplot2::facet_grid(common_name ~ var, scales = "free",
                         labeller = ggplot2::labeller(var = var_labs)) +
    ggplot2::scale_fill_viridis_d(name = "Life stage") +
    ggplot2::labs(x = NULL, y = "Count") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "grey90"),
      legend.position  = "bottom"
    )
}

#' Figure 2: one-to-one plots, predicted vs observed, faceted by model and
#' species. Adds per-stage log-accuracy-ratio annotations.
plot_fig2_one_to_one <- function(pred_table, error_metrics) {
  # Long-format the predictions
  pt <- pred_table
  models <- c("Wisconsin" = "mr_wi",
              "Param. (marg.)"  = "mr_drop_marg",
              "Param. (cond.)"  = "mr_drop_cond",
              "GAMM (marg.)"    = "mr_gamm_marg",
              "GAMM (cond.)"    = "mr_gamm_cond")

  long <- do.call(rbind, lapply(names(models), function(lbl) {
    data.frame(
      common_name   = pt$common_name,
      life_stage_op = pt$life_stage_op,
      observed      = pt$met_j_per_day,
      predicted     = pt[[ models[[lbl]] ]],
      model         = lbl,
      stringsAsFactors = FALSE
    )
  }))

  ggplot2::ggplot(long, ggplot2::aes(x = observed, y = predicted,
                                       color = life_stage_op)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    ggplot2::geom_point(alpha = 0.4, size = 0.7) +
    ggplot2::facet_grid(model ~ common_name, scales = "free") +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::scale_color_viridis_d(name = "Life stage") +
    ggplot2::labs(x = "Observed MR (J/day)", y = "Predicted MR (J/day)") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
}

#' Figure 3: environmental forcing at KWK and BND.
plot_fig3_environments <- function(sim_envs) {
  ggplot2::ggplot(sim_envs, ggplot2::aes(x = date, y = temperature_c,
                                           color = station)) +
    ggplot2::geom_line() +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Date", y = "Temperature (°C)", color = "Station")
  # Full version will be a 3-panel (T, v, photoperiod) via patchwork.
}

#' Harmonize the four growth simulator outputs into one long tibble.
#'
#' Each simulator emits a different schema:
#'   growth_drop  — per-draw rows: (species, station, day, date, draw, mass_g, ...)
#'   growth_gamm  — already-summarized: (..., mass_g, R_A_med, R_A_lo, R_A_hi, R_P_med)
#'                 NOTE: GAMM stores mass_g for the di=1 trajectory only, so we
#'                 do not have mass credible intervals from the GAMM simulator.
#'   growth_wi    — single deterministic trajectory: (..., mass_g, R_A, R_P)
#'   growth_deb   — single DEB trajectory: (..., mass_g, met_j_per_day, ...)
#'
#' Returns a tibble with columns:
#'   species, common_name, station, day, date, model,
#'   mass_med, mass_lo, mass_hi   (lo/hi NA where the simulator is deterministic)
#'
#' @keywords internal
.harmonize_growth <- function(g_gamm, g_drop, g_wi, g_deb) {
  common <- c(
    "Oncorhynchus tshawytscha" = "Chinook",
    "Oncorhynchus mykiss"      = "Steelhead",
    "Acipenser medirostris"    = "Green sturgeon"
  )

  # Drop-in: aggregate per-draw rows to per-day median + 50% CI on
  # non-crashed draws (see .summarize_drop_trajectory for the floor
  # handling). The 95% CI and crash fraction are also stored but not used
  # for the main figure ribbon; they're available via mass_lo95/mass_hi95
  # and mass_crash_frac for supplementary diagnostics.
  drop_summary <- .summarize_drop_trajectory(g_drop)
  drop_summary$model <- "Parametric"

  # GAMM: now also stores per-draw mass quantiles as mass_lo/mass_hi
  # (previously only the di=1 trajectory was kept). Fall back gracefully if
  # an older GAMM output is read that doesn't have the CI columns yet.
  gamm_summary <- data.frame(
    species  = g_gamm$species,
    station  = g_gamm$station,
    day      = g_gamm$day,
    date     = g_gamm$date,
    mass_med = g_gamm$mass_g,
    mass_lo  = if ("mass_lo" %in% names(g_gamm)) g_gamm$mass_lo else NA_real_,
    mass_hi  = if ("mass_hi" %in% names(g_gamm)) g_gamm$mass_hi else NA_real_,
    model    = "GAMM",
    stringsAsFactors = FALSE
  )

  # WI: deterministic single line
  wi_summary <- data.frame(
    species  = g_wi$species,
    station  = g_wi$station,
    day      = g_wi$day,
    date     = g_wi$date,
    mass_med = g_wi$mass_g,
    mass_lo  = NA_real_,
    mass_hi  = NA_real_,
    model    = "Wisconsin",
    stringsAsFactors = FALSE
  )

  # DEB: single trajectory. The DEB simulator uses its own time grid which
  # may not have a `day` column matching the others — fall back to `time`
  # if `day` is missing.
  if (!"day" %in% names(g_deb) && "time" %in% names(g_deb)) {
    g_deb$day <- g_deb$time
  }
  # deSolve returns `time` as a double. Coerce to integer so the downstream
  # left_join in plot_fig5_atu against sim_envs$day (which is integer) doesn't
  # silently fail to match due to numeric/integer type mismatch. round() guards
  # against floating-point drift like 1, 1.999999999, 3, ...
  deb_summary <- data.frame(
    species  = g_deb$species,
    station  = g_deb$station,
    day      = as.integer(round(g_deb$day)),
    date     = if ("date" %in% names(g_deb)) g_deb$date else as.Date(NA),
    mass_med = g_deb$mass_g,
    mass_lo  = NA_real_,
    mass_hi  = NA_real_,
    model    = "DEB",
    stringsAsFactors = FALSE
  )

  # Coerce day to integer for the other simulators too, defensive against
  # the same mismatch arising in downstream joins (Fig 5 ATU).
  drop_summary$day <- as.integer(round(drop_summary$day))
  gamm_summary$day <- as.integer(round(gamm_summary$day))
  wi_summary$day   <- as.integer(round(wi_summary$day))

  # GAMM trajectory is computed above but intentionally excluded from the
  # growth figures: the additive GAMM is rejected by cross-validation, so the
  # growth comparison shows only the selected Parametric model against the
  # traditional Wisconsin model and the mechanistic DEB model. (g_gamm is still
  # accepted for signature/target stability.)
  all <- dplyr::bind_rows(drop_summary, wi_summary, deb_summary)
  all$common_name <- dplyr::coalesce(common[all$species], all$species)
  all$model <- factor(all$model,
                       levels = c("Wisconsin", "Parametric", "DEB"))
  tibble::as_tibble(all)
}

#' Fixed model-color palette used by Figs 4 and 5.
#'
#' Using scale_*_manual with an explicit palette keyed by model name avoids
#' a subtle ggplot2 misalignment: scale_color_viridis_d and
#' scale_fill_viridis_d are independent, so when the ribbon geom subsets to
#' models that have CIs (fewer levels than the line geom sees), the fill
#' scale maps fewer levels to viridis colors than the color scale, and
#' line color and band color end up not matching for the same model.
#' Explicit named colors guarantee one model name → one color across all
#' geoms.
.model_palette <- c(
  "Wisconsin"          = "#E69F00",   # orange
  "Parametric"         = "#0072B2",   # blue
  "GAMM"               = "#009E73",   # green (unused in growth figs; kept for
                                       # palette stability)
  "DEB"                = "#9467BD"    # purple
)

#' Mass floor used by both Bayesian simulators (Drop-in and GAMM). Draws
#' whose mass falls to this value on a given day are flagged as "crashed"
#' and excluded from the inner credible-interval ribbon calculation. The
#' fraction crashed per day is preserved in the simulator outputs as
#' `mass_crash_frac` for a methods-section caveat.
.MIN_MASS_G <- 0.5

#' Summarize per-draw drop-in mass trajectories to per-day median + 50% CI,
#' excluding crashed draws from the band. Matches what simulate_growth_gamm
#' already does internally so the two Bayesian simulators are treated
#' identically when displayed alongside each other.
.summarize_drop_trajectory <- function(g_drop, min_mass = .MIN_MASS_G,
                                         floor_tol = 1.001) {
  ceiling_floor <- min_mass * floor_tol
  g_drop |>
    dplyr::group_by(species, station, day, date) |>
    dplyr::summarise(
      mass_med        = stats::median(mass_g[is.finite(mass_g)],
                                       na.rm = TRUE),
      # Inner band: 50% CI on draws that did not crash to the floor
      mass_lo         = stats::quantile(mass_g[is.finite(mass_g) &
                                                 mass_g > ceiling_floor],
                                         0.25, na.rm = TRUE),
      mass_hi         = stats::quantile(mass_g[is.finite(mass_g) &
                                                 mass_g > ceiling_floor],
                                         0.75, na.rm = TRUE),
      # Outer band: 95% CI on non-crashed draws, retained for supplementary
      mass_lo95       = stats::quantile(mass_g[is.finite(mass_g) &
                                                 mass_g > ceiling_floor],
                                         0.025, na.rm = TRUE),
      mass_hi95       = stats::quantile(mass_g[is.finite(mass_g) &
                                                 mass_g > ceiling_floor],
                                         0.975, na.rm = TRUE),
      mass_crash_frac = sum(is.finite(mass_g) & mass_g <= ceiling_floor,
                             na.rm = TRUE) /
                         sum(is.finite(mass_g), na.rm = TRUE),
      .groups = "drop"
    )
}

#' Figure 4: mass-over-time trajectories per species x station x model.
#'
#' Lines are the median per model. Translucent ribbons show the 95%
#' credible interval where the model is Bayesian (Drop-in and GAMM).
#' Wisconsin and DEB are deterministic single trajectories so they appear
#' as lines without ribbons.
plot_fig4_growth <- function(g_gamm, g_drop, g_wi, g_deb) {
  d <- .harmonize_growth(g_gamm, g_drop, g_wi, g_deb)

  ggplot2::ggplot(d, ggplot2::aes(x = date, y = mass_med,
                                    color = model, fill = model)) +
    ggplot2::geom_ribbon(
      data = subset(d, !is.na(mass_lo)),
      ggplot2::aes(ymin = mass_lo, ymax = mass_hi),
      alpha = 0.18, color = NA
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_grid(common_name ~ station, scales = "free_y") +
    ggplot2::scale_color_manual(name = "Model", values = .model_palette,
                                  drop = FALSE) +
    ggplot2::scale_fill_manual(name = "Model",  values = .model_palette,
                                  drop = FALSE) +
    ggplot2::labs(x = NULL, y = "Mass (g)") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position  = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey90")
    )
}

#' Figure 5: mass over accumulated thermal units (ATU) per species x station x model.
#'
#' ATU is the cumulative sum of daily temperature in °C·days, a thermal-time
#' transformation of the calendar-time x-axis. Lets you compare trajectories
#' across stations with different thermal regimes — fish at a warmer station
#' will accumulate ATU faster, but the mass-vs-ATU relationship should be
#' more comparable across stations than mass-vs-date.
#'
#' Earlier versions tried to recover temperature from the growth simulator
#' outputs, but the simulators do not preserve temperature_c, so the function
#' fell back to plotting against the day index — equivalent to ATU only if
#' all stations share an identical thermal regime. We now take sim_envs
#' directly as an argument and compute ATU from it.
plot_fig5_atu <- function(g_gamm, g_drop, g_wi, g_deb, sim_envs) {
  d <- .harmonize_growth(g_gamm, g_drop, g_wi, g_deb)

  # Build the per-(station, day) ATU lookup directly from sim_envs.
  env_lookup <- dplyr::arrange(sim_envs, station, day)
  env_lookup <- dplyr::mutate(
    dplyr::group_by(env_lookup, station),
    atu = cumsum(temperature_c)
  )
  env_lookup <- dplyr::ungroup(env_lookup)

  d <- dplyr::left_join(d, env_lookup[, c("station", "day", "atu")],
                         by = c("station", "day"))

  ggplot2::ggplot(d, ggplot2::aes(x = atu, y = mass_med,
                                    color = model, fill = model)) +
    ggplot2::geom_ribbon(
      data = subset(d, !is.na(mass_lo)),
      ggplot2::aes(ymin = mass_lo, ymax = mass_hi),
      alpha = 0.18, color = NA
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_grid(common_name ~ station, scales = "free_y") +
    ggplot2::scale_color_manual(name = "Model", values = .model_palette,
                                  drop = FALSE) +
    ggplot2::scale_fill_manual(name = "Model",  values = .model_palette,
                                  drop = FALSE) +
    ggplot2::labs(x = "Accumulated thermal units (°C·days)", y = "Mass (g)") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position  = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey90")
    )
}

#' Save a named list of ggplots to disk under output/figures/.
#' Figure: cross-validation model comparison (the revision's headline result).
#'
#' Panel (a): dot-and-whisker of Δelpd (± se_diff) relative to the best model in
#' each cross-validation scheme, showing the ranking reversal — GAMM-te best
#' when predicting a new observation from a known study, the parametric model
#' best when predicting an entirely unseen study.
#'
#' Panel (b): the per-study-fold advantage of the parametric model over GAMM-te
#' under grouped CV, showing the result is consistent across folds (9 of 10) and
#' not driven by a single fold.
#'
#' @param loo_compare_tbl        Stratified-scheme comparison (compare_loo_models).
#' @param loo_compare_study_tbl  Grouped-scheme comparison (compare_kfold_models).
#' @param fold_adv_tbl           Per-fold advantage (fold_advantage()).
plot_fig_cv <- function(loo_compare_tbl, loo_compare_study_tbl, fold_adv_tbl,
                        ref_label = "Parametric", alt_label = "GAMM-te") {
  model_levels <- c("GAMM", "GAMM-te", "Parametric")
  pal <- c("GAMM" = "grey55", "GAMM-te" = "#009E73", "Parametric" = "#0072B2")

  strat_lab <- "Stratified 10-fold\n(new observation, known study)"
  group_lab <- "Grouped 10-fold\n(new study)"
  cmp <- dplyr::bind_rows(
    dplyr::mutate(loo_compare_tbl,       scheme = strat_lab),
    dplyr::mutate(loo_compare_study_tbl, scheme = group_lab)
  )
  cmp$scheme <- factor(cmp$scheme, levels = c(strat_lab, group_lab))
  cmp$model  <- factor(cmp$model,  levels = model_levels)

  p_a <- ggplot2::ggplot(
      cmp, ggplot2::aes(x = elpd_diff, y = model, color = model)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = elpd_diff - se_diff, xmax = elpd_diff + se_diff),
      orientation = "y", width = 0.15, linewidth = 0.6) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::facet_wrap(~ scheme, scales = "free_x") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.09)) +
    ggplot2::scale_color_manual(values = pal, guide = "none") +
    ggplot2::labs(x = "Δ elpd relative to best model (± SE)", y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey90"))

  fa <- fold_adv_tbl
  fa$fold <- factor(fa$fold, levels = fa$fold[order(fa$advantage)])
  p_b <- ggplot2::ggplot(
      fa, ggplot2::aes(x = advantage, y = fold, fill = favors)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
    ggplot2::geom_col(width = 0.7, alpha = 0.9) +
    ggplot2::scale_fill_manual(
      name   = "Fold favors",
      values = stats::setNames(c("#0072B2", "#009E73"), c(ref_label, alt_label))) +
    ggplot2::labs(
      x = paste0("Per-fold Δ elpd  (", ref_label, " − ", alt_label,
                 ";  positive favors ", ref_label, ")"),
      y = "Held-out study fold") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")

  (p_a / p_b) +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold"))
}

save_figures <- function(figs, out_dir = here::here("output", "figures"),
                          width = 8, height = 6, dpi = 300) {
  fs::dir_create(out_dir)
  for (nm in names(figs)) {
    f <- figs[[nm]]
    if (inherits(f, "ggplot")) {
      ggplot2::ggsave(file.path(out_dir, paste0(nm, ".png")),
                       plot = f, width = width, height = height, dpi = dpi)
    }
  }
  invisible(out_dir)
}

#' Save tables (coefficients, error metrics) as CSV and a Word-pasteable
#' markdown table.
save_tables <- function(coef_tbl, error_tbl,
                         out_dir = here::here("output", "tables")) {
  fs::dir_create(out_dir)
  utils::write.csv(coef_tbl,
                    file.path(out_dir, "dropin_coefficients.csv"),
                    row.names = FALSE)
  utils::write.csv(error_tbl,
                    file.path(out_dir, "error_metrics.csv"),
                    row.names = FALSE)
  invisible(out_dir)
}
