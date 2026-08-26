# R/fit_gamm_te.R -----------------------------------------------------------
#
# Tensor-product variant of the primary GAMM. Two motivations:
#
#  (1) The additive GAMM in fit_gamm.R decomposes the metabolic-rate
#      response into separate 1D species-specific smooths on log(mass) and
#      temperature, forbidding cross-curvature. That structure cannot
#      represent biological reality where (e.g.) the thermal optimum
#      shifts with body size. The DHARMa residual-vs-fitted curves in
#      Acipenser and O. mykiss showed wave structure consistent with a
#      missing mass × temperature interaction.
#
#  (2) The fit_gamm formula commits to `sqrt(swimspeed_bls)` on the
#      log(MR) scale, which gives MR ∝ exp(β·√v) — a sub-linear cost
#      shape with no theoretical or empirical basis. The fish-swimming
#      literature points to exp(D·v) (Wisconsin convention) or to a
#      power-law cost growing super-linearly with speed. The "let the
#      data speak" answer is a free smooth on swim speed per species.
#
# Pragmatic middle structure (vs the more ambitious 3D te(mass, T, v)):
#   te(log(mass_g), temperature_c, by = species, k = c(5, 4))
#     - species-specific 2D mass × temperature surface; recovers
#       interactions automatically.
#   s(swimspeed_bls, by = species, bs = "cr", k = 4)
#     - species-specific 1D shape on velocity; replaces sqrt().
#
# Same hierarchical structure, priors, and likelihood family as the
# primary fit_gamm, so the LOO comparison between the two is honest.
#
# Live alongside fit_gamm rather than replacing it: the comparison itself
# is part of the manuscript story (does the additive form suffice?).
# ----------------------------------------------------------------------------

#' Fit the tensor-product variant GAMM.
#'
#' @param data  Tibble from load_focal_data().
#' @param file  Optional brms cache path. Forces a rebuild if the formula
#'              hash changes; safe to leave on.
#' @return A brmsfit object.
fit_gamm_te_brms <- function(data, file = NULL) {
  stopifnot(is.data.frame(data))
  stopifnot(all(c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
                  "species", "life_stage_op", "study", "n")
                %in% names(data)))

  # fish_id dropped from required columns and from the formula below — see
  # fit_gamm.R header for the rationale (~46% missing, 63% of studies have
  # zero coverage). Keeping the GAMM and GAMM-te formulas RE-equivalent is
  # required for an honest LOO comparison.
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "n")]
  ), , drop = FALSE]

  data$species       <- factor(data$species)
  data$life_stage_op <- factor(data$life_stage_op)
  data$study         <- factor(data$study)

  # t2() marginal bases:
  #   k = 4 on log(mass_g): conservative. The first GAMM-te fit at k = 5
  #   showed clear overfitting (p_loo = 975 ≈ 40% of n_obs = 2442;
  #   marginal R² = 0.91 vs conditional 0.99; residual sigma collapsed
  #   from ~0.30 in the additive GAMM to 0.17; study-level SD inflated
  #   from 0.54 to 1.40 — i.e., the REs were absorbing variance the
  #   residuals should have carried). Stepping down to k = 4 cuts the
  #   per-species basis from 5×4 = 20 to 4×3 = 12 (40% reduction in
  #   per-species effective parameters) and should bring p_loo back into
  #   the 200-300 range while keeping enough flexibility to capture the
  #   mass × temperature curvature DHARMa flagged in Acipenser.
  #   k = 3 on temperature_c: enough to capture a thermal optimum.
  #
  # NB: like fit_gamm, k values are hard-coded into the formula because
  # mgcv::interpret.gam() can't reliably resolve symbols from a {targets}
  # worker process.
  #
  # We use t2() rather than te(). brms only supports t2() tensor product
  # smooths (te()/ti() error out with "not yet implemented in brms").
  # Practical difference (Wood 2017 §5.6.3): t2() decomposes the smooth
  # into orthogonal main-effect + interaction components and uses a single
  # smoothness parameter per dimension, while te() uses a separate
  # smoothness parameter per marginal basis. For prediction the difference
  # is small; t2() is slightly more conservative against over-fitting in
  # one dimension at the expense of the other, which suits our use case
  # (data are unevenly distributed across the mass × temperature plane,
  # especially for green sturgeon adults).

  formula <- brms::bf(
    log(met_j_per_day) | weights(n) ~
      1 +
      # Species-specific 2D mass × temperature surface. Replaces the
      # additive `s(log(mass_g), by=species) + s(temperature_c, by=species)`.
      t2(log(mass_g), temperature_c, by = species, k = c(4, 3)) +

      # Species-specific 1D smooth on swim speed. Replaces the unmotivated
      # sqrt(swimspeed_bls) parametric term. k = 4 is conservative — most
      # strata have few non-zero velocity observations and we don't want
      # to over-fit a 1D shape on what is effectively binary data plus a
      # short tail. bs = "cr" extrapolates smoothly beyond the data range,
      # which matters for the green sturgeon adult predictions.
      s(swimspeed_bls, by = species, bs = "cr", k = 4) +

      # species x life stage offsets in intercept and mass slope — same as
      # fit_gamm.
      (1 + log(mass_g) | species:life_stage_op) +
      # study-level random intercept + mass slope.
      (1 + log(mass_g) | study),
    # Distributional sigma — matches fit_gamm so the LOO comparison stays
    # honest (same likelihood structure, only the mean form differs).
    sigma ~ life_stage_op
  )

  priors <- c(
    brms::prior(normal(8, 3),         class = "Intercept"),

    # Linear coefficients (no parametric main-effect terms in this formula
    # other than the implicit species main effects from the `by =` smooths
    # — included as a fallback in case brms generates any "b" parameters).
    brms::prior(normal(0, 1),         class = "b"),

    # Smoothness penalty on every smooth term (t2 + s). Tightened from
    # exponential(2) to exponential(3) in response to the k = c(5, 4)
    # overfit. A stronger prior on the smooth SDs pushes the surface
    # toward less wiggliness when the data don't strongly demand
    # curvature, which combined with the k reduction should keep the
    # tensor model well-regularized.
    brms::prior(exponential(3),       class = "sds"),

    brms::prior(exponential(1),       class = "sd"),

    # Distributional sigma priors on the log link — match fit_gamm so the
    # LOO comparison is on the same prior basis. See fit_gamm.R for the
    # rationale for normal(-1.5, 1) on the intercept and normal(0, 0.5)
    # on the stage contrasts.
    brms::prior(normal(-1.5, 1),      class = "Intercept", dpar = "sigma"),
    brms::prior(normal(0, 0.5),       class = "b",         dpar = "sigma"),

    brms::prior(gamma(2, 0.1),        class = "nu")
  )

  args <- list(
    formula = formula,
    data    = data,
    # student-t to match the refit family of fit_gamm — required for a
    # fair LOO comparison (same likelihood, different mean structure).
    family  = brms::student(),
    prior   = priors,
    chains  = 2,
    iter    = 4000,
    warmup  = 1000,
    cores   = 2,
    seed    = 42,
    save_pars = brms::save_pars(group = c("species:life_stage_op", "study")),
    # max_treedepth 13: matches fit_gamm. The tensor smooth has a more
    # complex geometry than the additive form (the smoothness parameters
    # interact through the product basis) so we may still see some
    # treedepth saturation. If the convergence_tbl reports it for this
    # fit, bump to 14.
    control = list(adapt_delta = 0.99, max_treedepth = 13),
    refresh = 200
  )

  if (requireNamespace("cmdstanr", quietly = TRUE)) {
    args$backend <- "cmdstanr"
  }
  if (!is.null(file)) {
    args$file <- file
    args$file_refit <- "on_change"
  }

  do.call(brms::brm, args)
}
