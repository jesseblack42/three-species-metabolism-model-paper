# R/fit_gamm.R --------------------------------------------------------------
#
# Primary statistical model: hierarchical Bayesian GAMM with species- and
# life-stage-specific smooths on mass and temperature. Random effects for
# study (intercept + mass slope) and species × life-stage (intercept +
# mass slope). Distributional sigma is a function of life stage.
#
# Revision changes (in response to Reviewer 1):
#   * Dropped (1 | study:fish_id). `author_fishid` is unavailable for ~46%
#     of rows and absent for 37 of 59 studies (63%), so the fish-within-
#     study random intercept is not identifiable across the dataset. The
#     placeholder lumping in load_data.R was assigning every row from
#     fish_id-less studies to a single synthetic "fish", which inflated
#     p_loo and pareto-k without contributing any usable variance estimate
#     (sd ~0.01-0.04 vs residual sigma ~0.18-0.21).
#   * Added distributional sigma ~ life_stage_op. The earlier diagnostic
#     ppc-by-stage panels showed T(y) for parr sitting at the edge of
#     T(y_rep), and per-stratum mean PE ranged from -56% (Chinook parr)
#     to +103% (Steelhead adult), evidence that residual variance differs
#     across life stages and a pooled sigma is too restrictive.
#
# This is the model that produces the headline accuracy figures and the
# Figs 2/4/5 confidence intervals. It is intentionally flexible — the
# "wiggliness" the user wants is encoded as splines on log(mass) and
# temperature, with species-specific shapes.
#
# Companion model in R/fit_dropin.R fits a Wisconsin-compatible parametric
# form within the same hierarchical structure for direct deployment in
# agent-based bioenergetic frameworks (FHAST, InSALMO, FB4).
# fit_gamm_te.R fits a tensor-product variant of this same model as a
# sensitivity check on the additive (mass + temperature) decomposition.
# ----------------------------------------------------------------------------

#' Fit the primary hierarchical GAMM.
#'
#' @param data  Tibble returned by load_focal_data().
#' @param file  Optional cache path. If supplied, brms will reuse the saved
#'              fit rather than re-sampling (so `tar_make()` is fast on reruns).
#' @return A brmsfit object.
fit_gamm_brms <- function(data, file = NULL) {
  stopifnot(is.data.frame(data))
  stopifnot(all(c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
                  "species", "life_stage_op", "study", "n")
                %in% names(data)))

  # Drop rows with NA in any model variable. fish_id is no longer required
  # (see the file header for the data-availability rationale).
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "n")]
  ), , drop = FALSE]

  # Make species and life-stage factors with explicit, stable level orderings.
  data$species       <- factor(data$species)
  data$life_stage_op <- factor(data$life_stage_op)
  data$study         <- factor(data$study)

  # Choose smooth basis dimensions conservatively.
  # k=7 on log(mass) gives enough flexibility to capture ontogenetic curvature
  # without over-fitting. k=5 on temperature is enough for a thermal optimum.
  # Use cubic regression splines (bs="cr"); they extrapolate more smoothly
  # than thin-plate splines outside the data range, which matters for the
  # green sturgeon adult extrapolation.
  #
  # NB: k values are hard-coded into the formula below (rather than referenced
  # via local variables) because brms passes the formula through
  # mgcv::interpret.gam(), which does not reliably resolve symbols in the
  # calling environment when run inside a {targets} worker process. Hard-coding
  # avoids the "object 'k_mass' not found" error at sampling time.

  formula <- brms::bf(
    log(met_j_per_day) | weights(n) ~
      1 +
      s(log(mass_g),     by = species, bs = "cr", k = 7) +
      s(temperature_c,   by = species, bs = "cr", k = 5) +
      sqrt(swimspeed_bls) +
      # species x life stage offsets in intercept and mass slope (parametric
      # correction on top of the spline shapes).
      (1 + log(mass_g) | species:life_stage_op) +
      # study-level random effects: intercept + mass slope (the Kleiber
      # exponent is what varies most across methodologies)
      (1 + log(mass_g) | study),
    # Distributional sigma: lets residual variance differ by life stage.
    # The default link is log, so the prior below is on the log scale.
    sigma ~ life_stage_op
  )

  priors <- c(
    # Population-level intercept: log(J/day) in our data spans ~0 to ~15,
    # so a normal(8, 3) prior covers the range with shrinkage at the extremes.
    brms::prior(normal(8, 3),         class = "Intercept"),

    # Fixed-effect slopes: weakly regularizing
    brms::prior(normal(0, 1),         class = "b"),

    # Smooth wiggliness penalty (sds = smooth standard deviation). The
    # exponential prior here favors smoothness when the data don't strongly
    # demand wiggliness.
    brms::prior(exponential(1),       class = "sds"),

    # Random-effect SDs: half-normal/exponential rather than the default
    # student_t(3,0,2.5) to enforce shrinkage on study- and stratum-level
    # variances.
    brms::prior(exponential(1),       class = "sd"),

    # Distributional sigma (log link). The reference life-stage's
    # log(sigma) prior is centred at -1.5 (≈ exp(-1.5) = 0.22, matching the
    # original pooled sigma estimate of 0.18-0.21) with SD 1, covering
    # roughly 0.08 to 0.6 on the natural scale. Contrast slopes get a
    # weaker normal(0, 0.5), so cross-stage differences are allowed but
    # shrunk toward zero when the data are ambivalent.
    brms::prior(normal(-1.5, 1),      class = "Intercept", dpar = "sigma"),
    brms::prior(normal(0, 0.5),       class = "b",         dpar = "sigma"),

    # Degrees of freedom on the student-t likelihood. The default
    # gamma(2, 0.1) prior on nu lets the data choose: small nu (heavy tails)
    # if there are real outliers, large nu (~gaussian) if not. This is the
    # brms default and a sensible non-committal choice.
    brms::prior(gamma(2, 0.1),        class = "nu")
  )

  args <- list(
    formula = formula,
    data    = data,
    # Switched from gaussian() to student() based on PPC diagnostics: the
    # gaussian fit underestimated the peakiness of the log(MR) distribution
    # around the modal value, suggesting heavier-than-normal tails. The
    # student-t family lets the data choose nu via the gamma(2, 0.1) prior:
    # if outliers really are gaussian, nu posterior pushes large; if there
    # are heavy tails, nu posterior settles low. Reverts to gaussian
    # behaviour in the large-nu limit, so this strictly generalizes the
    # previous likelihood.
    family  = brms::student(),
    prior   = priors,
    chains  = 2,
    # iter bumped 3000 -> 4000. With max_treedepth freed (see below) each
    # iteration is now cheaper because Stan no longer needs to take 2^10
    # = 1024 leapfrog steps every transition, so we can afford more draws
    # at similar wall-clock. Post-warmup draws: 2 chains x 3000 = 6000.
    iter    = 4000,
    warmup  = 1000,
    cores   = 2,
    seed    = 42,
    # Keep species:life_stage_op and study group-level draws so
    # coef()/predict() can still reconstruct per-stratum and per-study
    # estimates needed by pred_table, growth simulations, and Figs 2/4/5.
    # study:fish_id was dropped from the formula in this revision (see file
    # header), so the previous save_pars hack of excluding fish_id is no
    # longer necessary.
    save_pars = brms::save_pars(group = c("species:life_stage_op", "study")),
    # max_treedepth bumped 10 -> 13. The previous diagnostics showed every
    # single post-warmup transition (4000/4000) saturating treedepth = 10,
    # which is Stan's "this geometry needs longer paths than I'm allowed
    # to take" signal — efficiency was being throttled and ESS suffered
    # (min_bulk_ess = 50, min_tail_ess = 17, both well below the 400
    # threshold). 13 = 8192 max leapfrog steps per iter; the geometry can
    # now stretch as much as it needs to and we should recover normal ESS.
    control = list(adapt_delta = 0.99, max_treedepth = 13),
    refresh = 200
  )

  # Use cmdstanr if available (faster); fall back to rstan.
  if (requireNamespace("cmdstanr", quietly = TRUE)) {
    args$backend <- "cmdstanr"
  }

  if (!is.null(file)) {
    args$file <- file
    # CRITICAL: brms's file= cache defaults to file_refit = "never", which
    # means "load whatever's at this path, don't bother checking if the
    # model spec changed." That silently bypassed our family / iter /
    # max_treedepth edits in an earlier rerun — we got a cached gaussian
    # fit when we thought we'd refit with student-t. "on_change" tells
    # brms to compare the new model spec against the cached one and refit
    # if they differ.
    args$file_refit <- "on_change"
  }

  fit <- do.call(brms::brm, args)

  fit
}
