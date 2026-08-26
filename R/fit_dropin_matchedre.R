# R/fit_dropin_matchedre.R ---------------------------------------------------
#
# VARIANT FIT — do not replace fit_dropin_brms() with this.
#
# Purpose: test the manuscript's central methodological claim, which is
# currently false as written:
#
#   "...three hierarchical Bayesian models ... that share a common likelihood,
#    random-effect structure, priors, and observation weighting, and differ
#    only in how their mean structure represents the dependence of metabolic
#    rate on mass, temperature, and swim speed."
#
# In fact the three fits do NOT share a random-effect structure:
#
#   fit_dropin     (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c
#                     || species:life_stage_op)   <- 5 uncorrelated RE slopes
#   fit_gamm       (1 + log(mass_g) | species:life_stage_op)
#   fit_gamm_te    (1 + log(mass_g) | species:life_stage_op)
#
# The parametric model uniquely carries stratum-level random slopes on
# temperature, swim speed and the interaction. From
# output/diagnostics/random_effect_variance.csv, the swim-speed one is the
# LARGEST random-effect sd in the model:
#
#   sd_species:life_stage_op__swimspeed_bls  0.912  [0.549, 1.797]
#   sd_study__Intercept                      0.572  [0.330, 0.925]
#
# Under leave-study-out CV every species:life_stage_op level remains in the
# training set, so that structure transfers to a held-out study intact, while
# the GAMMs must carry the whole velocity response in a single global
# sqrt(swimspeed_bls) term or a species-level smooth with no stratum
# adjustment. That is a live alternative explanation for the grouped-CV
# result, and it runs opposite to the paper's "parsimony transfers" reading.
#
# This fit is fit_dropin with the RE structure cut down to match the GAMMs.
# EVERYTHING else — likelihood, priors, weights, sigma sub-model, sampler
# settings, seed — is identical to fit_dropin_brms(), so the comparison
# isolates the random-effect structure.
#
# Interpretation of the outcome:
#   * Still beats GAMM-te under grouped CV  -> the paper's claim survives and
#     is now actually demonstrated rather than asserted. Report this fit as
#     the like-for-like comparison and keep fit_dropin as the primary.
#   * Advantage shrinks or reverses         -> the finding is real but
#     different, and arguably more interesting: WHERE flexibility sits matters
#     more than how much there is. Stratum-level flexibility transfers across
#     studies; study-level flexibility does not. Rewrite the Discussion around
#     that.
#
# Cost: ~4 h for the fit, ~1.5 d for its grouped k-fold.
# ----------------------------------------------------------------------------

#' Parametric drop-in fit with the GAMMs' random-effect structure.
#'
#' Identical to fit_dropin_brms() except that the species:life_stage_op
#' grouping carries only a correlated intercept + log-mass slope, matching
#' fit_gamm_brms() and fit_gamm_te_brms().
#'
#' @param data Tibble from load_focal_data().
#' @param file brms file cache stem (no extension), or NULL for no caching.
#' @return brmsfit.
fit_dropin_matchedre_brms <- function(data, file = NULL) {

  data$log_mass <- log(data$mass_g)
  data$temp_c   <- data$temperature_c

  formula <- brms::bf(
    log(met_j_per_day) | weights(n) ~
      1 +
      log_mass + temp_c + swimspeed_bls + log_mass:temp_c +
      # THE ONLY CHANGE vs fit_dropin_brms(): intercept + log-mass slope only,
      # correlated, exactly as in fit_gamm_brms() / fit_gamm_te_brms().
      (1 + log_mass | species:life_stage_op) +
      (1 + log_mass | study),
    sigma ~ life_stage_op
  )

  # Priors are copied verbatim from fit_dropin_brms(). The `class = "sd"`
  # prior still applies; it simply governs fewer sd parameters now.
  priors <- c(
    brms::prior(normal(4, 3),         class = "Intercept"),
    brms::prior(normal(0.75, 0.25),   class = "b", coef = "log_mass"),
    brms::prior(normal(0.06, 0.05),   class = "b", coef = "temp_c"),
    brms::prior(normal(0.05, 0.10),   class = "b", coef = "swimspeed_bls"),
    brms::prior(normal(0, 0.05),      class = "b", coef = "log_mass:temp_c"),
    brms::prior(normal(0, 1),         class = "b"),
    brms::prior(exponential(1),       class = "sd"),
    brms::prior(normal(-1.5, 1),      class = "Intercept", dpar = "sigma"),
    brms::prior(normal(0, 0.5),       class = "b",         dpar = "sigma"),
    brms::prior(gamma(2, 0.1),        class = "nu")
  )

  args <- list(
    formula = formula,
    data    = data,
    family  = brms::student(),
    prior   = priors,
    chains  = 2,
    iter    = 4000,
    warmup  = 1000,
    cores   = 2,
    seed    = 42,
    save_pars = brms::save_pars(group = c("species:life_stage_op", "study")),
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
