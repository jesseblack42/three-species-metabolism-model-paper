# R/fit_glmmTMB.R -----------------------------------------------------------
#
# Frequentist sensitivity check of the drop-in parametric model. Reviewer
# 2 (or a future round) may want frequentist results alongside Bayesian.
# Same formula as fit_dropin_brms() so coefficients are directly comparable.
#
# We use glmmTMB rather than lme4::lmer because (a) glmmTMB handles weights
# more cleanly and (b) Gamma(link="log") is a one-line family swap if we
# want to drop the lognormal-residual assumption later.
# ----------------------------------------------------------------------------

#' Fit the drop-in parametric form with glmmTMB.
#'
#' @param data Tibble from load_focal_data().
#' @return A glmmTMB fit object.
fit_dropin_glmmTMB <- function(data) {
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "n")]
  ), , drop = FALSE]

  data$species       <- factor(data$species)
  data$life_stage_op <- factor(data$life_stage_op)
  data$study         <- factor(data$study)
  data$log_mass      <- log(data$mass_g)
  data$temp_c        <- data$temperature_c

  glmmTMB::glmmTMB(
    log(met_j_per_day) ~
      log_mass + temp_c + swimspeed_bls + log_mass:temp_c +
      (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c | species:life_stage_op) +
      (1 + log_mass | study),
    data    = data,
    weights = n,
    family  = stats::gaussian(),
    REML    = TRUE
  )
}

#' Sensitivity: same model but with Gamma(link="log") family on raw response.
#' Useful for checking that the lognormal-residual assumption isn't driving
#' the results.
fit_dropin_glmmTMB_gamma <- function(data) {
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "n")]
  ), , drop = FALSE]

  data$species       <- factor(data$species)
  data$life_stage_op <- factor(data$life_stage_op)
  data$study         <- factor(data$study)
  data$log_mass      <- log(data$mass_g)
  data$temp_c        <- data$temperature_c

  glmmTMB::glmmTMB(
    met_j_per_day ~
      log_mass + temp_c + swimspeed_bls + log_mass:temp_c +
      (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c | species:life_stage_op) +
      (1 + log_mass | study),
    data    = data,
    weights = n,
    family  = Gamma(link = "log"),
    REML    = FALSE
  )
}

