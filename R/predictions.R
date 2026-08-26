# R/predictions.R -----------------------------------------------------------
#
# Compute predictions, error metrics, and R^2 from the fitted hierarchical
# models. Distinguishes carefully between:
#
#  * Conditional predictions  : include study- and fish-level random effects
#                                (the in-sample fit; analogous to original
#                                paper's "GLMM" column in Fig 2)
#  * Marginal  predictions    : population-level only, random effects
#                                integrated/averaged out (the appropriate
#                                comparison with WI for a new fish in a
#                                new study; analogous to original paper's
#                                "GLMM + ARE" but done correctly)
#
# Error metric: log accuracy ratio (Tofallis 2015), median |log(y_hat/y)|
# per species x life_stage. Robust near zero, symmetric, invariant to
# response scale.
# ----------------------------------------------------------------------------

#' Build a long tibble of observations with conditional and marginal
#' predicted metabolic rates from each fitted model.
#'
#' @param fit_gamm    Fit from fit_gamm_brms().
#' @param fit_dropin  Fit from fit_dropin_brms().
#' @param fit_wi      Wisconsin nls fit (a named list per species; see
#'                    fit_wisconsin.R).
#' @param data        The data used to fit the models.
build_pred_table <- function(fit_gamm, fit_dropin, fit_wi, data) {
  # Drop rows that wouldn't have been in the fit. fish_id no longer required
  # — the (1 | study:fish_id) RE was dropped from all three fits in this
  # revision (see fit_gamm.R header for the data-availability rationale).
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "n")]
  ), , drop = FALSE]
  data$log_mass <- log(data$mass_g)
  data$temp_c   <- data$temperature_c

  # Conditional & marginal posterior predictive means from each Bayesian fit.
  #
  # "Conditional" here = conditional on species:life_stage_op AND study, but
  # marginal over study:fish_id. We exclude fish_id deliberately:
  #   (1) it's a within-study repeated-measures nuisance, not a deployment
  #       parameter (FHAST/InSALMO have no fish_id to condition on), and
  #   (2) fish_id group-level draws are not saved in the fit (see
  #       save_pars() in fit_gamm_brms / fit_dropin_brms) to keep posterior
  #       object size manageable.
  # The re_formula= here explicitly names the groups to condition on. Each
  # uses the same coefficient list as the original model formula so that
  # brms reconstructs the full hierarchical structure for those groups.
  re_gamm <- ~ (1 + log(mass_g) | species:life_stage_op) +
              (1 + log(mass_g) | study)
  re_drop <- ~ (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c ||
                species:life_stage_op) +
              (1 + log_mass | study)

  pred_gamm_cond <- brms::posterior_epred(fit_gamm,   newdata = data, re_formula = re_gamm)
  pred_gamm_marg <- brms::posterior_epred(fit_gamm,   newdata = data, re_formula = NA,
                                          allow_new_levels = TRUE)
  pred_drop_cond <- brms::posterior_epred(fit_dropin, newdata = data, re_formula = re_drop)
  pred_drop_marg <- brms::posterior_epred(fit_dropin, newdata = data, re_formula = NA,
                                          allow_new_levels = TRUE)

  # posterior_epred returns the expected value on the *response* scale of the
  # likelihood. Our likelihood is gaussian on log(MR), so these are the
  # expected value of log(MR). We exponentiate AFTER averaging over the
  # posterior (this gives the median of the posterior predictive distribution
  # of MR, which is the unbiased point estimate on natural scale).
  mr_gamm_cond <- exp(apply(pred_gamm_cond, 2, mean))
  mr_gamm_marg <- exp(apply(pred_gamm_marg, 2, mean))
  mr_drop_cond <- exp(apply(pred_drop_cond, 2, mean))
  mr_drop_marg <- exp(apply(pred_drop_marg, 2, mean))

  # 95% credible intervals on the natural scale (for plots).
  ci <- function(post) {
    exp(t(apply(post, 2, stats::quantile, probs = c(0.025, 0.5, 0.975))))
  }
  ci_gamm_cond <- ci(pred_gamm_cond); colnames(ci_gamm_cond) <- c("gamm_cond_lo", "gamm_cond_med", "gamm_cond_hi")
  ci_gamm_marg <- ci(pred_gamm_marg); colnames(ci_gamm_marg) <- c("gamm_marg_lo", "gamm_marg_med", "gamm_marg_hi")
  ci_drop_cond <- ci(pred_drop_cond); colnames(ci_drop_cond) <- c("drop_cond_lo", "drop_cond_med", "drop_cond_hi")
  ci_drop_marg <- ci(pred_drop_marg); colnames(ci_drop_marg) <- c("drop_marg_lo", "drop_marg_med", "drop_marg_hi")

  # Wisconsin model predictions: deterministic, per species.
  mr_wi <- predict_wisconsin(fit_wi, data)

  tibble::as_tibble(cbind(
    data,
    mr_gamm_cond = mr_gamm_cond,
    mr_gamm_marg = mr_gamm_marg,
    mr_drop_cond = mr_drop_cond,
    mr_drop_marg = mr_drop_marg,
    mr_wi        = mr_wi,
    ci_gamm_cond, ci_gamm_marg, ci_drop_cond, ci_drop_marg
  ))
}

#' Apply per-species Wisconsin model coefficients to predict MR (natural scale).
#'
#' fit_wisconsin() now stores fits as lm objects on the log scale, with the
#' Wisconsin natural-scale coefficients (A, B, C, D) recovered into
#' `fit_wi[[sp]]$wi_coef`. We apply the Wisconsin form directly so callers
#' get back MR in J/day:
#'   MR = A * mass_g^B * exp(C * temperature_c) * exp(D * swimspeed_bls)
#'
#' @param fit_wi  Named list (one element per species) from fit_wisconsin().
#' @param data    Data frame with species, mass_g, temperature_c, swimspeed_bls.
#' @return Numeric vector of predicted MR (same length as nrow(data)). NA for
#'         rows whose species isn't in fit_wi.
predict_wisconsin <- function(fit_wi, data) {
  out <- rep(NA_real_, nrow(data))
  for (sp in names(fit_wi)) {
    idx <- which(data$species == sp)
    if (length(idx) == 0) next
    wi <- fit_wi[[sp]]$wi_coef
    if (is.null(wi)) next
    A <- unname(wi["A"]); B <- unname(wi["B"])
    C <- unname(wi["C"]); D <- unname(wi["D"])
    out[idx] <- A * data$mass_g[idx]^B *
                 exp(C * data$temperature_c[idx]) *
                 exp(D * data$swimspeed_bls[idx])
  }
  out
}

# ----------------------------------------------------------------------------
# Error metrics
# ----------------------------------------------------------------------------

#' Log accuracy ratio (Tofallis 2015).
#' lar = log(y_hat / y). Symmetric, finite for any positive y_hat and y.
#' We report median |lar| per species x life_stage as the headline error
#' metric, instead of mean percent error. Percent error blows up near zero;
#' lar does not.
log_accuracy_ratio <- function(y_hat, y) log(y_hat / y)

#' Compute error metrics per (species, life_stage_op) for every model
#' prediction column in pred_table. Returns a tibble.
compute_error_metrics <- function(pred_table, data) {
  pt <- pred_table
  pt$lar_gamm_cond <- log_accuracy_ratio(pt$mr_gamm_cond, pt$met_j_per_day)
  pt$lar_gamm_marg <- log_accuracy_ratio(pt$mr_gamm_marg, pt$met_j_per_day)
  pt$lar_drop_cond <- log_accuracy_ratio(pt$mr_drop_cond, pt$met_j_per_day)
  pt$lar_drop_marg <- log_accuracy_ratio(pt$mr_drop_marg, pt$met_j_per_day)
  pt$lar_wi        <- log_accuracy_ratio(pt$mr_wi,        pt$met_j_per_day)

  # Also compute traditional percent error for back-comparison with
  # the original supplement.
  pe <- function(yh, y) 100 * (yh - y) / y
  pt$pe_gamm_cond <- pe(pt$mr_gamm_cond, pt$met_j_per_day)
  pt$pe_gamm_marg <- pe(pt$mr_gamm_marg, pt$met_j_per_day)
  pt$pe_drop_cond <- pe(pt$mr_drop_cond, pt$met_j_per_day)
  pt$pe_drop_marg <- pe(pt$mr_drop_marg, pt$met_j_per_day)
  pt$pe_wi        <- pe(pt$mr_wi,        pt$met_j_per_day)

  grouped <- dplyr::group_by(pt, common_name, life_stage_op)
  out <- dplyr::summarize(
    grouped,
    n_obs = dplyr::n(),

    med_abs_lar_gamm_cond = stats::median(abs(lar_gamm_cond), na.rm = TRUE),
    med_abs_lar_gamm_marg = stats::median(abs(lar_gamm_marg), na.rm = TRUE),
    med_abs_lar_drop_cond = stats::median(abs(lar_drop_cond), na.rm = TRUE),
    med_abs_lar_drop_marg = stats::median(abs(lar_drop_marg), na.rm = TRUE),
    med_abs_lar_wi        = stats::median(abs(lar_wi),        na.rm = TRUE),

    mean_pe_gamm_cond = mean(pe_gamm_cond, na.rm = TRUE),
    mean_pe_gamm_marg = mean(pe_gamm_marg, na.rm = TRUE),
    mean_pe_drop_cond = mean(pe_drop_cond, na.rm = TRUE),
    mean_pe_drop_marg = mean(pe_drop_marg, na.rm = TRUE),
    mean_pe_wi        = mean(pe_wi,        na.rm = TRUE),

    sd_pe_gamm_cond = stats::sd(pe_gamm_cond, na.rm = TRUE),
    sd_pe_gamm_marg = stats::sd(pe_gamm_marg, na.rm = TRUE),
    sd_pe_drop_cond = stats::sd(pe_drop_cond, na.rm = TRUE),
    sd_pe_drop_marg = stats::sd(pe_drop_marg, na.rm = TRUE),
    sd_pe_wi        = stats::sd(pe_wi,        na.rm = TRUE),
    .groups = "drop"
  )
  out
}

# ----------------------------------------------------------------------------
# R^2: marginal vs conditional (Reviewer 1's explicit request)
# ----------------------------------------------------------------------------

#' Bayes R^2, marginal (population-level) and conditional (including
#' random effects). Returns a named list.
#'
#' @param fit  A brmsfit object.
#' @param re_formula_cond  RE formula for the conditional R^2 calculation.
#'                         Excludes study:fish_id by default for both fit_gamm
#'                         and fit_dropin (fish_id deviations aren't saved).
#'                         The default uses an exists/inherits-style guess
#'                         that selects the right structure for each fit.
bayes_r2_marg_cond <- function(fit, re_formula_cond = NULL) {
  # Auto-pick the appropriate RE formula if the caller didn't override.
  if (is.null(re_formula_cond)) {
    fml_chr <- as.character(brms::brmsterms(fit$formula)$formula)
    fml_chr <- paste(fml_chr, collapse = " ")
    re_formula_cond <- if (grepl("temp_c", fml_chr) || grepl("log_mass", fml_chr)) {
      # drop-in parametric
      ~ (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c ||
          species:life_stage_op) +
        (1 + log_mass | study)
    } else {
      # GAMM
      ~ (1 + log(mass_g) | species:life_stage_op) +
        (1 + log(mass_g) | study)
    }
  }
  list(
    conditional = brms::bayes_R2(fit, re_formula = re_formula_cond,
                                  summary = TRUE, robust = TRUE),
    marginal    = brms::bayes_R2(fit, re_formula = NA,
                                  summary = TRUE, robust = TRUE)
  )
}
