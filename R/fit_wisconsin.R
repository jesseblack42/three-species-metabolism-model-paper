# R/fit_wisconsin.R ---------------------------------------------------------
#
# Reproducible Wisconsin model fit per species.
#
# Wisconsin form (natural scale):
#   MR(J/day) = A * mass_g^B * exp(C * temperature_c) * exp(D * swimspeed_bls)
#
# Linearizing on the log scale:
#   log(MR) = log(A) + B * log(mass_g) + C * temperature_c + D * swimspeed_bls
#
# We fit on the LOG SCALE using weighted OLS via lm(), then recover A as
# exp(intercept). This is mathematically equivalent to the Wisconsin form
# for prediction and has two practical advantages over nls() on the
# natural scale:
#
#   1. It always converges. The original nls fit silently failed for
#      green sturgeon because the salmonid-tuned starting values
#      (A = 100, B = 0.8, ...) were ~10x off for GS metabolic-rate
#      magnitudes, and nls wandered off into a bad region. Log-OLS has
#      no starting-value problem.
#   2. The original "weights = n / MR^2" structure on the natural scale
#      is a heteroscedasticity correction that approximately becomes
#      "weights = n" on the log scale (assuming MR is approximately
#      log-normally distributed, which is the standard assumption for
#      respirometry data). The new weighting is therefore conceptually
#      consistent with the original.
#
# Trade-off: the OLS objective on log scale differs from the weighted-nls
# objective on natural scale. Coefficient estimates will differ slightly
# even for species where both methods converge. We document this in the
# Methods section of the manuscript.
# ----------------------------------------------------------------------------

#' Fit the Wisconsin model per species (no random effects — matches the
#' original analysis structure) and return a named list with one fit per
#' species, plus bootstrap CIs.
#'
#' @param data      Tibble from load_focal_data().
#' @param n_boot    Bootstrap replicates for CIs.
#' @param seed      For reproducibility.
#' @return Named list keyed by species (Latin name). Each element is a
#'         list(fit, boot, n) where `fit` is an lm object on log scale and
#'         the prediction wrapper is in predict_wisconsin().
fit_wisconsin <- function(data, n_boot = 2000, seed = 42) {
  set.seed(seed)

  out <- list()
  for (sp in unique(data$species)) {
    df_sp <- data[data$species == sp, ]
    df_sp <- df_sp[stats::complete.cases(
      df_sp[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls", "n")]
    ), ]
    df_sp <- df_sp[df_sp$met_j_per_day > 0 & df_sp$mass_g > 0, ]
    if (nrow(df_sp) < 20) {
      warning(sprintf("Skipping %s: only %d rows", sp, nrow(df_sp)))
      next
    }

    df_sp$log_mr   <- log(df_sp$met_j_per_day)
    df_sp$log_mass <- log(df_sp$mass_g)

    fit <- tryCatch(
      stats::lm(log_mr ~ log_mass + temperature_c + swimspeed_bls,
                 data    = df_sp,
                 weights = df_sp$n),
      error = function(e) {
        warning(sprintf("lm failed for %s: %s", sp, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(fit)) next

    # Convert lm coefficients to Wisconsin (A, B, C, D) for downstream use.
    cf <- stats::coef(fit)
    wi_coef <- c(
      A = unname(exp(cf["(Intercept)"])),
      B = unname(cf["log_mass"]),
      C = unname(cf["temperature_c"]),
      D = unname(cf["swimspeed_bls"])
    )

    # Bootstrap on log-scale lm. Each iteration: resample rows with
    # replacement, refit lm, exponentiate intercept, collect (A, B, C, D).
    boot <- tryCatch({
      boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = 4,
                          dimnames = list(NULL, c("A","B","C","D")))
      for (k in seq_len(n_boot)) {
        idx <- sample.int(nrow(df_sp), replace = TRUE)
        d_k <- df_sp[idx, ]
        fit_k <- stats::lm(log_mr ~ log_mass + temperature_c + swimspeed_bls,
                            data = d_k, weights = d_k$n)
        ck <- stats::coef(fit_k)
        boot_mat[k, ] <- c(exp(ck["(Intercept)"]), ck["log_mass"],
                            ck["temperature_c"], ck["swimspeed_bls"])
      }
      list(coefboot = boot_mat,
           estiboot = wi_coef)
    }, error = function(e) {
      warning(sprintf("bootstrap failed for %s: %s", sp, conditionMessage(e)))
      NULL
    })

    out[[sp]] <- list(fit = fit, wi_coef = wi_coef, boot = boot,
                       n = nrow(df_sp))
  }
  out
}

#' Tidy summary of Wisconsin fits across species (A, B, C, D on natural scale).
#' Useful for the response letter and the supplement.
summarize_wisconsin <- function(fit_wi_list) {
  do.call(rbind, lapply(names(fit_wi_list), function(sp) {
    obj <- fit_wi_list[[sp]]
    # Point estimates on Wisconsin (natural) scale, computed in fit_wisconsin
    wi <- obj$wi_coef
    # 95% CI from the bootstrap on natural-scale coefficients
    if (!is.null(obj$boot)) {
      ci <- t(apply(obj$boot$coefboot, 2, stats::quantile,
                    probs = c(0.025, 0.975), na.rm = TRUE))
      se <- apply(obj$boot$coefboot, 2, stats::sd, na.rm = TRUE)
    } else {
      ci <- matrix(NA, nrow = 4, ncol = 2,
                    dimnames = list(c("A","B","C","D"), c("2.5%","97.5%")))
      se <- rep(NA_real_, 4)
    }
    data.frame(
      species  = sp,
      param    = c("A", "B", "C", "D"),
      estimate = c(wi["A"], wi["B"], wi["C"], wi["D"]),
      std_err  = se,
      ci_lo    = ci[, 1],
      ci_hi    = ci[, 2],
      n        = obj$n,
      stringsAsFactors = FALSE
    )
  }))
}
