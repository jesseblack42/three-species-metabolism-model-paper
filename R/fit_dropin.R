# R/fit_dropin.R ------------------------------------------------------------
#
# Secondary statistical model: a parametric Wisconsin-compatible form fit
# within the same hierarchical structure as the primary GAMM. The point is
# to produce a small table of coefficients that an ABM modeler can drop
# into FHAST / InSALMO / FB4 / any Wisconsin-style bioenergetic engine.
#
# Functional form (per species x life stage):
#
#   log(MR) = log(A) + B * log(mass)
#                    + C * temperature
#                    + D * v
#                    + gamma * log(mass) * temperature
#
# which on the natural scale is:
#
#   MR = A * mass^B * exp(C * T) * exp(D * v) * exp(gamma * log(mass) * T)
#
# When gamma = 0 this reduces to the classical Wisconsin form
# (A * m^B * exp(C T) * exp(D v)). We fit gamma as a free parameter so the
# model can fall back to classical WI for species/stages that don't need
# the interaction (Steelhead is the candidate based on the original
# dredge results).
#
# Each coefficient {log A, B, C, D, gamma} is a species x life-stage
# random effect, so they partial-pool across stages within a species and
# across species through the hierarchy. This solves the data-poor stage
# problem (e.g., green sturgeon adult) without ad-hoc parameter borrowing.
# ----------------------------------------------------------------------------

#' Fit the Wisconsin-compatible parametric form.
#'
#' @param data  Tibble from load_focal_data().
#' @param file  Optional cache path for brms.
#' @return A brmsfit object.
fit_dropin_brms <- function(data, file = NULL) {
  stopifnot(is.data.frame(data))
  # fish_id dropped from required columns and the RE structure in this
  # revision — see fit_gamm.R header for the data-availability rationale.
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "n")]
  ), , drop = FALSE]

  data$species       <- factor(data$species)
  data$life_stage_op <- factor(data$life_stage_op)
  data$study         <- factor(data$study)

  # Pre-compute log_mass and a centered temperature to make priors easier
  # to set and convergence cleaner. We will report coefficients on the
  # *original* scale (uncenter post-hoc in summarize_dropin_coefs()).
  data$log_mass <- log(data$mass_g)
  data$temp_c   <- data$temperature_c        # keep an alias

  formula <- brms::bf(
    log(met_j_per_day) | weights(n) ~
      1 +
      log_mass + temp_c + swimspeed_bls + log_mass:temp_c +
      # species x life-stage: random effect on every coefficient, but
      # UNCORRELATED across coefficients (`||` rather than `|`). With only
      # 8 strata the data cannot identify the 10 cross-correlations of a
      # 5-coefficient covariance matrix; the previous run found every
      # cor(.,.) sitting at CI ~[-0.7, 0.8], which is the sampler reporting
      # "I have no information here." Estimating those nuisance parameters
      # was driving the divergent transitions and treedepth overflows.
      # Per-stratum coefficient estimates are unaffected by dropping the
      # cross-correlations; sampler efficiency improves substantially.
      (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c || species:life_stage_op) +
      # study: 33 levels, intercept x log_mass correlation IS identifiable
      # and biologically meaningful (high-baseline studies may have
      # systematically different mass scaling), so keep the `|`.
      (1 + log_mass | study),
    # Distributional sigma by life stage. Addresses the S-bow in the
    # previous run's DHARMa uniform-QQ for this fit (residuals heavier in
    # the tails than a single sigma can accommodate) and the parr-mean
    # mismatch in the PPC-by-stage panel.
    sigma ~ life_stage_op
  )

  priors <- c(
    # log A: intercept of log(J/day) at mass=1g, T=0, v=0 (extrapolated).
    # Anchored loosely at 4 (~50 J/day at 1g, 0C, 0 BL/s) with wide SD.
    brms::prior(normal(4, 3),         class = "Intercept"),

    # Kleiber prior on B (log_mass slope): centered at 0.75 with SD 0.25
    # — informative but admits 0.5 to 1.0 easily.
    brms::prior(normal(0.75, 0.25),   class = "b", coef = "log_mass"),

    # Temperature slope C: typical Wisconsin values 0.04-0.10 per C.
    brms::prior(normal(0.06, 0.05),   class = "b", coef = "temp_c"),

    # Swim-speed slope D: typical Wisconsin values 0.03-0.20 per BL/s.
    brms::prior(normal(0.05, 0.10),   class = "b", coef = "swimspeed_bls"),

    # Mass x temperature interaction: small magnitude expected.
    brms::prior(normal(0, 0.05),      class = "b", coef = "log_mass:temp_c"),

    # Fallback prior for any other "b" coefficient that might appear
    # (e.g., if brms parameterizes the interaction differently).
    brms::prior(normal(0, 1),         class = "b"),

    # Random-effect SDs: regularize.
    brms::prior(exponential(1),       class = "sd"),

    # Distributional sigma priors on the log link (see fit_gamm.R for the
    # rationale). Same priors across the three Bayesian fits so the LOO
    # comparison is on the same prior basis for the dispersion model.
    brms::prior(normal(-1.5, 1),      class = "Intercept", dpar = "sigma"),
    brms::prior(normal(0, 0.5),       class = "b",         dpar = "sigma"),

    # Degrees of freedom on the student-t likelihood (see fit_gamm.R for
    # the rationale). Default gamma(2, 0.1) lets the data choose between
    # heavy tails (small nu) and effectively gaussian (large nu).
    brms::prior(gamma(2, 0.1),        class = "nu")
  )

  args <- list(
    formula = formula,
    data    = data,
    # Switched from gaussian() to student() based on PPC density-overlay
    # diagnostic: the previous Gaussian fit visibly underestimated the
    # peakedness of the observed log(MR) distribution around log(MR) ~ 7,
    # i.e. the residuals are sharper-centered and heavier-tailed than
    # gaussian. student-t with a free nu generalizes gaussian (nu -> Inf)
    # and lets the data adjudicate.
    family  = brms::student(),
    prior   = priors,
    chains  = 2,
    # iter bumped 3000 -> 4000. Same reasoning as fit_gamm: with treedepth
    # freed the sampler is cheaper per iter, so we can take more draws at
    # similar wall-clock for better Bulk_ESS / Tail_ESS.
    iter    = 4000,
    warmup  = 1000,
    cores   = 2,
    seed    = 42,
    # Keep species:life_stage_op (needed by summarize_dropin_coefs() /
    # coef()) and study (kept for diagnostic inspection). study:fish_id was
    # dropped from the formula in this revision (see file header), so the
    # previous save_pars exclusion of fish_id is no longer needed.
    save_pars = brms::save_pars(group = c("species:life_stage_op", "study")),
    # max_treedepth bumped 10 -> 13. Same finding as fit_gamm: every post-
    # warmup transition was saturating depth 10, throttling sampler
    # efficiency (min_bulk_ess = 81, min_tail_ess = 64 — way below the 400
    # target). 13 = up to 8192 leapfrog steps per iter so the geometry can
    # stretch as needed.
    control = list(adapt_delta = 0.99, max_treedepth = 13),
    refresh = 200
  )

  if (requireNamespace("cmdstanr", quietly = TRUE)) {
    args$backend <- "cmdstanr"
  }
  if (!is.null(file)) {
    args$file <- file
    # See fit_gamm.R for why this is critical. Without "on_change", brms
    # silently reuses cached fits even when the formula/family/iter spec
    # has changed.
    args$file_refit <- "on_change"
  }

  do.call(brms::brm, args)
}

# ----------------------------------------------------------------------------
# Post-hoc: extract a species x life-stage coefficient table for the paper.
# Each row is one (species, life-stage) combination; columns are A, B, C, D,
# gamma, plus their posterior medians and 95% credible intervals.
# ----------------------------------------------------------------------------

#' Summarize drop-in fit as a species x life-stage coefficient table.
#'
#' Combines the population-level coefficients with the group-level deviations
#' to give a deployable per-stratum parameter set, in wide format (one row
#' per stratum, columns A/B/C/D/gamma with point estimates + 95% CIs), plus
#' data-coverage diagnostic columns and flags that ABM modelers should attend
#' to when choosing whether to use these coefficients verbatim or substitute
#' a more conservative fallback.
#'
#' Flags:
#'   data_poor_v  TRUE if the velocity slope (D) is essentially uninformed by
#'                the within-stratum data — operationalized as Est.Error on
#'                swimspeed_bls > `v_se_threshold` (default 0.5). When TRUE,
#'                the central estimate has effectively reverted to the
#'                prior + cross-stratum pooled value, and downstream ABM
#'                users should treat the velocity dependence as suspect.
#'   data_thin    TRUE if n_obs < `n_thin_threshold` (default 30).
#'   v_at_zero_only TRUE if every velocity observation in the stratum is 0
#'                (i.e., no swimming data at all — the velocity slope is
#'                purely an extrapolation).
#'   aerobic_v_max_bls Max swim speed (BL/s) actually observed in the stratum,
#'                helps users decide whether a Wisconsin-form extrapolation to
#'                v > v_max is defensible or whether anaerobic costs are likely
#'                kicking in beyond this point.
#'
#' @param fit               A brmsfit from fit_dropin_brms().
#' @param data              The focal_data tibble that was fit (used to compute
#'                          n_obs, velocity coverage, etc.). If NULL, falls back
#'                          to `fit$data` (which brms stores by default).
#' @param v_se_threshold    Numeric; Est.Error cutoff above which the velocity
#'                          slope is flagged as data-poor.
#' @param n_thin_threshold  Integer; n_obs cutoff below which the stratum is
#'                          flagged as data-thin.
#' @return A tibble with one row per (species, life_stage_op) combination.
summarize_dropin_coefs <- function(fit,
                                   data              = NULL,
                                   v_se_threshold    = 0.5,
                                   n_thin_threshold  = 30) {
  stopifnot(inherits(fit, "brmsfit"))

  # `coef()` returns posterior summaries of population + group-level
  # deviations summed: exactly the per-stratum coefficients we want.
  # NB: coef() is a base-R S3 generic; brms provides the coef.brmsfit
  # method but does not export a qualified `brms::coef`.
  cf <- coef(fit, summary = TRUE)[["species:life_stage_op"]]

  # cf is a 3-d array [stratum, summary_stat, coef]. Build a long tibble,
  # then pivot to wide.
  strata <- rownames(cf)
  coefs  <- dimnames(cf)[[3]]

  long <- expand.grid(stratum = strata, coef = coefs, stringsAsFactors = FALSE)
  long$Estimate  <- mapply(function(s, c) cf[s, "Estimate",  c], long$stratum, long$coef)
  long$Est.Error <- mapply(function(s, c) cf[s, "Est.Error", c], long$stratum, long$coef)
  long$Q2.5      <- mapply(function(s, c) cf[s, "Q2.5",      c], long$stratum, long$coef)
  long$Q97.5     <- mapply(function(s, c) cf[s, "Q97.5",     c], long$stratum, long$coef)
  long <- tibble::as_tibble(long)

  # Pivot to wide: one row per stratum, four columns per coefficient
  # (estimate, SE, lower CI, upper CI). Use a stable column-name convention.
  wide <- tidyr::pivot_wider(
    long,
    names_from  = coef,
    values_from = c(Estimate, Est.Error, Q2.5, Q97.5),
    names_glue  = "{coef}_{.value}"
  )

  # Data: needed both for the species/life_stage lookup and the coverage
  # stats. Fall back to fit$data if not supplied.
  if (is.null(data)) {
    data <- fit$data
  }

  # Build per-stratum coverage AND lookup in one pass. The brms stratum
  # string is paste(species, life_stage_op, sep = "_"), but life_stage
  # itself can contain underscores ("SW_intolerant", "SW_tolerant"), so
  # any string-parse approach is fragile. Instead we construct the lookup
  # key from the actual (species, life_stage_op) combinations in the data,
  # which is guaranteed to match what brms used.
  strata_df <- unique(data[, c("species", "life_stage_op")])
  cov <- do.call(rbind, lapply(seq_len(nrow(strata_df)), function(i) {
    sp <- as.character(strata_df$species[i])
    ls <- as.character(strata_df$life_stage_op[i])
    sub <- data[data$species == sp & data$life_stage_op == ls, ]
    data.frame(
      stratum          = paste(sp, ls, sep = "_"),
      species          = sp,
      life_stage       = ls,
      n_obs            = nrow(sub),
      n_at_zero        = sum(sub$swimspeed_bls == 0, na.rm = TRUE),
      v_max_bls        = max(sub$swimspeed_bls, na.rm = TRUE),
      v_min_bls        = min(sub$swimspeed_bls, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))

  # Merge by stratum key (the unique paste of species + life_stage) — this
  # gives us species and life_stage as proper, correctly-split columns
  # alongside the coverage stats, without any string parsing.
  wide <- merge(wide, cov, by = "stratum", all.x = TRUE, sort = FALSE)

  # Flags
  wide$data_poor_v    <- wide$swimspeed_bls_Est.Error > v_se_threshold
  wide$data_thin      <- wide$n_obs < n_thin_threshold
  wide$v_at_zero_only <- wide$v_max_bls == 0
  wide$aerobic_v_max_bls <- wide$v_max_bls  # alias for clarity in ABM context

  # Human-readable note column summarizing any flags raised
  wide$note <- mapply(function(dp, dt, vz) {
    msgs <- c()
    if (isTRUE(dp)) msgs <- c(msgs, "velocity slope uninformed (data-poor); use cautiously")
    if (isTRUE(dt)) msgs <- c(msgs, "stratum is data-thin")
    if (isTRUE(vz)) msgs <- c(msgs, "no non-zero velocity observations; v-dependence is extrapolation")
    if (length(msgs) == 0) "" else paste(msgs, collapse = "; ")
  }, wide$data_poor_v, wide$data_thin, wide$v_at_zero_only)

  # Reorder columns: stratum identifiers first, then coefficients, then flags
  coef_cols <- unlist(lapply(coefs, function(co) {
    paste0(co, "_", c("Estimate", "Est.Error", "Q2.5", "Q97.5"))
  }))
  out <- wide[, c(
    "species", "life_stage", "stratum",
    coef_cols,
    "n_obs", "n_at_zero", "v_min_bls", "v_max_bls", "aerobic_v_max_bls",
    "data_poor_v", "data_thin", "v_at_zero_only",
    "note"
  )]
  tibble::as_tibble(out)
}
