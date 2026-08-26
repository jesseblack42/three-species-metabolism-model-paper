# R/diagnostics.R -----------------------------------------------------------
#
# Posterior diagnostics + residual checks for brms fits. Replaces the
# uninformative base::plot() and the dredge tables in the original code.
#
# Two layers:
#   diagnose_fit(): run all the brms-level diagnostics once per fit. Outputs
#     are stored in fit_diag_gamm / fit_diag_drop as a list.
#   summarize_*() / compare_*() / compute_dharma() / plot_*(): consume the
#     fit_diag lists and produce publication-ready tibbles and ggplot panels
#     that go straight into the supplement. These run cheap once the fit is
#     stored, so they don't trigger expensive re-fits when invalidated.
# ----------------------------------------------------------------------------

#' Run a battery of diagnostics on a brmsfit. Returns a named list of
#' results that can be saved as an RDS for downstream rendering.
#'
#' Checks:
#'   * R-hat / ESS for every parameter
#'   * pp_check (density overlay + scatter)
#'   * pp_check grouped by species and life stage
#'   * Bayes R^2 marginal vs conditional
#'   * LOO cross-validation
#'
#' @param fit         A brmsfit object.
#' @param data        Data used to fit (passed for consistency, unused here).
#' @param re_formula  Random-effect formula to condition predictions on. Pass
#'                    the same re_formula used by build_pred_table() so the
#'                    posterior-predictive checks are evaluated on the same
#'                    set of group-level effects we actually saved
#'                    (excludes study:fish_id, which is not in save_pars).
#'                    NA = population-level only (marginal).
#' Pick the right re_formula for LOO given which REs are in the fit.
#'
#' Post-revision the (1 | study:fish_id) term was dropped from all three
#' fits because fish_id is unavailable for ~46% of observations and absent
#' for 63% of studies (see fit_gamm.R header). The remaining groups
#' (species:life_stage_op and study) match what save_pars() keeps, and
#' match the RE structure build_pred_table() uses for the conditional
#' predictions in Fig 2 — so LOO and the headline figures are evaluating
#' on the same hierarchical level.
#'
#' Dispatch is by string-matching the fit's formula, same convention as
#' `bayes_r2_marg_cond()` further down this file.
.loo_re_formula <- function(fit) {
  fml_chr <- paste(as.character(brms::brmsterms(fit$formula)$formula),
                    collapse = " ")
  if (grepl("temp_c", fml_chr) && grepl("log_mass:temp_c", fml_chr)) {
    # Drop-in: parametric form with || (uncorrelated) species:life_stage_op
    # random slopes on all five coefficients.
    ~ (1 + log_mass + temp_c + swimspeed_bls + log_mass:temp_c ||
        species:life_stage_op) +
      (1 + log_mass | study)
  } else {
    # GAMM (additive or tensor): both share the same hierarchical
    # structure — random intercept + log(mass) slope at species:life_stage_op
    # and at study. Smooth basis coefficients are not REs in brms's RE
    # accounting so they don't appear here.
    ~ (1 + log(mass_g) | species:life_stage_op) +
      (1 + log(mass_g) | study)
  }
}

#' Species-stratified K-fold cross-validation for a brmsfit.
#'
#' Replaces the `reloo = TRUE` path that previously lived in diagnose_fit().
#' Why the switch (June 2026):
#'
#'   reloo refits the model once per observation with Pareto-k > 0.7. For
#'   fit_gamm_te that was 26 points, and a reloo refit is a FULL refit minus
#'   one row — same 2 chains x 4000 iter, adapt_delta 0.99, treedepth 13.
#'   The base fit_gamm_te took ~15,000 s (~4.2 h) per fit (see _targets
#'   timing), so 26 reloo points is ~4 days of wall-clock. The old comment
#'   claiming "a few minutes per influential point" was simply wrong for
#'   this model.
#'
#'   The 26 high-k points are not outliers — they are observations that,
#'   when left out, move a sparse `study` random-effect level enough to
#'   blow up the PSIS importance ratios. That is structural (the data have
#'   33 studies, several with few observations), so reloo cannot make it go
#'   away; it can only brute-force around it. Vehtari et al. (2017) is
#'   explicit that K-fold is the right tool when many k are high.
#'
#'   K-fold is bounded at K refits (not one-per-influential-point), gives a
#'   valid elpd where PSIS-LOO does not, and — by reusing one fold
#'   assignment across all three models — keeps loo_compare() on identical
#'   held-out sets.
#'
#' Stratifying the folds by species keeps each fold balanced across the
#' three focal taxa (Chinook dominates the data ~2:1), so no fold is
#' starved of a species.
#'
#' Sampling settings are inherited from the original fit (chains, iter,
#' warmup, control, backend) — brms::kfold reuses them, so this honours the
#' "keep iter = 4000, adapt_delta = 0.99" decision without restating it.
#'
#' New random-effect levels: with random (non-grouped) folds a small study
#' can land entirely in the held-out fold. brms::kfold computes the held-out
#' log-likelihood with allow_new_levels = TRUE internally and draws the
#' unseen group effect from its estimated population SD, which is the
#' correct conditional-prediction behaviour for those points.
#'
#' Wall-clock: K folds run SERIALLY here (per the chosen settings). At ~4 h
#' per fold, K = 10 is ~1.5 days for fit_gamm_te alone. If that is too slow,
#' the clean lever is pipeline-level parallelism — give {targets} a parallel
#' controller (e.g. tar_make(... ) with a crew/future controller) so the
#' three fit_diag_* targets, each running its own kfold, execute on separate
#' workers. Do NOT hand-roll fold parallelism inside this function; brms's
#' kfold internals vary across versions.
#'
#' @param fit   A brmsfit object.
#' @param K     Number of folds (default 10).
#' @param seed  RNG seed for the fold split AND the refits, so the partition
#'              is identical across models (their species vectors match on
#'              the shared focal rows) and the whole thing is reproducible.
#' @return An object of class "kfold" (carries elpd_kfold + pointwise),
#'         consumed by compare_loo_models().
kfold_stratified <- function(fit, K = 10, seed = 42) {
  stopifnot(inherits(fit, "brmsfit"))
  dat   <- fit$data
  strat <- if ("species" %in% names(dat)) {
    factor(dat[["species"]])
  } else {
    factor(rep("all", nrow(dat)))
  }
  set.seed(seed)
  folds <- loo::kfold_split_stratified(K = K, x = strat)
  brms::kfold(
    fit,
    folds     = folds,
    save_fits = FALSE,
    seed      = seed
  )
}

#' Grouped (leave-studies-out) K-fold CV for a brmsfit.
#'
#' The generalization-relevant companion to kfold_stratified(). Where the
#' stratified version leaves out random observations (predict a new obs from
#' a KNOWN study), this leaves out whole `study` levels at a time (predict an
#' entirely UNSEEN study) — which is the target that matters when the fitted
#' curves are deployed in FHAST on studies/conditions outside the training
#' set.
#'
#' loo::kfold_split_grouped() assigns each of the 33 studies to one of K
#' folds, keeping every observation of a study together and balancing the
#' observation count across folds as far as the uneven study sizes allow
#' (study sizes are highly uneven, so folds will not be perfectly equal —
#' report this caveat). At K = 10 each fold holds out ~3 studies.
#'
#' For held-out studies there is no estimated study random effect, so
#' brms::kfold computes the held-out log-likelihood with allow_new_levels =
#' TRUE and draws the study effect from its estimated population SD. That is
#' the correct leave-one-group-out behaviour: the model must predict the new
#' study from the population structure, not from a fitted per-study offset.
#' It makes this a HARDER task than stratified CV, so all models score lower
#' — compare models WITHIN this run, never against the stratified elpd.
#'
#' Same seed as kfold_stratified so the study->fold assignment is identical
#' across the three fits (they share the same studies), keeping loo_compare()
#' on identical held-out sets.
#'
#' @param fit   A brmsfit object (its data must carry a `study` column).
#' @param K     Number of folds (default 10).
#' @param seed  RNG seed for the split and refits.
#' @return An object of class "kfold", consumed by compare_kfold_models().
kfold_grouped <- function(fit, K = 10, seed = 42) {
  stopifnot(inherits(fit, "brmsfit"))
  dat <- fit$data
  if (!"study" %in% names(dat)) {
    stop("kfold_grouped(): fit$data has no `study` column to group on.")
  }
  grp <- factor(dat[["study"]])
  set.seed(seed)
  folds <- loo::kfold_split_grouped(K = K, x = grp)
  brms::kfold(
    fit,
    folds     = folds,
    save_fits = FALSE,
    seed      = seed
  )
}

diagnose_fit <- function(fit, data, re_formula = NA) {
  stopifnot(inherits(fit, "brmsfit"))

  sampler <- brms::nuts_params(fit)
  rhat    <- brms::rhat(fit)
  ess     <- brms::neff_ratio(fit)
  diverg  <- sum(sampler$Value[sampler$Parameter == "divergent__"])
  treedep <- max(sampler$Value[sampler$Parameter == "treedepth__"])

  list(
    rhat_summary    = c(max = max(rhat, na.rm = TRUE),
                         min = min(rhat, na.rm = TRUE)),
    ess_summary     = c(min = min(ess,  na.rm = TRUE),
                         max = max(ess,  na.rm = TRUE)),
    divergent_n     = diverg,
    max_treedepth   = treedep,

    # ppc plots — these are ggplot objects that can be saved later. We pass
    # re_formula= to every pp_check call so brms uses only the group-level
    # effects we kept in save_pars(). Default (NA) gives population-level
    # predictions, which are the right basis for "does the model recover
    # the observed distribution from the population parameters?"
    ppc_dens        = brms::pp_check(fit, type = "dens_overlay", ndraws = 100,
                                       re_formula = re_formula,
                                       allow_new_levels = TRUE),
    ppc_scatter     = brms::pp_check(fit, type = "scatter_avg",  ndraws = 100,
                                       re_formula = re_formula,
                                       allow_new_levels = TRUE),
    ppc_by_species  = brms::pp_check(fit, type = "stat_grouped",
                                       group = "species", stat = "mean",
                                       re_formula = re_formula,
                                       allow_new_levels = TRUE),
    ppc_by_stage    = brms::pp_check(fit, type = "stat_grouped",
                                       group = "life_stage_op", stat = "mean",
                                       re_formula = re_formula,
                                       allow_new_levels = TRUE),

    r2              = bayes_r2_marg_cond(fit),

    # --- $loo: PSIS-LOO, DIAGNOSTIC ONLY (no refits) -----------------------
    #
    # This object exists purely to populate the Pareto-k diagnostic table
    # (summarize_pareto_k). It is NOT used for model comparison — see $kfold
    # below for that.
    #
    # re_formula = .loo_re_formula(fit) conditions on the SAVED group-level
    # effects (species:life_stage_op and study) and integrates over fish_id,
    # matching build_pred_table()'s Fig-2 conditional predictions. (The brms
    # default NULL errors here because save_pars dropped the per-fish_id
    # deviations; re_formula = NA runs at the population level and gives
    # meaningless k — Drop-in showed max_k = Inf, all obs k > 0.7.)
    #
    # reloo = FALSE (changed June 2026): we do NOT refit here. PSIS-LOO on a
    # hierarchical model conditioned on sparse `study` levels is expected to
    # flag a chunk of high-k points (leaving out an obs from a small study
    # moves that study's RE posterior a lot, so the importance ratios
    # degenerate). That is a DIAGNOSTIC signal — it is exactly why the
    # headline comparison uses K-fold instead — not something to brute-force
    # with reloo. reloo = TRUE refit fit_gamm_te ~26 times at ~4 h each
    # (~4 days) and the old "a few minutes per point" comment was wrong: a
    # reloo refit is a full refit minus one row. moment_match is also out
    # (save_pars drops the latent z_* arrays it needs). So: keep PSIS as a
    # cheap k-diagnostic, do the real CV in $kfold.
    loo             = brms::loo(fit, reloo = FALSE,
                                  re_formula = .loo_re_formula(fit)),

    # --- $kfold: 10-fold CV, HEADLINE model comparison ---------------------
    #
    # Species-stratified 10-fold elpd. Valid where PSIS-LOO is not, bounded
    # at K refits, and reproducible/comparable across the three fits (shared
    # seed -> identical species-stratified partition on the shared rows).
    # Consumed by compare_loo_models(). See kfold_stratified() above for the
    # full rationale and the wall-clock note.
    kfold           = kfold_stratified(fit, K = 10, seed = 42)
  )
}

# ----------------------------------------------------------------------------
# Convergence: extract Rhat / ESS / divergences into a publication tibble.
# Operates on the fit_diag objects (no re-fitting).
# ----------------------------------------------------------------------------

#' Pull NUTS / convergence diagnostics from a brmsfit into a 1-row tibble.
#'
#' For the supplement table. Rhat > 1.01 or Bulk_ESS < 400 are the standard
#' Stan-team thresholds. Divergences > 0 require attention; treedepth
#' saturations and low E-BFMI degrade efficiency but not validity.
#'
#' @param fit    brmsfit object (we need the raw fit for E-BFMI; fit_diag
#'               doesn't carry it).
#' @param label  Character. The "model" column in the output table.
#' The max_treedepth the sampler was actually run with (the Stan warning
#' threshold), needed to count genuine treedepth saturations rather than
#' transitions at the deepest observed depth. Tries the cmdstanr then the
#' rstan location; falls back to 13 (the value all three manuscript fits set)
#' if neither is available. Wrapped in tryCatch so it can never error the
#' convergence target.
.control_max_treedepth <- function(fit) {
  v <- tryCatch(fit$fit$metadata()$max_treedepth, error = function(e) NULL)
  if (is.null(v))
    v <- tryCatch(fit$fit@stan_args[[1]]$control$max_treedepth,
                  error = function(e) NULL)
  if (is.null(v) || length(v) != 1L || !is.finite(v)) v <- 13L
  as.integer(v)
}

.convergence_row <- function(fit, label) {
  rhat  <- brms::rhat(fit)
  # Per-PARAMETER bulk/tail ESS. ess_bulk()/ess_tail() operate on a single
  # variable (an iterations x chains matrix); calling them on the whole
  # multi-variable draws array (as an earlier version did) collapses ~150
  # parameters into one pseudo-variable and returns a meaningless, alarmingly
  # low number. summarise_draws() applies them variable-by-variable, so the
  # min below is a true minimum across parameters.
  ess_tbl <- posterior::summarise_draws(
    posterior::as_draws_array(fit),
    ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
  ess_b <- ess_tbl$ess_bulk
  ess_t <- ess_tbl$ess_tail
  np    <- brms::nuts_params(fit)
  div_n     <- sum(np$Value[np$Parameter == "divergent__"])
  treedep   <- np$Value[np$Parameter == "treedepth__"]
  max_treedepth <- if (length(treedep)) max(treedep) else NA_real_
  # Count transitions that hit the sampler's ACTUAL max_treedepth cap (the
  # Stan warning threshold), NOT merely the deepest depth the sampler used.
  # Comparing to max(treedep) is wrong: a fit whose deepest transition is 12
  # under a cap of 13 never saturated, yet that naive count reports every
  # depth-12 transition as "saturated" (this produced a spurious 1076 for the
  # parametric fit). Detect the cap from the fit; fall back to 13 (the value
  # all three manuscript fits set) if detection fails.
  cap      <- .control_max_treedepth(fit)
  td_sat_n <- if (length(treedep)) sum(treedep >= cap) else 0L
  # E-BFMI per chain (energy-balanced fraction of missing information).
  # < 0.3 indicates a chain that explores energy levels poorly. Available
  # via rstan::get_bfmi.
  ebfmi <- tryCatch(rstan::get_bfmi(fit$fit), error = function(e) NA_real_)
  tibble::tibble(
    model           = label,
    n_parameters    = length(rhat),
    max_rhat        = max(rhat, na.rm = TRUE),
    n_rhat_above_1_01 = sum(rhat > 1.01, na.rm = TRUE),
    min_bulk_ess    = min(ess_b, na.rm = TRUE),
    min_tail_ess    = min(ess_t, na.rm = TRUE),
    n_divergent     = div_n,
    max_treedepth   = max_treedepth,
    n_treedepth_saturated = td_sat_n,
    min_ebfmi       = if (length(ebfmi)) min(ebfmi, na.rm = TRUE) else NA_real_
  )
}

#' Combine convergence diagnostics for an arbitrary set of Bayesian fits.
#'
#' @param fits  Named list of brmsfit objects. The names become the "model"
#'              column in the output. Example:
#'              list("GAMM" = fit_gamm, "GAMM-te" = fit_gamm_te, "Drop-in" = fit_dropin)
summarize_convergence <- function(fits) {
  stopifnot(is.list(fits), !is.null(names(fits)))
  dplyr::bind_rows(
    lapply(names(fits), function(nm) .convergence_row(fits[[nm]], nm))
  )
}

# ----------------------------------------------------------------------------
# Pareto-k diagnostics from the cached LOO objects.
# ----------------------------------------------------------------------------

#' Per-fit Pareto-k summary from the cached loo object in fit_diag.
#'
#' loo's importance-sampling weights become unreliable when individual
#' Pareto-k > 0.7 (Vehtari et al. 2017). >1.0 means the variance of the
#' importance ratios is infinite and the PSIS estimate is biased for those
#' points. For these hierarchical fits a non-trivial count of high-k points
#' is expected and structural (observations leaving sparse `study` levels),
#' which is precisely why the headline elpd comparison uses K-fold ($kfold)
#' rather than PSIS-LOO. This table is therefore a DIAGNOSTIC documenting
#' that fact; the elpd_loo / p_loo columns below are the PSIS values and are
#' not the numbers reported for model selection (see compare_loo_models).
.pareto_k_row <- function(fit_diag, label) {
  loo_obj <- fit_diag$loo
  k <- loo::pareto_k_values(loo_obj)
  tibble::tibble(
    model         = label,
    n_obs         = length(k),
    n_k_above_0_5 = sum(k > 0.5, na.rm = TRUE),
    n_k_above_0_7 = sum(k > 0.7, na.rm = TRUE),
    n_k_above_1_0 = sum(k > 1.0, na.rm = TRUE),
    max_k         = max(k,       na.rm = TRUE),
    elpd_loo      = loo_obj$estimates["elpd_loo", "Estimate"],
    elpd_loo_se   = loo_obj$estimates["elpd_loo", "SE"],
    p_loo         = loo_obj$estimates["p_loo",    "Estimate"]
  )
}

#' Combine Pareto-k summaries from an arbitrary set of fits.
#'
#' @param fit_diags  Named list of `diagnose_fit()` outputs (each must
#'                   carry a `$loo` slot). Names become the "model" column.
summarize_pareto_k <- function(fit_diags) {
  stopifnot(is.list(fit_diags), !is.null(names(fit_diags)))
  dplyr::bind_rows(
    lapply(names(fit_diags), function(nm) .pareto_k_row(fit_diags[[nm]], nm))
  )
}

# ----------------------------------------------------------------------------
# LOO comparison: which fit is supported by the data?
# ----------------------------------------------------------------------------

#' Compare an arbitrary set of fits via loo_compare. The top row of the
#' returned tibble is the reference (best) model with elpd_diff = 0; the
#' other rows show each model's elpd_diff and SE relative to the reference.
#' Rule of thumb: if |elpd_diff| < ~4 * se_diff, the data don't reliably
#' distinguish the two fits and the simpler model wins on parsimony.
#'
#' Comparison is on the K-fold elpd ($kfold), NOT PSIS-LOO ($loo). PSIS-LOO
#' is unreliable for these hierarchical fits (many Pareto-k > 0.7 from
#' leaving observations out of sparse `study` levels), so loo_compare() on
#' the kfold objects is the honest comparison. loo_compare() accepts kfold
#' objects directly and reports elpd_diff / se_diff on the elpd_kfold scale.
#' All fits must share the same fold partition (guaranteed by the common
#' seed in kfold_stratified) for the comparison to be valid.
#'
#' @param fit_diags  Named list of `diagnose_fit()` outputs. Names become
#'                   the "model" column in the comparison.
#'
#' loo::loo_compare() takes either positional objects or a single named
#' list — NOT named arguments — so we unpack with the named-list form.
compare_loo_models <- function(fit_diags) {
  stopifnot(is.list(fit_diags), !is.null(names(fit_diags)))
  loo_list <- lapply(fit_diags, `[[`, "kfold")
  cmp <- loo::loo_compare(loo_list)
  out <- as.data.frame(cmp)
  out$model <- rownames(out)
  rownames(out) <- NULL
  tibble::as_tibble(out[, c("model", setdiff(names(out), "model"))])
}

#' Compare a named list of bare kfold objects via loo_compare.
#'
#' Same output shape as compare_loo_models(), but takes kfold objects
#' directly rather than reaching into diagnose_fit()'s $kfold slot. Used for
#' the grouped (leave-studies-out) run, whose kfold objects live in their own
#' targets (kfold_study_*) rather than inside a fit_diag list.
#'
#' Interpretation is identical to compare_loo_models (elpd_diff / se_diff on
#' the elpd_kfold scale, best model first), but remember these are the
#' HARDER leave-one-study-out numbers — read them only against each other,
#' not against the stratified-CV table.
compare_kfold_models <- function(kfold_list) {
  stopifnot(is.list(kfold_list), !is.null(names(kfold_list)))
  cmp <- loo::loo_compare(kfold_list)
  out <- as.data.frame(cmp)
  out$model <- rownames(out)
  rownames(out) <- NULL
  tibble::as_tibble(out[, c("model", setdiff(names(out), "model"))])
}

# ----------------------------------------------------------------------------
# K-fold health + fold-level robustness of the model comparison.
# ----------------------------------------------------------------------------

#' Recompute the fold partition a kfold object was built with.
#'
#' The kfold object does not store its fold vector, so to attach fold-level
#' summaries after the fact we regenerate the exact partition. Deterministic
#' given the same seed; must mirror kfold_grouped() / kfold_stratified().
grouped_folds <- function(fit, K = 10, seed = 42) {
  set.seed(seed)
  loo::kfold_split_grouped(K = K, x = factor(fit$data[["study"]]))
}

stratified_folds <- function(fit, K = 10, seed = 42) {
  strat <- if ("species" %in% names(fit$data)) factor(fit$data[["species"]])
           else factor(rep("all", nrow(fit$data)))
  set.seed(seed)
  loo::kfold_split_stratified(K = K, x = strat)
}

#' Per-object health summary for a set of kfold objects.
#'
#' Catches the failure modes that survive save_fits = FALSE: a fold that
#' produced non-finite pointwise log-likelihoods (n_na_inf > 0 means a refit
#' blew up), and a comparison whose elpd is dominated by a few points
#' (top10_share = fraction of the total elpd contributed by the 10
#' worst-predicted observations).
#'
#' @param kfold_list  Named list of kfold objects. Names become the row label.
summarize_kfold_health <- function(kfold_list) {
  stopifnot(is.list(kfold_list), !is.null(names(kfold_list)))
  dplyr::bind_rows(lapply(names(kfold_list), function(nm) {
    pw  <- kfold_list[[nm]]$pointwise[, "elpd_kfold"]
    ord <- sort(pw)
    tibble::tibble(
      set         = nm,
      n           = length(pw),
      n_na_inf    = sum(!is.finite(pw)),
      elpd_total  = sum(pw),
      worst_point = min(pw),
      top10_share = sum(utils::head(ord, 10)) / sum(pw)
    )
  }))
}

#' Fold-level robustness of a paired model comparison.
#'
#' loo_compare()'s se_diff treats the ~2,400 pointwise differences as
#' independent, but under grouped CV points within a fold share a refit and
#' are correlated, so that SE is optimistic. This summarizes the comparison at
#' the FOLD level instead: the per-fold summed elpd difference (reference minus
#' alternative), how many folds favor the reference, an exact sign test, the
#' share of the total advantage from the single most influential fold, and a
#' cluster-aware SE (between-fold SD x sqrt(K)). Report these alongside the
#' loo_compare number to preempt the pseudo-replication objection.
#'
#' @param kfold_ref,kfold_alt  Two kfold objects on the SAME observations and
#'                             fold partition.
#' @param folds                Integer fold vector (grouped_folds() /
#'                             stratified_folds()).
#' @param label_ref,label_alt  Model labels for the output.
summarize_fold_consistency <- function(kfold_ref, kfold_alt, folds,
                                        label_ref = "reference",
                                        label_alt = "alternative") {
  d       <- kfold_ref$pointwise[, "elpd_kfold"] -
             kfold_alt$pointwise[, "elpd_kfold"]
  by_fold <- tapply(d, folds, sum)
  K       <- length(by_fold)
  n_favor <- sum(by_fold > 0)
  clus_se <- stats::sd(by_fold) * sqrt(K)
  tibble::tibble(
    reference             = label_ref,
    alternative           = label_alt,
    delta_elpd            = sum(d),
    n_folds               = K,
    n_folds_favor_ref     = n_favor,
    sign_test_p           = stats::binom.test(n_favor, K, 0.5)$p.value,
    max_single_fold_share = max(by_fold) / sum(d),
    cluster_se            = clus_se,
    delta_over_cluster_se = sum(d) / clus_se
  )
}

#' Per-fold paired advantage between two models (for plotting).
#'
#' Returns one row per fold: the summed elpd difference (reference minus
#' alternative) over that fold's held-out points, and which model the fold
#' favors. Feeds plot_fig_cv() panel (b).
fold_advantage <- function(kfold_ref, kfold_alt, folds,
                           label_ref = "reference",
                           label_alt = "alternative") {
  d       <- kfold_ref$pointwise[, "elpd_kfold"] -
             kfold_alt$pointwise[, "elpd_kfold"]
  by_fold <- tapply(d, folds, sum)
  tibble::tibble(
    fold      = as.integer(names(by_fold)),
    advantage = as.numeric(by_fold),
    favors    = ifelse(as.numeric(by_fold) > 0, label_ref, label_alt)
  )
}

# ----------------------------------------------------------------------------
# Bayes R^2 (marginal vs conditional).
# ----------------------------------------------------------------------------

#' Reshape the r2 list from diagnose_fit into a tidy tibble.
#'
#' Each fit_diag$r2 is a list(conditional = matrix, marginal = matrix)
#' where each matrix is a 1x4 (Estimate, Est.Error, Q2.5, Q97.5).
.bayes_r2_row <- function(fit_diag, label) {
  flatten <- function(mat, type) {
    tibble::tibble(
      model    = label,
      r2_type  = type,
      estimate = mat[1, "Estimate"],
      lower    = mat[1, "Q2.5"],
      upper    = mat[1, "Q97.5"]
    )
  }
  dplyr::bind_rows(
    flatten(fit_diag$r2$conditional, "conditional"),
    flatten(fit_diag$r2$marginal,    "marginal")
  )
}

#' Tidy Bayes R^2 table across an arbitrary set of fits.
summarize_bayes_r2 <- function(fit_diags) {
  stopifnot(is.list(fit_diags), !is.null(names(fit_diags)))
  dplyr::bind_rows(
    lapply(names(fit_diags), function(nm) .bayes_r2_row(fit_diags[[nm]], nm))
  )
}

# ----------------------------------------------------------------------------
# Random-effect variance partition.
# ----------------------------------------------------------------------------

#' Posterior summary of every group-level SD parameter in a brmsfit.
#'
#' Extracts each `sd_<group>__<term>` parameter into a row with median +
#' 95% CI. For the Discussion's partial-pooling justification: if
#' `sd_study__*` dwarfs `sd_species:life_stage_op__*` on the log-mass slope,
#' between-study heterogeneity is the dominant source of variance, and the
#' species:life-stage stratum the partial pooling targets is doing little
#' work. Includes the residual σ for context.
.random_effects_rows <- function(fit, label) {
  ps  <- brms::posterior_summary(fit, robust = TRUE)
  nms <- rownames(ps)
  keep <- grepl("^sd_|^sigma$", nms)
  tibble::tibble(
    model    = label,
    parameter = nms[keep],
    estimate  = ps[keep, "Estimate"],
    lower     = ps[keep, "Q2.5"],
    upper     = ps[keep, "Q97.5"]
  )
}

#' Random-effect variance partition across an arbitrary set of fits.
summarize_random_effects <- function(fits) {
  stopifnot(is.list(fits), !is.null(names(fits)))
  dplyr::bind_rows(
    lapply(names(fits), function(nm) .random_effects_rows(fits[[nm]], nm))
  )
}

# ----------------------------------------------------------------------------
# DHARMa quantile residuals (proper residuals on the response scale).
# ----------------------------------------------------------------------------

#' Build a DHARMa residual object from posterior_predict draws of a brmsfit.
#'
#' brms doesn't ship DHARMa hooks, so we feed the simulated response matrix
#' to DHARMa::createDHARMa manually. n = 250 sim draws is enough for stable
#' quantile residuals; more is wasted for the visual checks we run on the
#' output. We use re_formula = NA (population-level) so the residual
#' diagnostics aren't artificially flattened by absorbing the per-fish and
#' per-study deviations — i.e. we test whether the *population* model
#' produces the observed scatter, which is the right basis for a residual
#' check (the conditional fit will look nearly perfect by construction).
#'
#' @param fit   brmsfit.
#' @param data  Same data frame used to fit. We require the same cleaning as
#'              build_pred_table() so the predictions align with `data` rows.
#' @return list with components: dharma (DHARMa object), data (the cleaned
#'         data joined with fitted values + scaled residuals).
compute_dharma <- function(fit, data, n_sim = 250) {
  data <- data[stats::complete.cases(
    data[, c("met_j_per_day", "mass_g", "temperature_c", "swimspeed_bls",
             "species", "life_stage_op", "study", "fish_id", "n")]
  ), , drop = FALSE]
  data$log_mass <- log(data$mass_g)
  data$temp_c   <- data$temperature_c

  # response on the log-scale (the likelihood lives on log MR).
  y_obs    <- log(data$met_j_per_day)

  # Posterior predictive draws on the log-scale, population-level.
  sims <- t(brms::posterior_predict(fit, newdata = data, ndraws = n_sim,
                                      re_formula = NA,
                                      allow_new_levels = TRUE))

  # Fitted population-level mean (log-scale).
  fit_mu <- apply(
    brms::posterior_epred(fit, newdata = data, re_formula = NA,
                            allow_new_levels = TRUE),
    2, mean
  )

  dh <- DHARMa::createDHARMa(
    simulatedResponse        = sims,
    observedResponse         = y_obs,
    fittedPredictedResponse  = fit_mu,
    integerResponse          = FALSE
  )

  list(
    dharma = dh,
    data   = tibble::tibble(
      species        = data$species,
      life_stage_op  = data$life_stage_op,
      common_name    = if ("common_name" %in% names(data)) data$common_name else data$species,
      fitted_log_mr  = fit_mu,
      observed_log_mr = y_obs,
      scaled_residual = dh$scaledResiduals
    )
  )
}

# ----------------------------------------------------------------------------
# Diagnostic plot panels.
# ----------------------------------------------------------------------------

#' Combine the four pp_check plots from fit_diag into one labeled panel.
#'
#' Uses patchwork to stack: density overlay, scatter_avg, stat_grouped by
#' species, stat_grouped by life-stage. Top-left labels each subplot for
#' the figure caption.
build_ppc_panel <- function(fit_diag, title = "") {
  ((fit_diag$ppc_dens       + ggplot2::ggtitle("(a) density overlay")) +
   (fit_diag$ppc_scatter    + ggplot2::ggtitle("(b) scatter avg"))) /
  ((fit_diag$ppc_by_species + ggplot2::ggtitle("(c) mean by species")) +
   (fit_diag$ppc_by_stage   + ggplot2::ggtitle("(d) mean by life stage"))) +
    patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
    )
}

#' DHARMa-style residual panel from a compute_dharma() result.
#'
#' Two plots:
#'   (a) Uniform QQ of scaled residuals (expected y = x for a well-
#'       specified model).
#'   (b) Scaled residuals vs fitted log MR, colored and faceted by species.
#'       Look for trends (mean shift), funnels (variance misfit), or
#'       outliers (specific bad cases) by species/life-stage.
plot_dharma_panel <- function(dharma_result, title = "") {
  d <- dharma_result$data

  qq_df <- tibble::tibble(
    expected = stats::qunif(stats::ppoints(nrow(d))),
    observed = sort(d$scaled_residual)
  )

  p_qq <- ggplot2::ggplot(qq_df, ggplot2::aes(expected, observed)) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                          color = "red", linetype = 2) +
    ggplot2::geom_point(size = 0.6, alpha = 0.4) +
    ggplot2::labs(x = "Expected uniform quantile",
                   y = "Observed scaled residual",
                   title = "(a) Uniform QQ") +
    ggplot2::theme_bw()

  p_vs <- ggplot2::ggplot(
    d, ggplot2::aes(fitted_log_mr, scaled_residual, color = species)) +
    ggplot2::geom_hline(yintercept = c(0.25, 0.5, 0.75),
                         color = "grey60", linetype = 2) +
    ggplot2::geom_point(size = 0.6, alpha = 0.4) +
    ggplot2::geom_smooth(se = FALSE, method = "loess", linewidth = 0.6) +
    ggplot2::facet_wrap(~ species) +
    ggplot2::scale_color_viridis_d(end = 0.85) +
    ggplot2::labs(x = "Fitted log MR (population-level)",
                   y = "Scaled residual",
                   title = "(b) Residual vs fitted by species") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "none")

  (p_qq + p_vs) +
    patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
    )
}

# ----------------------------------------------------------------------------
# Save everything to output/diagnostics/.
# ----------------------------------------------------------------------------

#' Write diagnostic tibbles to CSV and diagnostic plots to PNG.
#'
#' One CSV per summary table, one PNG per plot panel. The caller can take
#' the resulting directory path and copy it straight into the manuscript
#' supplement.
#'
#' @param convergence_tbl,pareto_k_tbl,loo_compare_tbl,re_variance_tbl,bayes_r2_tbl
#'        Tibbles from the summarize_* / compare_* functions.
#' @param ppc_panels      Named list of `build_ppc_panel()` outputs. Names
#'                        become filename slugs (sanitized for filesystem
#'                        safety: lowercased, spaces and hyphens collapsed to
#'                        underscores). Example:
#'                        list("GAMM" = ppc_gamm, "GAMM-te" = ppc_gamm_te,
#'                             "Drop-in" = ppc_dropin)
#' @param dharma_panels   Same convention for `plot_dharma_panel()` outputs.
#' @param out_dir,width,height,dpi  Output controls.
save_diagnostics <- function(convergence_tbl,
                              pareto_k_tbl,
                              loo_compare_tbl,
                              re_variance_tbl,
                              bayes_r2_tbl,
                              ppc_panels,
                              dharma_panels,
                              loo_compare_study_tbl = NULL,
                              kfold_health_tbl = NULL,
                              kfold_fold_consistency_tbl = NULL,
                              out_dir = here::here("output", "diagnostics"),
                              width = 9, height = 7, dpi = 200) {
  fs::dir_create(out_dir)

  utils::write.csv(convergence_tbl,
                    file.path(out_dir, "convergence.csv"),
                    row.names = FALSE)
  utils::write.csv(pareto_k_tbl,
                    file.path(out_dir, "pareto_k.csv"),
                    row.names = FALSE)
  utils::write.csv(loo_compare_tbl,
                    file.path(out_dir, "loo_compare.csv"),
                    row.names = FALSE)
  # Grouped (leave-studies-out) comparison — written only when supplied, so
  # the pipeline still renders if the grouped run hasn't been built yet.
  if (!is.null(loo_compare_study_tbl)) {
    utils::write.csv(loo_compare_study_tbl,
                      file.path(out_dir, "loo_compare_study.csv"),
                      row.names = FALSE)
  }
  if (!is.null(kfold_health_tbl)) {
    utils::write.csv(kfold_health_tbl,
                      file.path(out_dir, "kfold_health.csv"),
                      row.names = FALSE)
  }
  if (!is.null(kfold_fold_consistency_tbl)) {
    utils::write.csv(kfold_fold_consistency_tbl,
                      file.path(out_dir, "kfold_fold_consistency.csv"),
                      row.names = FALSE)
  }
  utils::write.csv(re_variance_tbl,
                    file.path(out_dir, "random_effect_variance.csv"),
                    row.names = FALSE)
  utils::write.csv(bayes_r2_tbl,
                    file.path(out_dir, "bayes_r2.csv"),
                    row.names = FALSE)

  # Sanitize names for filesystem use. "Drop-in" -> "dropin", "GAMM-te" ->
  # "gamm_te", etc.
  .slug <- function(nm) {
    s <- tolower(nm)
    s <- gsub("[^a-z0-9]+", "_", s)
    gsub("^_+|_+$", "", s)
  }

  for (nm in names(ppc_panels)) {
    ggplot2::ggsave(
      file.path(out_dir, paste0("ppc_", .slug(nm), ".png")),
      ppc_panels[[nm]], width = width, height = height, dpi = dpi
    )
  }
  for (nm in names(dharma_panels)) {
    ggplot2::ggsave(
      file.path(out_dir, paste0("dharma_", .slug(nm), ".png")),
      dharma_panels[[nm]], width = width, height = height, dpi = dpi
    )
  }

  invisible(out_dir)
}
