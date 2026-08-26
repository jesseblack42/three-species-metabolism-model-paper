# _targets.R — build graph for the FHAST metabolism paper revision pipeline.
#
# Run `targets::tar_make()` from the `revision/` directory to build everything.
# `targets::tar_visnetwork()` renders the dependency graph.
# `targets::tar_read(<name>)` returns any intermediate object.
#
# Convention: each step is a single function in R/, named the same as its
# target. This keeps the build graph one-to-one with R/.

library(targets)
library(tarchetypes)

# Source every R/ file so the functions used in tar_target() are available.
lapply(list.files("R", pattern = "\\.R$", full.names = TRUE), source)

# brms file-cache directory. brms's `file = "cache/<name>"` argument writes
# the fitted model to disk and reloads it on subsequent runs as long as the
# formula and data still match. This is a safety net against targets
# invalidations that would otherwise re-trigger 30+ min Stan runs — the
# brms cache short-circuits the sampling step.
dir.create("cache", showWarnings = FALSE, recursive = TRUE)

tar_option_set(
  packages = c(
    "tibble", "dplyr", "tidyr", "stringr", "readxl", "purrr", "fs",
    "brms", "glmmTMB", "mgcv", "lme4", "DHARMa", "performance",
    "posterior", "rstan", "loo",
    "deSolve", "jsonlite", "rvest", "httr", "readr", "yaml",
    "ggplot2", "ggdist", "patchwork", "scales", "viridis"
  ),
  format = "rds",
  memory = "transient",
  garbage_collection = TRUE,
  seed = 42
)

list(
  ## ---- data ---------------------------------------------------------------
  tar_target(
    raw_xlsx,
    here::here("data", "respiration_data.xlsx"),
    format = "file"
  ),
  tar_target(focal_data,  load_focal_data(raw_xlsx)),
  tar_target(full_data,   load_full_data(raw_xlsx)),  # for full-supporting sensitivity
  # Pragmatic-pool dataset: focal three species + Acipenser congeners
  # (white sturgeon, lake sturgeon, Siberian sturgeon, GS x Siberian hybrid).
  # Excludes salmonid congeners and flatfish. Used by fit_dropin_pooled
  # to fill the GS-no-adult-data gap via partial pooling across sturgeon
  # species:life_stage_op strata (Topology 1 in the manuscript Methods).
  tar_target(pooled_data, load_pooled_data(raw_xlsx)),

  ## ---- statistical fits ---------------------------------------------------
  # Primary: flexible hierarchical GAMM (additive 1D smooths on mass + temp)
  tar_target(fit_gamm,    fit_gamm_brms(focal_data,   file = "cache/fit_gamm")),

  # Tensor-product variant of the GAMM. Replaces the additive
  # `s(mass) + s(temp)` decomposition with a species-specific 2D te()
  # surface on mass x temperature, and replaces the unmotivated sqrt(v)
  # term with a species-specific 1D smooth on swim speed. Same hierarchical
  # structure and student-t likelihood as fit_gamm for an honest LOO
  # comparison. If this fit's LOO beats fit_gamm by >4 SE we promote it
  # to primary; otherwise it lives in the supplement as a sensitivity check.
  tar_target(fit_gamm_te, fit_gamm_te_brms(focal_data, file = "cache/fit_gamm_te")),

  # Drop-in parametric form (Wisconsin-compatible), same hierarchical structure
  tar_target(fit_dropin,  fit_dropin_brms(focal_data, file = "cache/fit_dropin")),

  # Same drop-in functional form, but fit on the sturgeon-pooled dataset.
  # Reported in the manuscript as a sensitivity / "supporting species"
  # comparison: do the GS coefficient estimates change materially when
  # sturgeon congener data participates in the partial pooling?
  tar_target(fit_dropin_pooled,
             fit_dropin_brms(pooled_data, file = "cache/fit_dropin_pooled")),
# 
  # Frequentist sensitivity for the parametric form
  tar_target(fit_dropin_tmb, fit_dropin_glmmTMB(focal_data)),

  # Wisconsin nls fit, with nlsBoot CIs (reproducible: set.seed inside)
  tar_target(fit_wi,      fit_wisconsin(focal_data)),

  ## ---- DEB ----------------------------------------------------------------
  # DEB parameter sets per species. fetch_amp_params() prefers a hand-
  # curated <species>_primary_pars.csv in data/amp_reference/ when present
  # (currently: Salmo_salar from Strople 2018) and falls back to the live
  # AmP HTML scrape otherwise. This makes the pipeline robust to AmP portal
  # downtime and to species without AmP entries.
  #
  # Atlantic salmon is included as a fourth species at the author's request
  # for relevance to the CEQUEAU hydrological modelling project; the
  # parameters come from Strople et al. 2018 rather than AmP.
  tar_target(amp_params,  fetch_amp_params(c(
    "Oncorhynchus_tshawytscha",
    "Oncorhynchus_mykiss",
    "Acipenser_medirostris",
    "Salmo_salar"
  ))),

  # Cached AmP reference snapshots (data/amp_reference/). These document
  # the published fit quality + pseudo-data values and let us sanity-check
  # the live scrape and cite specific AmP entry metadata in the manuscript
  # without re-fetching. One pair of targets per focal species:
  #   amp_reference_<species>      — load_amp_reference() from CSV+YAML
  #   amp_fetch_drift_<species>    — compare cache to live scrape, warn on drift
  tar_target(amp_reference_chinook,
             load_amp_reference("Oncorhynchus_tshawytscha")),
  tar_target(amp_fetch_drift_chinook,
             check_amp_fetch_against_reference(
               amp_params[["Oncorhynchus_tshawytscha"]],
               amp_reference_chinook
             )),

  tar_target(amp_reference_steelhead,
             load_amp_reference("Oncorhynchus_mykiss")),
  tar_target(amp_fetch_drift_steelhead,
             check_amp_fetch_against_reference(
               amp_params[["Oncorhynchus_mykiss"]],
               amp_reference_steelhead
             )),

  tar_target(amp_reference_green_sturgeon,
             load_amp_reference("Acipenser_medirostris")),
  tar_target(amp_fetch_drift_green_sturgeon,
             check_amp_fetch_against_reference(
               amp_params[["Acipenser_medirostris"]],
               amp_reference_green_sturgeon
             )),

  # Atlantic salmon: source is Strople et al. 2018, not AmP. There is no
  # "live scrape vs cache" drift check because amp_params for this species
  # IS the cache file (loaded directly via load_primary_pars()). The
  # reference loader still reads the auxiliary YAML/CSVs (meta, sensitivity,
  # validation, bibliography) for documentation downstream.
  tar_target(amp_reference_atlantic,
             load_amp_reference("Salmo_salar")),

  ## ---- environmental simulation inputs ------------------------------------
  tar_target(sim_envs,    load_simulation_envs()),  # KWK + BND temperature/flow/photoperiod

  ## ---- growth simulations -------------------------------------------------
  # n_draws lowered from default 200 to 30 for a tractable initial run.
  # GAMM growth simulation does ~144,000 posterior_epred calls per
  # full-200-draw run (3 species x 2 stations x 200 draws x 60 days x 2 calls),
  # which takes 10-40 hours depending on the spline complexity. n_draws = 30
  # keeps the wall clock around 1-2 hours while still giving usable CIs
  # (median + 95% interval). Bump back to 200 only for final manuscript figures.
  tar_target(growth_gamm,  simulate_growth_gamm(fit_gamm, sim_envs, n_draws = 30)),
  tar_target(growth_drop,  simulate_growth_drop(fit_dropin, sim_envs)),
  tar_target(growth_wi,    simulate_growth_wi(fit_wi,       sim_envs)),
  # steelhead_vintage = "2016": use the pre-2017 AmP refit (p_M = 25.22) for
  # Oncorhynchus_mykiss. The current AmP entry has an anomalous p_M = 343.86
  # which inflates {p_Am} = z * p_M / kap and thus [E_m], giving Steelhead a
  # spurious initial-reserve advantage relative to Chinook and GS in Fig 4/5.
  # See simulate_growth_deb() for details and the documenting CSV
  # data/amp_reference/Oncorhynchus_mykiss_2016_primary_pars.csv.
  #
  # f_deb = 0.8: the AmP "natural-moderate" scaled-functional-response
  # convention. NOT the same scale as the statistical simulators' food_frac
  # (which scales a fitted Cmax in J/d); see simulate_growth_deb() for the
  # full discussion. At f = 0.05 (which we tried first to "match" food_frac),
  # the DEB energy balance has p_A < p_S at every juvenile body mass and the
  # trajectory flatlines.
  tar_target(growth_deb,   simulate_growth_deb(amp_params,  sim_envs,
                                                f_deb = 0.8,
                                                steelhead_vintage = "2016")),

  ## ---- diagnostics + summaries --------------------------------------------
  tar_target(fit_diag_gamm,    diagnose_fit(fit_gamm,    focal_data)),
  tar_target(fit_diag_gamm_te, diagnose_fit(fit_gamm_te, focal_data)),
  tar_target(fit_diag_drop,    diagnose_fit(fit_dropin,  focal_data)),

  # ---- post-fit diagnostic summaries (cheap; consume fit_diag) ----
  # The summarize_*/compare_* functions take a named list of fits or
  # fit_diags so a new model can be added by extending the list at one
  # location rather than changing every signature.
  #
  # Run these before bumping growth_gamm n_draws back to 200. If anything
  # here surfaces a model-adequacy problem, fix the fit first, because a
  # higher-draw growth simulation cannot rescue a misspecified posterior —
  # it can only put tighter bands around a biased mean.
  tar_target(convergence_tbl,
             summarize_convergence(list(
               "GAMM"    = fit_gamm,
               "GAMM-te" = fit_gamm_te,
               "Parametric" = fit_dropin
             ))),
  tar_target(pareto_k_tbl,
             summarize_pareto_k(list(
               "GAMM"    = fit_diag_gamm,
               "GAMM-te" = fit_diag_gamm_te,
               "Parametric" = fit_diag_drop
             ))),
  tar_target(loo_compare_tbl,
             compare_loo_models(list(
               "GAMM"       = fit_diag_gamm,
               "GAMM-te"    = fit_diag_gamm_te,
               "Parametric" = fit_diag_drop
             ))),

  # ---- grouped (leave-studies-out) CV -----------------------------------
  # Generalization-relevant comparison: predicts entirely unseen studies,
  # the deployment case for the fitted curves in FHAST. Kept as standalone
  # targets (NOT folded into diagnose_fit) so building them does not
  # invalidate / re-run the stratified kfold already in fit_diag_*. Each
  # depends only on the cached base fit, so it runs fresh on its own worker.
  # ~1.5 days parallel, same ballpark as the stratified run.
  tar_target(kfold_study_gamm,    kfold_grouped(fit_gamm,    K = 10, seed = 42)),
  tar_target(kfold_study_gamm_te, kfold_grouped(fit_gamm_te, K = 10, seed = 42)),
  tar_target(kfold_study_drop,    kfold_grouped(fit_dropin,  K = 10, seed = 42)),
  tar_target(loo_compare_study_tbl,
             compare_kfold_models(list(
               "GAMM"       = kfold_study_gamm,
               "GAMM-te"    = kfold_study_gamm_te,
               "Parametric" = kfold_study_drop
             ))),

  # ---- K-fold health + fold-level robustness (cheap; no refits) ----------
  # Reads only the retained pointwise elpd of the cached kfold objects.
  tar_target(kfold_health_tbl,
             summarize_kfold_health(list(
               "GAMM (stratified)"       = fit_diag_gamm$kfold,
               "GAMM-te (stratified)"    = fit_diag_gamm_te$kfold,
               "Parametric (stratified)" = fit_diag_drop$kfold,
               "GAMM (grouped)"          = kfold_study_gamm,
               "GAMM-te (grouped)"       = kfold_study_gamm_te,
               "Parametric (grouped)"    = kfold_study_drop
             ))),
  # Headline grouped comparison assessed at the fold level (cluster-aware):
  # Parametric vs GAMM-te, the pair whose ranking the grouped run decided.
  tar_target(kfold_fold_consistency_tbl,
             summarize_fold_consistency(
               kfold_ref = kfold_study_drop,
               kfold_alt = kfold_study_gamm_te,
               folds     = grouped_folds(fit_gamm_te),
               label_ref = "Parametric",
               label_alt = "GAMM-te"
             )),
  tar_target(re_variance_tbl,
             summarize_random_effects(list(
               "GAMM"    = fit_gamm,
               "GAMM-te" = fit_gamm_te,
               "Parametric" = fit_dropin
             ))),
  tar_target(bayes_r2_tbl,
             summarize_bayes_r2(list(
               "GAMM"    = fit_diag_gamm,
               "GAMM-te" = fit_diag_gamm_te,
               "Parametric" = fit_diag_drop
             ))),

  # DHARMa residuals (population-level, log scale). Slightly expensive
  # because compute_dharma calls posterior_predict on 250 draws.
  tar_target(dharma_gamm,    compute_dharma(fit_gamm,    focal_data)),
  tar_target(dharma_gamm_te, compute_dharma(fit_gamm_te, focal_data)),
  tar_target(dharma_dropin,  compute_dharma(fit_dropin,  focal_data)),

  # Panel figures for the supplement.
  tar_target(ppc_panel_gamm,
             build_ppc_panel(fit_diag_gamm,    title = "PPC: GAMM")),
  tar_target(ppc_panel_gamm_te,
             build_ppc_panel(fit_diag_gamm_te, title = "PPC: GAMM-te")),
  tar_target(ppc_panel_dropin,
             build_ppc_panel(fit_diag_drop,    title = "PPC: Parametric")),
  tar_target(dharma_panel_gamm,
             plot_dharma_panel(dharma_gamm,    title = "DHARMa: GAMM")),
  tar_target(dharma_panel_gamm_te,
             plot_dharma_panel(dharma_gamm_te, title = "DHARMa: GAMM-te")),
  tar_target(dharma_panel_dropin,
             plot_dharma_panel(dharma_dropin,  title = "DHARMa: Parametric")),

  tar_target(saved_diagnostics,
             save_diagnostics(
               convergence_tbl, pareto_k_tbl, loo_compare_tbl,
               re_variance_tbl, bayes_r2_tbl,
               ppc_panels = list(
                 "GAMM"    = ppc_panel_gamm,
                 "GAMM-te" = ppc_panel_gamm_te,
                 "Parametric" = ppc_panel_dropin
               ),
               dharma_panels = list(
                 "GAMM"    = dharma_panel_gamm,
                 "GAMM-te" = dharma_panel_gamm_te,
                 "Parametric" = dharma_panel_dropin
               ),
               loo_compare_study_tbl = loo_compare_study_tbl,
               kfold_health_tbl = kfold_health_tbl,
               kfold_fold_consistency_tbl = kfold_fold_consistency_tbl
             )),

  tar_target(pred_table,    build_pred_table(fit_gamm, fit_dropin, fit_wi, focal_data)),
  tar_target(error_metrics, compute_error_metrics(pred_table, focal_data)),

  ## ---- figures + tables ---------------------------------------------------
  tar_target(fig1, plot_fig1_data_distributions(focal_data)),
  tar_target(fig2, plot_fig2_one_to_one(pred_table, error_metrics)),
  tar_target(fig3, plot_fig3_environments(sim_envs)),
  tar_target(fig4, plot_fig4_growth(growth_gamm, growth_drop, growth_wi, growth_deb)),
  tar_target(fig5, plot_fig5_atu(  growth_gamm, growth_drop, growth_wi, growth_deb,
                                    sim_envs)),

  # Cross-validation model comparison (revision headline). Built from the
  # comparison tables + per-fold advantage; no refitting.
  tar_target(fold_adv_study,
             fold_advantage(kfold_study_drop, kfold_study_gamm_te,
                            grouped_folds(fit_gamm_te),
                            label_ref = "Parametric", label_alt = "GAMM-te")),
  tar_target(fig_cv,
             plot_fig_cv(loo_compare_tbl, loo_compare_study_tbl, fold_adv_study)),

  tar_target(table_dropin_coefs, summarize_dropin_coefs(fit_dropin, focal_data)),  # for the paper table

  ## ---- write outputs ------------------------------------------------------
  tar_target(saved_figs,    save_figures(list(fig1 = fig1, fig2 = fig2, fig3 = fig3, fig4 = fig4, fig5 = fig5, fig_cv = fig_cv))),
  tar_target(saved_tables,  save_tables(table_dropin_coefs, error_metrics))
)

