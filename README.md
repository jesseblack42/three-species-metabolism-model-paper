[README.md](https://github.com/user-attachments/files/31442631/README.md)
# FHAST metabolism paper — revision pipeline

Reproducible pipeline for the estimation of metabolic parameters for green sturgeon, Chinook salmon, and steelhead.

## Layout

```
revision/
├── _targets.R              # build graph
├── R/
│   ├── load_data.R         # unified loader for respiration_data.xlsx
│   ├── fit_gamm.R          # primary: hierarchical Bayesian GAMM (brms)
│   ├── fit_dropin.R        # secondary: parametric Wisconsin-compatible form, hierarchical (brms)
│   ├── fit_glmmTMB.R       # frequentist sensitivity for both models
│   ├── fit_wisconsin.R     # reproducible nls-based WI fit, with nlsBoot CIs
│   ├── deb_model.R         # hand-rolled DEB-abj implementation (deSolve)
│   ├── amp_params.R        # fetch + cache AmP portal parameters for the three species
│   ├── predictions.R       # marginal/conditional posterior predictions, log accuracy ratio
│   ├── growth_simulation.R # daily growth simulation with posterior uncertainty propagation
│   ├── diagnostics.R       # pp_check, R-hat/ESS, DHARMa-equivalent posterior checks
│   └── plots.R             # Figs 1-5 from the saved targets
├── data/
│   ├── respiration_data.xlsx           # master fish respiration meta-analysis
│   └── (optional) cdec_kwk.csv, cdec_bnd.csv for the growth simulation
├── output/                 # auto-generated: fitted models (.rds), figures, tables
└── tests/                  # testthat-style unit tests for load + DEB
```

## How to run

```r
# from project root
renv::restore()           # one-time: install pinned package versions
targets::tar_make()       # build everything
targets::tar_read(focal_data)  # inspect any intermediate target
```

## Design notes

- **Dual statistical deliverable.** Primary: flexible hierarchical GAMM with splines on log(mass) and temperature, by species and species×life-stage. Secondary: parametric drop-in (Wisconsin-compatible) form with the same hierarchical structure, for direct deployment in agent-based bioenergetic frameworks (FHAST, InSALMO, FB4).
- **DEB-abj built from scratch.** Standard fish DEB model with metamorphosis acceleration, ODEs via deSolve, AmP parameters loaded directly. Replaces NicheMapR.
- **Uncertainty everywhere.** Posterior draws drive Figs 4/5 CIs; AmP parameter SEs propagate into DEB simulation CIs.
- **Single cross-species model.** Three focal species (Chinook, Steelhead, Green sturgeon) in one fit. Supporting-species expansion (Coho, Atlantic, Sockeye, white/lake sturgeon) is a sensitivity check after the first focal-only fit.

See `../REVISION_PLAN.md` for the comment-by-comment cross-reference of Reviewer 1's comments to action items.
