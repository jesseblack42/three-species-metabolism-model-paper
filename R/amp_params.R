# R/amp_params.R ------------------------------------------------------------
#
# Fetch DEB parameter sets from the Add my Pet (AmP) collection.
# https://www.bio.vu.nl/thb/deb/deblab/add_my_pet/
#
# Each species in AmP has an entry with a results_<Genus_species>.mat file
# (the canonical parameter set) and a parameter table page in HTML. We do
# NOT want to require MATLAB to read .mat files, so we parse the HTML
# parameter table, which is human-and-machine readable and includes both
# point estimates and the "freed" parameters used by AmP for re-estimation.
#
# Parameters we need (DEB-abj standard fish model):
#   p_Am        : maximum specific assimilation rate (J/cm^2/d)
#   v           : energy conductance (cm/d)
#   kap         : allocation fraction to soma (-)
#   kap_R       : reproduction efficiency (-)
#   p_M         : volume-specific somatic maintenance (J/cm^3/d)
#   p_T         : surface-specific somatic maintenance (J/cm^2/d) (often 0)
#   k_J         : maturity maintenance rate coefficient (1/d)
#   E_G         : specific cost of structure (J/cm^3)
#   E_Hb        : maturity at birth (J)
#   E_Hj        : maturity at metamorphosis (J)
#   E_Hp        : maturity at puberty (J)
#   h_a         : aging acceleration (1/d^2)
#   s_G         : Gompertz stress coefficient (-)
#   T_A         : Arrhenius temperature (K)
#   T_AL,T_AH   : low / high boundary Arrhenius temps (K) [if present]
#   T_L, T_H    : low / high boundary temperatures (K)    [if present]
#   T_ref       : reference temperature (K) — typically 293.15 K (20 C)
#   del_M       : shape coefficient (-)
#
# We cache the fetched table as a tibble; downstream code in deb_model.R
# consumes it.
# ----------------------------------------------------------------------------

#' AmP species ID expected for our three focal fishes (URL-safe).
.amp_url <- function(species_id) {
  paste0("https://www.bio.vu.nl/thb/deb/deblab/add_my_pet/entries_web/",
         species_id, "/", species_id, "_res.html")
}

#' Fetch the parameter table for one species from AmP and parse it.
#'
#' @param species_id  AmP entry ID like "Oncorhynchus_tshawytscha".
#' @return A tibble with columns parameter, value, unit, free, description.
#' @keywords internal
.fetch_amp_one <- function(species_id) {
  url  <- .amp_url(species_id)
  html <- tryCatch(rvest::read_html(url),
                   error = function(e) stop(sprintf(
                     "Could not fetch AmP entry for %s from %s: %s",
                     species_id, url, conditionMessage(e))))

  # AmP entry pages have several tables; the parameter table is the first
  # one whose header includes "symbol" and "value".
  tables <- rvest::html_table(html, fill = TRUE)
  param_tbl <- NULL
  for (t in tables) {
    nm <- tolower(names(t))
    if (length(nm) >= 3 &&
        any(grepl("symbol", nm)) &&
        any(grepl("value",  nm))) {
      param_tbl <- t
      break
    }
  }
  if (is.null(param_tbl)) {
    # Diagnostic: list what tables WERE on the page so the user knows
    # whether the AmP URL/schema has changed or whether they should add a
    # primary_pars.csv for this species instead.
    header_summary <- vapply(seq_along(tables), function(i) {
      sprintf("  [%d] cols = (%s)", i,
              paste(names(tables[[i]]), collapse = ", "))
    }, character(1))
    stop(sprintf(
      paste0("Could not locate a 'symbol'+'value' parameter table on %s.\n",
             "Tables found on this page:\n%s\n\n",
             "Resolution: either (a) the AmP page schema has changed and ",
             ".fetch_amp_one() needs an updated header-match rule, or (b) ",
             "the species's primary parameters live on a different URL ",
             "(some AmP entries split predictions from parameters). The ",
             "simplest fix is to hand-curate ",
             "data/amp_reference/%s_primary_pars.csv with the symbols and ",
             "values from the AmP entry; load_primary_pars() will pick it ",
             "up automatically and skip the scrape."),
      url,
      paste(header_summary, collapse = "\n"),
      species_id))
  }

  # Normalize column names
  names(param_tbl) <- tolower(gsub("\\s+", "_", names(param_tbl)))
  pt <- tibble::as_tibble(param_tbl)
  pt$species_id <- species_id
  pt
}

#' Load a hand-curated primary-parameters CSV for one species.
#'
#' Some species in the project either (a) have no AmP entry, or (b) have an
#' AmP entry whose primary-parameters table isn't reachable from the
#' `<species>_res.html` URL that `.fetch_amp_one()` knows about. For those
#' species we maintain a hand-curated `<species_id>_primary_pars.csv` in
#' `data/amp_reference/` whose columns are at minimum `symbol` and `value`
#' (and may include `unit`, `description`, `source_role`). When this file
#' exists, `fetch_amp_params()` prefers it over the live scrape.
#'
#' @param species_id Character, AmP-style species ID.
#' @param dir        Directory containing `<species_id>_primary_pars.csv`.
#' @return A tibble shaped like `.fetch_amp_one()` output (with `symbol`,
#'         `value`, and a `source` column tagging the origin), or NULL if
#'         the file isn't present.
load_primary_pars <- function(species_id,
                               dir = here::here("data", "amp_reference")) {
  path <- file.path(dir, paste0(species_id, "_primary_pars.csv"))
  if (!file.exists(path)) return(NULL)
  tbl <- readr::read_csv(path, show_col_types = FALSE)
  if (!all(c("symbol", "value") %in% names(tbl))) {
    stop(sprintf(
      "%s must have at least 'symbol' and 'value' columns; got: %s",
      path, paste(names(tbl), collapse = ", ")))
  }
  tbl$species_id <- species_id
  tbl$source     <- "primary_pars_csv"
  tibble::as_tibble(tbl)
}

#' Fetch DEB parameter sets for a vector of species IDs.
#'
#' Resolution order, per species:
#'   1. If `data/amp_reference/<species_id>_primary_pars.csv` exists, use it
#'      (no network call). This is the offline-first path; it is also the
#'      escape hatch for species whose AmP entry can't be scraped reliably.
#'   2. Otherwise, hit the live AmP HTML page via `.fetch_amp_one()` and
#'      cache the parsed tibble as `<cache_dir>/<species_id>.rds`.
#'
#' Either path returns a tibble with at least `symbol` and `value` columns
#' that `as_deb_pars()` can consume. A `source` column on each row records
#' whether it came from a primary-pars CSV or the live scrape.
#'
#' @param species_ids  Character vector of AmP-style species IDs.
#' @param cache_dir    Where to cache the live-scraped tibbles as .rds.
#' @param ref_dir      Where to look for primary_pars.csv files.
#' @return A named list of tibbles, one per species.
fetch_amp_params <- function(species_ids,
                              cache_dir = here::here("output", "amp_cache"),
                              ref_dir   = here::here("data", "amp_reference")) {
  fs::dir_create(cache_dir)
  out <- vector("list", length(species_ids))
  names(out) <- species_ids
  for (sp in species_ids) {
    pars_csv <- load_primary_pars(sp, dir = ref_dir)
    if (!is.null(pars_csv)) {
      message(sprintf("Using primary_pars.csv for %s (offline source)", sp))
      out[[sp]] <- pars_csv
      next
    }
    cache <- file.path(cache_dir, paste0(sp, ".rds"))
    if (file.exists(cache)) {
      out[[sp]] <- readRDS(cache)
    } else {
      out[[sp]] <- .fetch_amp_one(sp)
      saveRDS(out[[sp]], cache)
    }
  }
  out
}

#' Load the cached AmP reference snapshot for one species.
#'
#' These snapshots live in `data/amp_reference/<species_id>_*.csv` (+ a
#' `_meta.yaml` and `_bibliography.csv`). They are NOT the primary parameter
#' set used by the simulation (that still comes from the live scrape via
#' `fetch_amp_params()`); they document the AmP entry's fit quality and
#' pseudo-data values so the live scrape can be sanity-checked and so the
#' manuscript Methods/Discussion can cite specific numbers without re-fetching.
#'
#' @param species_id Character, AmP entry ID (e.g., "Oncorhynchus_tshawytscha").
#' @param dir        Directory containing the reference files.
#' @return Named list with components `meta`, `zero_variate`, `pseudo_data`,
#'         `univariate_re`, `bibliography`. Any missing file becomes NULL.
load_amp_reference <- function(species_id,
                                dir = here::here("data", "amp_reference")) {
  read_if_present <- function(path, reader = readr::read_csv) {
    if (file.exists(path)) reader(path, show_col_types = FALSE) else NULL
  }
  p <- function(suffix) file.path(dir, paste0(species_id, "_", suffix))
  list(
    meta          = if (file.exists(p("meta.yaml"))) yaml::read_yaml(p("meta.yaml")) else NULL,
    # AmP-style entry components (Chinook, Steelhead, GS use these)
    zero_variate  = read_if_present(p("zero_variate.csv")),
    pseudo_data   = read_if_present(p("pseudo_data.csv")),
    univariate_re = read_if_present(p("univariate_re.csv")),
    # Paper-style entry components (Salmo_salar uses these; AmP species may
    # also gain these later as offline fallbacks)
    primary_pars        = read_if_present(p("primary_pars.csv")),
    sensitivity         = read_if_present(p("sensitivity.csv")),
    validation          = read_if_present(p("validation.csv")),
    application_summary = read_if_present(p("application_summary.csv")),
    # Common to both styles
    bibliography  = read_if_present(p("bibliography.csv"))
  )
}

#' Sanity-check a live AmP fetch against the cached reference snapshot.
#'
#' Compares the pseudo-data symbols present in both the live scrape (parsed
#' into a flat tibble by `.fetch_amp_one()`) and the cached reference. Issues
#' a `warning()` (not an error) if any pseudo-data value drifts by more than
#' `tol` in relative terms — drift implies the AmP entry has been re-fit
#' since the cache was made and the manuscript values should be re-cited.
#'
#' @param amp_tbl   Tibble from `.fetch_amp_one()` or `fetch_amp_params()[[sp]]`.
#' @param reference List from `load_amp_reference()`.
#' @param tol       Maximum relative drift before warning. Default 1%.
#' @return Invisibly returns a tibble of comparison rows; called for the
#'         side-effect (warning).
check_amp_fetch_against_reference <- function(amp_tbl, reference, tol = 0.01) {
  pd_ref <- reference$pseudo_data
  if (is.null(pd_ref) || nrow(pd_ref) == 0) {
    warning("No cached pseudo-data to check against; skipping AmP fetch sanity check.")
    return(invisible(NULL))
  }
  # Strip braces/brackets from symbols so {p_Am} matches p_Am etc. in the cache.
  norm <- function(s) gsub("[\\[\\]\\{\\}]", "", s, perl = TRUE)
  amp  <- amp_tbl
  amp$symbol_norm <- norm(amp$symbol)
  pd_ref$symbol_norm <- norm(pd_ref$symbol)

  cmp <- merge(pd_ref[, c("symbol_norm", "fitted_value")],
               amp[, c("symbol_norm", "value")],
               by = "symbol_norm", all.x = TRUE)
  cmp$value <- suppressWarnings(as.numeric(cmp$value))
  cmp$rel_diff <- abs(cmp$value - cmp$fitted_value) / abs(cmp$fitted_value)

  drift <- cmp[!is.na(cmp$rel_diff) & cmp$rel_diff > tol, ]
  if (nrow(drift) > 0) {
    warning(sprintf(
      "AmP live fetch drifted from cached reference on %d pseudo-data symbols (tol = %g): %s",
      nrow(drift), tol,
      paste(sprintf("%s (ref=%.4g, live=%.4g, rel=%.2g)",
                    drift$symbol_norm, drift$fitted_value, drift$value, drift$rel_diff),
            collapse = "; ")))
  }
  invisible(tibble::as_tibble(cmp))
}

#' Convert the long parameter table into a named list usable by deb_simulate().
#'
#' Pulls the canonical DEB parameters out of the input table by symbol name.
#' Returns NA for any parameter not present.
#'
#' The input `amp_tbl` may originate from either:
#'   - the live AmP scrape via `.fetch_amp_one()` (symbols often delimited
#'     with curly braces `{p_Am}` for surface-area-specific quantities and
#'     square brackets `[p_M]` for volume-specific quantities)
#'   - a hand-curated `<species>_primary_pars.csv` via `load_primary_pars()`
#'     (symbols may use the same delimiters or the bare names)
#'
#' Symbol matching strips `[`, `]`, `{`, `}`, and backslashes on both sides
#' so it doesn't matter which convention the source uses. Names containing
#' `_derived` are also stripped — the cache may include derived quantities
#' like `{p_Am}_derived` for documentation purposes alongside the primary
#' parameters.
#'
#' @param amp_tbl Tibble with at least `symbol` and `value` columns.
#' @return A named list of DEB parameter values (NA for any missing symbol).
as_deb_pars <- function(amp_tbl) {
  norm <- function(s) {
    s <- gsub("[\\[\\]\\{\\}\\\\]", "", s, perl = TRUE)
    s <- gsub("_derived$", "", s)
    trimws(s)
  }
  sym_norm <- norm(amp_tbl$symbol)
  v <- function(sym) {
    rows <- which(sym_norm == sym)
    if (length(rows) == 0) return(NA_real_)
    suppressWarnings(as.numeric(amp_tbl$value[rows[1]]))
  }
  pars <- list(
    p_Am  = v("p_Am"),
    v     = v("v"),
    kap   = v("kap"),
    kap_R = v("kap_R"),
    p_M   = v("p_M"),
    p_T   = v("p_T"),
    k_J   = v("k_J"),
    E_G   = v("E_G"),
    E_Hb  = v("E_Hb"),
    E_Hj  = v("E_Hj"),
    E_Hp  = v("E_Hp"),
    h_a   = v("h_a"),
    s_G   = v("s_G"),
    T_A   = v("T_A"),
    T_AL  = v("T_AL"),
    T_AH  = v("T_AH"),
    T_L   = v("T_L"),
    T_H   = v("T_H"),
    T_ref = v("T_ref"),
    del_M = v("del_M"),
    L_m   = v("L_m"),               # max observed length (Strople-style)
    z     = v("z")                  # AmP zoom factor; used to derive {p_Am}
  )

  # AmP's `pars_init_*.m` files store the zoom factor `z` rather than the
  # surface-area-specific assimilation rate `{p_Am}` directly. The AmP MATLAB
  # toolbox derives {p_Am} = z * [p_M] / kap at load time. We replicate that
  # here so the simulation has a non-NA {p_Am} for any species sourced from
  # an AmP pars_init.m file (where p_Am is absent but z is present).
  if (is.na(pars$p_Am) &&
      !is.na(pars$z) && !is.na(pars$p_M) && !is.na(pars$kap)) {
    pars$p_Am <- pars$z * pars$p_M / pars$kap
  }
  # Similarly, L_m = z under AmP's default shape conventions. Used by the
  # initial-condition heuristic in deb_simulate().
  if (is.na(pars$L_m) && !is.na(pars$z)) {
    pars$L_m <- pars$z
  }

  pars
}
