# R/load_data.R --------------------------------------------------------------
#
# Unified loader for `respiration_data.xlsx`. Returns a long tibble where every
# row is one observation of metabolic rate at a known mass × temperature
# (× swim speed, when available), with study and fish-id grouping columns
# ready for hierarchical fitting.
#
# Design choices:
#  * We load from the per-species sheets (Chinook, Steelhead, Green sturgeon)
#    rather than the `whole dataset` sheet, because the per-species sheets are
#    the ones used by the original analysis and we want our results
#    cross-checkable against the existing supplement. `load_full_data()` reads
#    the `whole dataset` sheet for the supporting-species sensitivity check.
#  * Column harmonization happens here, once. Downstream code can assume a
#    fixed schema.
#  * Quality filters and unit conversions match the original `1_MR data
#    loader for 3d plots.rmd` so that pre/post comparisons are apples-to-apples,
#    BUT we now explicitly carry `n` (sample size for group-mean rows) and
#    `author_fishid` (for within-study repeated-measures grouping), neither of
#    which the original code used.
#
# Public functions:
#   load_focal_data(path)  -> tibble (Chinook + Steelhead + Green sturgeon)
#   load_full_data(path)   -> tibble (all species in `whole dataset`)
#
# ----------------------------------------------------------------------------

# Canonical column schema we emit. Anything not in this list is dropped.
.canonical_cols <- c(
  "species",                # cleaned canonical Latin name (Onchorhynchus typo fixed)
  "common_name",            # human-readable (Chinook / Steelhead / Green sturgeon / ...)
  "year", "author", "journal", "study",     # study identity
  "author_fishid",          # within-study fish identifier; NA if not provided
  "mass_g",
  "temperature_c",
  "swimspeed_bls",          # body lengths per second; standardized name
  "mr_mgo2_per_h",          # raw response, mg O2 / hour
  "met_j_per_day",          # derived: J / day (response variable for fitting)
  "n",                      # sample size for the observation (1 if individual)
  "life_stage",             # operational life stage; see assign_life_stage()
  "exogenous_or_endogenous",
  "age_dph",                # if available
  "data_quality"
)

# Species name normalization: fix the typos in the source.
.species_canonical <- c(
  "Onchorhynchus tshawytscha" = "Oncorhynchus tshawytscha",
  "Oncorhynchus tshawytscha"  = "Oncorhynchus tshawytscha",
  "Oncorhyncus mykiss"        = "Oncorhynchus mykiss",
  "Oncorhynchus mykiss"       = "Oncorhynchus mykiss",
  "Acipenser medirostris"     = "Acipenser medirostris",
  "Oncorhynchus kisutch"      = "Oncorhynchus kisutch",
  "Oncorhynchus nerka"        = "Oncorhynchus nerka",
  "Salmo salar"               = "Salmo salar",
  "Acipenser fulvescens"      = "Acipenser fulvescens",
  "Acipenser transmontanus"   = "Acipenser transmontanus",
  "Acipenser baeri"           = "Acipenser baeri",
  "Acipenser baeri medirostris (hybrid)" = "Acipenser baeri x medirostris"
)

.species_common <- c(
  "Oncorhynchus tshawytscha"           = "Chinook",
  "Oncorhynchus mykiss"                = "Steelhead",
  "Acipenser medirostris"              = "Green sturgeon",
  "Oncorhynchus kisutch"               = "Coho",
  "Oncorhynchus nerka"                 = "Sockeye",
  "Salmo salar"                        = "Atlantic salmon",
  "Acipenser fulvescens"               = "Lake sturgeon",
  "Acipenser transmontanus"            = "White sturgeon",
  "Acipenser baeri"                    = "Siberian sturgeon",
  "Acipenser baeri x medirostris"      = "Siberian x Green sturgeon"
)

# Sturgeon species that are eligible for the pooled fit. Used by
# load_pooled_data() to add Acipenser congeners to the three focal species.
# Flatfish and other non-Acipenser/non-Oncorhynchus species in the master
# `whole dataset` sheet (Hippoglossoides, Limanda, Pseudopleuronectes) are
# deliberately excluded — too phylogenetically distant for the borrowing
# argument to be defensible.
.pooled_sturgeon_species <- c(
  "Acipenser medirostris",        # green sturgeon — focal
  "Acipenser transmontanus",      # white sturgeon — supporting
  "Acipenser fulvescens",         # lake sturgeon — supporting
  "Acipenser baeri",              # Siberian sturgeon — supporting
  "Acipenser baeri x medirostris" # Siberian × green hybrid — supporting
)
.pooled_salmonid_species <- c(
  "Oncorhynchus tshawytscha",     # Chinook — focal
  "Oncorhynchus mykiss"           # Steelhead — focal
)

# Energetic conversion used by the original code:
#   met_j_per_day = mr_mgo2_per_h * 24 hours * 19.3 J/mg O2 * 22.4 / 32
# That works out to:
#   24 * 19.3 * 22.4 / 32 = 324.24 J per mg O2-per-h per day.
# We keep the same constant for back-compatibility but name it explicitly.
.J_PER_MGO2_PER_H_PER_DAY <- 24 * 19.3 * 22.4 / 32   # ≈ 324.24

#' Read and harmonize one species sheet.
#'
#' @param path Absolute path to respiration_data.xlsx.
#' @param sheet Sheet name in the workbook.
#' @keywords internal
.read_one_sheet <- function(path, sheet) {
  # `.name_repair = "minimal"` keeps blank trailing/leading column names as
  # empty strings rather than auto-renaming them to ...N (which produces the
  # "New names: `` -> `...37`" warning spam). We drop them downstream by
  # selecting only the columns we recognize.
  raw <- readxl::read_excel(
    path, sheet = sheet,
    na = c("", "NA", "-9999"),
    .name_repair = "minimal"
  )
  # Drop columns whose name is blank (artifacts of trailing empty columns).
  raw <- raw[, nzchar(names(raw)), drop = FALSE]

  # Some sheets have swim speed in m/s, some in cm/s, some only in BL/s.
  # We standardize on body-lengths-per-second (`swimspeed_bls`).
  raw <- dplyr::rename_with(raw, tolower)
  if (!"swimspeed_bodylengths_per_second" %in% names(raw)) {
    stop(sprintf("Sheet '%s' has no swimspeed_bodylengths_per_second column", sheet))
  }
  raw$swimspeed_bls <- as.numeric(raw$swimspeed_bodylengths_per_second)

  # Coerce response and covariates.
  raw$mass_g         <- as.numeric(raw$mass_g)
  raw$temperature_c  <- as.numeric(raw$temperature_c)
  raw$mr_mgo2_per_h  <- as.numeric(raw$mr_mgo2_per_h)
  raw$data_quality   <- suppressWarnings(as.integer(raw$data_quality))
  if (!"n" %in% names(raw))             raw$n <- NA_real_
  if (!"author_fishid" %in% names(raw)) raw$author_fishid <- NA_character_
  raw$n              <- suppressWarnings(as.numeric(raw$n))
  raw$author_fishid  <- as.character(raw$author_fishid)
  raw$author_fishid[raw$author_fishid %in% c("NA", "", "-9999")] <- NA_character_

  # Optional columns: pad if missing.
  for (col in c("life_stage", "exogenous_or_endogenous", "age_dph", "year", "author", "journal")) {
    if (!col %in% names(raw)) raw[[col]] <- NA
  }

  # Species: clean known typos via the canonical map, otherwise leave as-is.
  raw$species <- as.character(raw$species)
  raw$species <- dplyr::coalesce(.species_canonical[raw$species], raw$species)
  raw$common_name <- dplyr::coalesce(.species_common[raw$species], raw$species)

  # Study key: identical to the original code's `paste(author, year, journal)`.
  raw$study <- paste(raw$author, raw$year, raw$journal, sep = ", ")

  raw
}

#' Apply quality filters, drop incomplete cases, derive response.
#'
#' Filters mirror the original script (`1_MR data loader for 3d plots.rmd`)
#' so that fit comparisons against the original analysis are apples-to-apples.
#' Extra logic: we now also carry rows that have no swimspeed (treat as
#' resting / NA) rather than silently dropping them, because the hierarchical
#' fit can handle them via missing-at-random downweighting.
#'
#' @param df                 Tibble from .read_one_sheet().
#' @param require_swimspeed  Drop rows with missing swimspeed_bls.
#' @param quality_cap        Highest data_quality value to admit. Default 1
#'                           preserves the original analysis convention. For
#'                           the sturgeon-pooled sensitivity fit we relax to
#'                           quality_cap = 2 for SUPPORTING species only
#'                           (focal species stay at 1) — see
#'                           load_pooled_data() for the asymmetric handling
#'                           and METHODS_DRAFT_v2.md for the rationale.
#' @keywords internal
.apply_filters <- function(df, require_swimspeed = TRUE, quality_cap = 1L) {
  df <- df[!is.na(df$data_quality) & df$data_quality <= quality_cap, , drop = FALSE]
  df <- df[!is.na(df$mass_g) & df$mass_g > 0, , drop = FALSE]
  df <- df[!is.na(df$temperature_c), , drop = FALSE]
  df <- df[!is.na(df$mr_mgo2_per_h) & df$mr_mgo2_per_h > 0, , drop = FALSE]

  # The original code excluded eggs/embryos because metabolic scaling there
  # is fundamentally different (no exogenous feeding, different respiration
  # mechanism). We do the same, and additionally drop yolk-sac (endogenous-
  # feeding) larvae: their metabolism reflects yolk catabolism rather than
  # the mass-temperature-velocity response we are modeling for free-swimming,
  # exogenously feeding fish. Including them dilutes the per-stratum fit and
  # extrapolates the Wisconsin form into a regime it was never intended for.
  df <- df[!df$life_stage %in% c("egg", "embryo"), , drop = FALSE]
  df <- df[is.na(df$exogenous_or_endogenous) |
             tolower(df$exogenous_or_endogenous) != "endogenous", ,
           drop = FALSE]

  if (isTRUE(require_swimspeed)) {
    df <- df[!is.na(df$swimspeed_bls), , drop = FALSE]
  }

  # n defaults to 1 if missing (treat row as a single individual).
  df$n[is.na(df$n)] <- 1
  df$n[df$n < 1]    <- 1

  df
}

#' Derive metabolic-rate response and any other derived columns.
.derive_response <- function(df) {
  df$met_j_per_day <- df$mr_mgo2_per_h * .J_PER_MGO2_PER_H_PER_DAY
  df
}

#' Assign operational life stage.
#'
#' We use Reviewer 1's suggested salmonid terminology ("parr" / "smolt" /
#' "adult") rather than the original "pre-smolt" / "post-smolt", but the
#' operational thresholds are unchanged (same mass cutoffs, same sturgeon
#' age cutoff). Each row gets a life-stage label that is used as a grouping
#' factor in the hierarchical model.
#'
#' Cutoffs (from the original manuscript, kept for back-compatibility):
#'   * Chinook:    parr if mass < 7.2 g; otherwise smolt; "adult" if life_stage == "adult"
#'   * Steelhead:  parr if mass < 33 g;  otherwise smolt; "adult" if life_stage == "adult"
#'   * Green stg:  "SW intolerant" if age_dph < 134; otherwise "SW tolerant".
#'                 No adult data in our dataset.
#'   * Endogenous feeders (yolk-sac larvae) are kept as a separate stage
#'     in case the supporting-species fit wants them; the focal-only fit
#'     filters them out via require_exogenous=TRUE.
.assign_life_stage <- function(df) {
  stage <- character(nrow(df))
  spp   <- df$species
  mass  <- df$mass_g
  age   <- suppressWarnings(as.numeric(df$age_dph))
  raw_stage <- tolower(as.character(df$life_stage))
  feed  <- tolower(as.character(df$exogenous_or_endogenous))

  # Default: derive from raw_stage if available
  stage <- raw_stage

  # Chinook
  is_chinook <- spp == "Oncorhynchus tshawytscha"
  stage[is_chinook & feed == "exogenous" & mass <  7.2] <- "parr"
  stage[is_chinook & feed == "exogenous" & mass >= 7.2 & raw_stage != "adult"] <- "smolt"
  stage[is_chinook & raw_stage == "adult"] <- "adult"

  # Steelhead
  is_steel <- spp == "Oncorhynchus mykiss"
  stage[is_steel & feed == "exogenous" & mass <  33] <- "parr"
  stage[is_steel & feed == "exogenous" & mass >= 33 & raw_stage != "adult"] <- "smolt"
  stage[is_steel & raw_stage == "adult"] <- "adult"

  # Green sturgeon
  is_gs <- spp == "Acipenser medirostris"
  stage[is_gs & feed == "exogenous" & !is.na(age) & age <  134] <- "SW_intolerant"
  stage[is_gs & feed == "exogenous" & !is.na(age) & age >= 134] <- "SW_tolerant"
  # Fallback: mass-based if age is missing (rare). Use 134-dph-equivalent
  # mass from Allen et al. 2011: roughly 5 g.
  stage[is_gs & feed == "exogenous" & is.na(age) & mass <  5] <- "SW_intolerant"
  stage[is_gs & feed == "exogenous" & is.na(age) & mass >= 5] <- "SW_tolerant"

  # Supporting sturgeon species (white, lake, Siberian, hybrid).
  # These species do not have the same SW_intolerant/SW_tolerant ontogenetic
  # boundary GS does (white and Siberian are anadromous like GS but with
  # different smolt-equivalent transitions; lake sturgeon is freshwater-only).
  # For pooling purposes we use a coarser juvenile/adult split with the
  # threshold set per species so that "adult" maps to sexual maturity:
  #   - Acipenser transmontanus (WS):  adult >= 1.5 kg (rough; AmP Lp=160cm,
  #     mature weight much higher in practice but our data is largely juvenile)
  #   - Acipenser fulvescens (lake):   adult >= 5 kg (mature >> 60 cm TL)
  #   - Acipenser baeri (Siberian):    adult >= 1 kg
  #   - Hybrid:                        adult >= 1 kg
  # Where the raw life_stage column ("adult"/"juvenile") is populated by the
  # original data curator, we trust it.
  for (spp_name in c("Acipenser transmontanus", "Acipenser fulvescens",
                     "Acipenser baeri", "Acipenser baeri x medirostris")) {
    is_sp <- spp == spp_name
    if (!any(is_sp)) next
    raw_adult <- raw_stage == "adult"
    raw_juv   <- raw_stage %in% c("juvenile", "juv", "subadult", "sub-adult", "yoy")
    # Mass-based fallback
    adult_threshold <- switch(spp_name,
      "Acipenser transmontanus"      = 1500,   # 1.5 kg
      "Acipenser fulvescens"         = 5000,   # 5 kg
      "Acipenser baeri"              = 1000,   # 1 kg
      "Acipenser baeri x medirostris"= 1000
    )
    stage[is_sp & raw_juv]                                    <- "juvenile"
    stage[is_sp & raw_adult]                                  <- "adult"
    stage[is_sp & !raw_juv & !raw_adult & mass <  adult_threshold] <- "juvenile"
    stage[is_sp & !raw_juv & !raw_adult & mass >= adult_threshold] <- "adult"
  }

  # Endogenous feeders (yolk-sac larvae) — kept as their own stage
  stage[feed == "endogenous" & !raw_stage %in% c("egg", "embryo")] <- "larvae_endog"

  df$life_stage_op <- factor(stage)
  df
}

#' Public: load focal-species data (Chinook, Steelhead, Green sturgeon).
load_focal_data <- function(path, require_swimspeed = TRUE) {
  sheets <- c("Chinook", "Steelhead", "Green sturgeon")
  parts  <- lapply(sheets, function(s) .read_one_sheet(path, s))
  df     <- dplyr::bind_rows(parts)

  df <- .apply_filters(df, require_swimspeed = require_swimspeed)
  df <- .derive_response(df)
  df <- .assign_life_stage(df)

  # Synthetic fish IDs for rows without author_fishid: collapse them into one
  # study-level pseudo-fish so the (1 | study:author_fishid) random effect
  # doesn't get spuriously inflated by ~half the data being "unique fish".
  df$author_fishid[is.na(df$author_fishid)] <- paste0(
    df$study[is.na(df$author_fishid)], "::unkfish"
  )
  df$fish_id <- paste(df$study, df$author_fishid, sep = " | ")

  # Carry only canonical columns + the operational stage + fish_id.
  keep <- intersect(c(.canonical_cols, "life_stage_op", "fish_id"), names(df))
  df <- df[, keep, drop = FALSE]
  df <- tibble::as_tibble(df)

  # Drop rows where life_stage_op is empty (should be none after filtering).
  df <- df[!is.na(df$life_stage_op) & df$life_stage_op != "", , drop = FALSE]
  df
}

#' Public: load full dataset from the `whole dataset` sheet (for sensitivity
#' check including supporting species).
load_full_data <- function(path, require_swimspeed = TRUE) {
  df <- .read_one_sheet(path, "whole dataset")
  df <- .apply_filters(df, require_swimspeed = require_swimspeed)
  df <- .derive_response(df)
  df <- .assign_life_stage(df)
  df$author_fishid[is.na(df$author_fishid)] <- paste0(
    df$study[is.na(df$author_fishid)], "::unkfish"
  )
  df$fish_id <- paste(df$study, df$author_fishid, sep = " | ")
  keep <- intersect(c(.canonical_cols, "life_stage_op", "fish_id"), names(df))
  df <- df[, keep, drop = FALSE]
  tibble::as_tibble(df[!is.na(df$life_stage_op) & df$life_stage_op != "", , drop = FALSE])
}

#' Public: load focal species + sturgeon congeners (Topology 1 pragmatic pool).
#'
#' Builds the data set for the sturgeon-pooled fit. Returns:
#'   - The three focal species exactly as load_focal_data() does (DQ == 1)
#'   - Plus all Acipenser congeners that appear in the `whole dataset` sheet
#'     (white sturgeon, lake sturgeon, Siberian sturgeon, GS x Siberian
#'     hybrid), admitted at DQ <= supporting_quality_cap (default 2)
#'
#' Excludes salmonid congeners (Coho, Sockeye, Atlantic) and the flatfish
#' species in `whole dataset`. The model formula (in fit_dropin_brms /
#' fit_gamm_brms) is unchanged; the only thing different is the row count
#' and the number of species:life_stage_op strata, which expands from ~8 to
#' ~12-14. The prior on the random-effect SD does the partial pooling
#' across strata; GS strata borrow strength from the supporting sturgeon
#' strata via that shrinkage.
#'
#' Quality-cap asymmetry: focal species are admitted at strict DQ == 1
#' (matching load_focal_data() and the original analysis convention).
#' Supporting sturgeon species are admitted at DQ <= 2 by default, because
#' the strict DQ == 1 filter drops every adult-range sturgeon observation
#' in the master dataset (filling the GS-no-adult-data gap is the entire
#' point of this fit, so silently dropping all the adults defeats it). The
#' DQ=2 flags on the supporting-sturgeon rows are method-protocol asterisks
#' (MMR studies) and length-conversion notes; none are unit-level concerns
#' per the curator's spreadsheet and ad hoc review. Boucher 2018 MMR subset
#' (DQ=3) and Ruer 1987 (DQ=3; native MR_mg_O2_per_kg^0.66_per_hour units)
#' remain excluded at the default cap; flip supporting_quality_cap = 3 to
#' admit them. See METHODS_DRAFT_v2.md for the rationale write-up.
#'
#' @param path Absolute path to respiration_data.xlsx.
#' @param require_swimspeed Drop rows with missing swimspeed_bls.
#' @param supporting_quality_cap Highest DQ to admit for the supporting
#'        (non-focal) sturgeon species. Default 2; set to 3 to also include
#'        Boucher 2018 MMR and Ruer 1987.
#' @return A tibble with one row per observation, same schema as
#'         load_focal_data().
load_pooled_data <- function(path,
                              require_swimspeed = TRUE,
                              supporting_quality_cap = 2L) {
  # Focal: strict DQ == 1, as in load_focal_data().
  focal_sheets <- c("Chinook", "Steelhead", "Green sturgeon")
  focal_parts  <- lapply(focal_sheets, function(s) .read_one_sheet(path, s))
  focal_df     <- dplyr::bind_rows(focal_parts)
  focal_df     <- .apply_filters(focal_df,
                                  require_swimspeed = require_swimspeed,
                                  quality_cap = 1L)

  # Supporting sturgeon: relaxed DQ <= supporting_quality_cap
  full_df <- .read_one_sheet(path, "whole dataset")
  supporting <- setdiff(.pooled_sturgeon_species, "Acipenser medirostris")
  full_df <- full_df[full_df$species %in% supporting, , drop = FALSE]
  full_df <- .apply_filters(full_df,
                             require_swimspeed = require_swimspeed,
                             quality_cap = supporting_quality_cap)

  df <- dplyr::bind_rows(focal_df, full_df)
  df <- .derive_response(df)
  df <- .assign_life_stage(df)
  df$author_fishid[is.na(df$author_fishid)] <- paste0(
    df$study[is.na(df$author_fishid)], "::unkfish"
  )
  df$fish_id <- paste(df$study, df$author_fishid, sep = " | ")
  keep <- intersect(c(.canonical_cols, "life_stage_op", "fish_id"), names(df))
  df <- df[, keep, drop = FALSE]
  df <- tibble::as_tibble(df)
  df[!is.na(df$life_stage_op) & df$life_stage_op != "", , drop = FALSE]
}

# ----------------------------------------------------------------------------
# Sanity-check function (callable interactively)
# ----------------------------------------------------------------------------

#' Print a one-screen summary of the loaded data.
summarize_load <- function(df) {
  cat(sprintf("Rows: %d   Studies: %d   Fish: %d\n",
              nrow(df), dplyr::n_distinct(df$study), dplyr::n_distinct(df$fish_id)))
  cat("\nBy species x life stage:\n")
  print(dplyr::count(df, common_name, life_stage_op))
  cat("\nGroup-mean rows (n>1):\n")
  print(dplyr::count(df[df$n > 1, ], common_name))
  cat("\nMass / temperature ranges:\n")
  print(dplyr::summarize(
    dplyr::group_by(df, common_name),
    mass_min = min(mass_g),
    mass_max = max(mass_g),
    T_min    = min(temperature_c),
    T_max    = max(temperature_c),
    v_min    = min(swimspeed_bls, na.rm = TRUE),
    v_max    = max(swimspeed_bls, na.rm = TRUE),
    .groups  = "drop"
  ))
  invisible(df)
}


# Interactive sanity-check examples (not auto-run; previously this file had
# bare `load_full_data(...)` calls at the bottom that broke tar_make() when
# the working directory wasn't the project root):
#
#   source("R/load_data.R")
#   focal_data  <- load_focal_data(here::here("data", "respiration_data.xlsx"))
#   full_data   <- load_full_data(here::here("data", "respiration_data.xlsx"))
#   pooled_data <- load_pooled_data(here::here("data", "respiration_data.xlsx"))
#   summarize_load(pooled_data)
#
# Then from the targets pipeline:
#   tar_make(focal_data)              # fast, focal sheets only
#   tar_make(pooled_data)              # fast, focal + sturgeon congeners
#   tar_invalidate(fit_dropin)
#   tar_make(fit_dropin)               # the long Stan refit
#   tar_read(fit_dropin)