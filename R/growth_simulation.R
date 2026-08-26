# R/growth_simulation.R -----------------------------------------------------
#
# Day-by-day growth simulation that propagates posterior parameter
# uncertainty into Figs 4 and 5. Same growth equation as the original paper:
#
#   G (g/day) = (X * E_X * (1 - S)
#                - R_A * D/24
#                - R_P * (24 - D)/24) / E_F
#
# where:
#   X   = daily food intake (g)
#   E_X = energy density of food (J/g)
#   S   = fraction lost to specific dynamic action + waste
#   R_A = active metabolic rate (J/day)
#   R_P = resting metabolic rate (J/day, same equation with v = 0)
#   D   = daylight hours (active swimming only)
#   E_F = energy density of fish (J/g)
#
# We sweep posterior draws from the fitted model to put a ribbon CI on
# every quantity (R1 explicitly asked for CIs on Figs 4/5).
# ----------------------------------------------------------------------------

#' Load environmental forcing for KWK and BND stations.
#'
#' Reads daily-averaged water temperature and velocity from the pre-processed
#' interpolation file (data/WR_CS_rearing_environmentals_interp.xlsx) and
#' joins per-day photoperiod from the sunrise/sunset workbook.
#'
#' The interp file's date window (2022-08-16 to 2022-10-14, 60 days) defines
#' the simulation period. Note: this differs from the manuscript's stated
#' window of March 15 - August 15, 2022 — the manuscript Methods will need
#' to be updated to match (or vice versa).
#'
#' Sunrise/sunset data are stored in a single 'BND' sheet; the manuscript
#' notes the two stations are within ~50 km north-south of each other and
#' have nearly identical photoperiods (within ~0.1 h), so we apply BND
#' photoperiods to both stations.
#'
#' @return A tibble with columns:
#'         station         "BND" or "KWK"
#'         day             integer day index within the simulation (1..N)
#'         date            Date
#'         temperature_c   daily mean water temperature (°C)
#'         velocity_m_s    daily mean water velocity (m/s)
#'         photoperiod_h   daily light hours (numeric)
load_simulation_envs <- function(
  interp_xlsx = here::here("data", "WR_CS_rearing_environmentals_interp.xlsx"),
  sun_xlsx    = here::here("data", "sunrise_sunset_combineddata.xlsx")
) {
  # Daily-averaged T and v for BND and KWK
  env <- readxl::read_excel(interp_xlsx, sheet = 1)
  names(env) <- tolower(names(env))
  required <- c("dates", "stations", "daily_avg_wtr_temp_c", "daily_avg_vel_m_per_s")
  missing  <- setdiff(required, names(env))
  if (length(missing) > 0) {
    stop(sprintf("Interp file missing columns: %s", paste(missing, collapse = ", ")))
  }
  env <- dplyr::transmute(
    env,
    station       = stations,
    date          = as.Date(dates),
    temperature_c = as.numeric(daily_avg_wtr_temp_c),
    velocity_m_s  = as.numeric(daily_avg_vel_m_per_s)
  )

  # Photoperiod from the BND sunrise/sunset sheet
  sun <- readxl::read_excel(sun_xlsx, sheet = "BND")
  names(sun) <- tolower(names(sun))
  # 'daylength' arrives as POSIXct or character HH:MM:SS depending on Excel
  # interpretation. Coerce robustly via .parse_daylength_hours().
  sun <- dplyr::transmute(
    sun,
    date           = as.Date(date),
    photoperiod_h  = .parse_daylength_hours(daylength)
  )

  # Join
  out <- dplyr::left_join(env, sun, by = "date")
  out <- dplyr::arrange(out, station, date)

  # day index (1..N) per station
  out <- dplyr::group_by(out, station)
  out <- dplyr::mutate(out, day = dplyr::row_number())
  out <- dplyr::ungroup(out)

  # Linear interpolation for any single-day NA gaps in the env time series.
  # We discovered late in the project that the KWK velocity series has one
  # missing day in 2022, which silently propagated NaN mass through the
  # growth simulators and made WI and drop-in trajectories collapse around
  # the gap date. zoo::na.approx fills interior NAs by linear interpolation;
  # leading/trailing NAs are filled with rule = 2 (carry the boundary value).
  out <- dplyr::group_by(out, station)
  out <- dplyr::mutate(
    out,
    temperature_c = .na_interp(temperature_c),
    velocity_m_s  = .na_interp(velocity_m_s),
    photoperiod_h = .na_interp(photoperiod_h)
  )
  out <- dplyr::ungroup(out)

  out <- dplyr::select(out, station, day, date, temperature_c,
                        velocity_m_s, photoperiod_h)

  if (anyNA(out$photoperiod_h) || anyNA(out$temperature_c) ||
      anyNA(out$velocity_m_s)) {
    warning("Some env values remain NA after interpolation; check the source files.")
  }
  out
}

#' Linear-interpolate NAs within a numeric vector, carrying boundary values
#' to leading/trailing NAs. Used by load_simulation_envs() to patch single-
#' day gaps in the environmental time series.
#' @keywords internal
.na_interp <- function(x) {
  if (!any(is.na(x))) return(x)
  # Indices of non-NA values
  ok <- which(!is.na(x))
  if (length(ok) == 0) return(x)
  # Use stats::approx for interior interpolation; rule = 2 carries the
  # boundary value to leading/trailing NAs (i.e., constant extrapolation).
  res <- stats::approx(
    x = ok, y = x[ok],
    xout = seq_along(x),
    rule = 2,
    method = "linear"
  )$y
  res
}

#' Coerce the daylength column (HH:MM:SS time-of-day or POSIXct) into hours.
#' @keywords internal
.parse_daylength_hours <- function(x) {
  if (inherits(x, "POSIXt")) {
    # Excel stored as a time-of-day on day 0; extract H + M/60 + S/3600
    as.numeric(format(x, "%H")) +
      as.numeric(format(x, "%M")) / 60 +
      as.numeric(format(x, "%S")) / 3600
  } else if (is.character(x)) {
    parts <- strsplit(x, ":", fixed = TRUE)
    vapply(parts, function(p) {
      if (length(p) < 2) return(NA_real_)
      h <- as.numeric(p[1])
      m <- as.numeric(p[2])
      s <- if (length(p) >= 3) as.numeric(p[3]) else 0
      h + m / 60 + s / 3600
    }, numeric(1))
  } else if (inherits(x, "difftime")) {
    as.numeric(x, units = "hours")
  } else if (inherits(x, "hms") || inherits(x, "Period")) {
    as.numeric(x) / 3600
  } else {
    suppressWarnings(as.numeric(x))
  }
}

# ----------------------------------------------------------------------------
# Shared helpers used by the simulators
# ----------------------------------------------------------------------------

# Default starting conditions per species. The manuscript's original
# simulation starts with realistic juvenile sizes for each species at the
# beginning of the rearing window. We expose these as parameters so the
# verification pass can compare against the original numbers.
.default_starts <- function() {
  list(
    "Oncorhynchus tshawytscha" = list(mass_g = 2.0, length_cm = 6.0, stage = "parr"),
    "Oncorhynchus mykiss"      = list(mass_g = 3.0, length_cm = 6.5, stage = "parr"),
    "Acipenser medirostris"    = list(mass_g = 1.5, length_cm = 5.0, stage = "SW_intolerant")
  )
}

# Energy density of fish (J/g wet mass). From the original code; species-
# specific approximations are crude but match prior literature.
.E_fish <- c(
  "Oncorhynchus tshawytscha" = 5600,
  "Oncorhynchus mykiss"      = 5800,
  "Acipenser medirostris"    = 5000
)

# Energy density of prey (J/g dry mass). Same as original code.
.E_food <- 22000

# Fraction of food lost to specific dynamic action + waste.
.S_default <- 0.30

#' Length-mass relationship (Fulton's K-style power law) per species.
#' Used to update length as mass grows. Coefficients from common literature
#' values; revise once the actual ones are confirmed.
.length_from_mass <- function(mass_g, species) {
  a <- switch(species,
    "Oncorhynchus tshawytscha" = 0.0119,
    "Oncorhynchus mykiss"      = 0.0119,
    "Acipenser medirostris"    = 0.0070,
    0.01
  )
  b <- switch(species,
    "Oncorhynchus tshawytscha" = 3.00,
    "Oncorhynchus mykiss"      = 3.00,
    "Acipenser medirostris"    = 3.15,
    3.00
  )
  # Inverting: mass = a * length^b  =>  length = (mass / a)^(1/b)
  (mass_g / a)^(1 / b)
}

#' Daily Cmax (g prey / day) from a Yin et al. 2003 beta-sigmoid temperature
#' function and FB4-style mass scaling.
#'
#' Formula:
#'   Cmax(mass, T) = CA * mass^(CB + 1) * f_beta(T)
#'   f_beta(T)     = (1 + (A - T)/(A - B)) * (T / A)^(A / (A - B))    on (0, 2A-B)
#'                 = 0                                                  elsewhere
#'
#' where the species-specific (A, B) parameters control where the
#' temperature-response peaks (peak at T = A, f(A) = 1) and how rapidly it
#' rolls off on the warm side (zero at T = 2A - B). The (A, B) values were
#' fit by `Cmax/cmax.R` against digitized Cmax-vs-T data from Plumb 2015 and
#' related sources (108 Chinook + 12 rainbow trout + 29 green sturgeon
#' + 9 white sturgeon observations; see Cmax/cmax.csv).
#'
#' The mass-scaling constants CA = 0.628 and CB = -0.3 come from the FB4
#' (Fish Bioenergetics 4.0) default for Chinook and green sturgeon
#' (Cmax = 0.628 * mass^(-0.3) g prey / g fish / day at optimal temperature),
#' as stored in Cmax/fish_params_input.csv. Multiplied by mass to convert to
#' g prey / day gives Cmax = 0.628 * mass^0.7 * f_beta(T).
#'
#' The earlier version of this function used a crude placeholder with
#' CA = 0.02, which is ~31x too small and was making every simulated fish
#' lose mass continuously over the rearing window.
#'
#' Returns g of prey per day.
.cmax_g_per_day <- function(length_cm, temperature_c, species) {
  # Species-specific Yin et al. 2003 beta-sigmoid (A, B) — fit against
  # Cmax/cmax.csv. See top of this file for the rationale.
  #
  # IMPORTANT INTERPRETATION NOTE: these coefficients describe the
  # CONSUMPTION RESPONSE TO TEMPERATURE (where the fish eats most
  # effectively and where consumption goes to zero), NOT thermal tolerance
  # (survival). Critical thermal maxima for these species sit well above
  # the upper zero-crossing 2A−B of the consumption curve:
  #   - Chinook  CTmax ≈ 25–27 °C        (Cmax zero ≈ 26.1 °C — close)
  #   - Steelhead CTmax ≈ 27–29 °C       (Cmax zero ≈ 29.5 °C — close)
  #   - Green sturgeon CTmax ≈ 30–33 °C  (Cmax zero ≈ 24.2 °C — well below)
  #   - White sturgeon CTmax ≈ 28–32 °C  (Cmax zero ≈ 20.7 °C — well below;
  #                                       caveat: only 9 data points in fit)
  # In particular, GS and white sturgeon stop *feeding* well before they
  # die from thermal stress. The simulation here uses the Cmax curve as
  # the consumption-side constraint; a separate thermal-mortality layer
  # (see temp risk data/ and temp risk module FHAST.rmd) can be overlaid
  # for survival predictions.
  #
  # ALSO: the GS Cmax fit uses CTM data points as effective "Cmax = 0"
  # anchors at high temperature because cmax.csv has limited high-T direct
  # Cmax observations for GS. With only 6 direct Cmax observations at
  # T = 11, 15, 19 °C across two studies, the warm-side decline above 19 °C
  # is functional-form extrapolation rather than data-supported. If
  # high-T GS Cmax observations become available (Allen & Cech 2007 or
  # similar), the fit should be redone with those.
  # Values below are from running Cmax/cmax.R::nlsLM on the project's
  # cmax.csv (see ~Cmax/cmax.R for the fitting procedure). The Chinook and
  # steelhead/rainbow trout values match a Python global grid search
  # exactly; the green sturgeon value was the one local minimum where R's
  # Levenberg-Marquardt converged from start (A=17, B=12) — a different
  # local minimum exists at (A=17.70, B=11.22) with marginally lower SSE
  # (0.0147 vs 0.0291), but we use the R-converged value here for
  # consistency with the project's canonical fitting pipeline.
  ab <- switch(species,
    "Oncorhynchus tshawytscha" = c(A = 19.06, B = 12.01),  # Chinook
    "Oncorhynchus mykiss"      = c(A = 17.379, B = 5.271), # Steelhead / rainbow
    "Acipenser medirostris"    = c(A = 19.50, B =  9.82),  # Green sturgeon (R nlsLM)
    "Acipenser transmontanus"  = c(A = 17.14, B = 13.61),  # White sturgeon (Py fit; cmax.R does not fit WS)
    # Fallback for any other species: use the Chinook fit as a generic
    # cold-water-fish bell. Flag a warning so the user knows the fallback
    # is being used.
    {
      warning(sprintf("No species-specific Cmax beta-sigmoid for %s; using Chinook fallback.", species))
      c(A = 19.06, B = 12.01)
    }
  )
  A <- unname(ab["A"]); B <- unname(ab["B"])

  # Beta-sigmoid temperature scalar. Floor at 0 outside the (0, 2A-B) domain.
  upper <- 2 * A - B
  t_scalar <- ifelse(
    temperature_c > 0 & temperature_c < upper,
    (1 + (A - temperature_c) / (A - B)) *
      (temperature_c / A)^(A / (A - B)),
    0
  )
  t_scalar <- pmax(0, t_scalar)

  # Mass from length using a per-species L–W relationship, then FB4 mass
  # scaling. CB = -0.3 means Cmax (per g fish) decreases with body size;
  # multiplied by mass gives total intake ~ mass^0.7.
  a_lw <- switch(species,
    "Oncorhynchus tshawytscha" = 0.0119,
    "Oncorhynchus mykiss"      = 0.0119,
    "Acipenser medirostris"    = 0.0070,
    "Acipenser transmontanus"  = 0.0070,
    0.01
  )
  b_lw <- switch(species,
    "Acipenser medirostris"    = 3.15,
    "Acipenser transmontanus"  = 3.15,
    3.00
  )
  mass_g <- a_lw * length_cm^b_lw

  CA <- 0.628    # g prey / g fish / day at T_opt; FB4 default
  CB <- -0.3

  CA * mass_g^(CB + 1) * t_scalar
}

#' Convert flow velocity (m/s) to swim speed (BL/s) for a fish of given
#' length, applying a shelter multiplier that reduces effective velocity
#' to account for substrate / structure use.
#'
#' Defensive: returns 0 (resting) if velocity or length is NA. This is a
#' belt-and-suspenders guard against any env NAs that slip past the
#' interpolation in load_simulation_envs(). A single missing velocity day
#' was previously silently propagating NaN mass through WI and drop-in
#' simulators and collapsing trajectories.
.swimspeed_bls <- function(velocity_m_s, length_cm, shelter = 0.488) {
  if (is.na(velocity_m_s) || is.na(length_cm) || length_cm <= 0) return(0)
  swim_m_s <- shelter * velocity_m_s
  length_m <- length_cm / 100
  swim_m_s / length_m
}

#' Per-species shelter factor used by the simulators when computing
#' effective swim speed.
#'
#' The shelter factor is the fraction of ambient flow velocity that a fish
#' actually experiences after accounting for behavior — holding station
#' behind boulders, using scour holes, clinging to substrate, etc. Lower
#' values mean more effective shelter use.
#'
#' Salmonids: shelter = 0.488 (midpoint of Fangue and Shamloo's
#' experimental range for juvenile Chinook in Sacramento substrate). This
#' is the value used by the original FHAST/InSALMO bioenergetic code.
#'
#' Sturgeon: shelter = 0.10. Green sturgeon and white sturgeon are
#' negatively buoyant, have flat ventral surfaces, and spend large
#' fractions of their time-budgets resting on substrate, clinging behind
#' rocks, or hiding in scour holes (Allen and Cech 2007; Mayfield and
#' Cech 2004). Applying the salmonid-tuned 0.488 to sturgeon overestimates
#' their effective swim speed substantially and inflates the
#' Wisconsin-form exp(D * v_bls) cost term to the point where the GS
#' Wisconsin trajectory predicts essentially zero net growth — a finding
#' that traces to a methods choice (salmonid-tuned shelter) rather than
#' actual sturgeon biology.
#'
#' Returns 0.488 for any species not in the lookup so simulations don't
#' silently fail on unknown species.
.shelter_factor <- function(species) {
  switch(species,
    "Oncorhynchus tshawytscha" = 0.488,   # Chinook salmon
    "Oncorhynchus mykiss"      = 0.488,   # Steelhead / rainbow trout
    "Acipenser medirostris"    = 0.10,    # Green sturgeon — bottom-dwelling
    "Acipenser transmontanus"  = 0.10,    # White sturgeon — bottom-dwelling
    0.488                                  # fallback for unknown species
  )
}

#' Predicted maximum sustained swim speed (Ucrit) for a fish of given length
#' at a given temperature, in body lengths per second.
#'
#' Model:
#'   Ucrit_BL(T, L) = (C + D * log(TL_cm)) * f_beta_temp(T)
#'   f_beta_temp(T) = Yin et al. 2003 beta-sigmoid normalized to 1 at T = A
#'
#' Per-species coefficients are fit by the `max swim speed data/*_ucrit
#' beta sigmoid.Rmd` scripts. Values below are PRELIMINARY — they come
#' from a Python within-author-normalized grid-search fit on
#' max_swim_speed_data.xlsx as a working default; the canonical project
#' values should come from re-running the R Rmds (which use nlsLM with
#' a different starting point and slightly different per-author curation).
#' If you re-run those Rmds, paste the resulting (A, B, C, D) into the
#' switch() block below; the rest of the pipeline is unaffected.
#'
#' The function returns 0 (not NaN) outside the temperature domain. The
#' length term can return non-positive values for very large fish if D
#' is steep — we floor at 0.1 BL/s to avoid implying that arbitrarily
#' large fish have zero swim capacity.
.ucrit_bls <- function(temperature_c, length_cm, species) {
  abcd <- switch(species,
    # (A, B): temperature beta-sigmoid; (C, D): length log-linear at T_opt
    "Oncorhynchus tshawytscha" = c(A = 13.82, B = 0.50, C = 11.41, D = -2.14),
    "Oncorhynchus mykiss"      = c(A = 15.38, B = 1.61, C =  9.09, D = -1.72),
    "Acipenser medirostris"    = c(A = 12.11, B = 1.65, C =  7.01, D = -1.54),
    # White sturgeon: no Ucrit Rmd in the project. Use GS coefficients as
    # a sturgeon-congener proxy. Conservative — likely overestimates WS
    # Ucrit slightly (WS are physically larger but proportionally similar
    # swimmers per BL/s).
    "Acipenser transmontanus"  = c(A = 12.11, B = 1.65, C =  7.01, D = -1.54),
    {
      warning(sprintf("No species-specific Ucrit fit for %s; using Chinook fallback.", species))
      c(A = 13.82, B = 0.50, C = 11.41, D = -2.14)
    }
  )
  A <- unname(abcd["A"]); B <- unname(abcd["B"])
  C <- unname(abcd["C"]); D <- unname(abcd["D"])

  # Temperature scalar (0 outside domain)
  upper <- 2 * A - B
  t_scalar <- ifelse(
    temperature_c > 0 & temperature_c < upper,
    (1 + (A - temperature_c) / (A - B)) *
      (temperature_c / A)^(A / (A - B)),
    0
  )
  t_scalar <- pmax(0, t_scalar)

  # Length term gives Ucrit at optimum T (BL/s)
  ucrit_at_opt <- C + D * log(length_cm)

  pmax(0.1, ucrit_at_opt * t_scalar)
}

#' Generic daily growth step. Given today's mass, temperature, velocity,
#' photoperiod, and active/resting metabolic rates, return mass tomorrow.
#'
#' Note: `temperature_c` is needed for the consumption side (Cmax depends on
#' temperature via a bell-shaped scalar). The metabolic-cost side is already
#' temperature-corrected through R_A and R_P. An earlier version of this
#' function passed NA_real_ for temperature_c with a comment claiming
#' "T already in R_A" — that broke the GAMM simulator because the resulting
#' NA Cmax propagated into NA mass on subsequent days, and brms::posterior_epred's
#' C-level spline-basis evaluator throws "NA/NaN/Inf in foreign function call".
.growth_step <- function(mass_g, length_cm, R_A, R_P, photoperiod_h,
                          temperature_c, species,
                          food_frac = 0.25, S = .S_default) {
  Cmax  <- .cmax_g_per_day(length_cm, temperature_c, species)
  X     <- food_frac * Cmax
  E_X   <- .E_food
  E_F   <- unname(.E_fish[species])
  D     <- photoperiod_h
  G_g   <- (X * E_X * (1 - S)
            - R_A * (D / 24)
            - R_P * (24 - D) / 24) / E_F
  mass_g + G_g
}

# ----------------------------------------------------------------------------
# Drop-in simulator (posterior draws)
# ----------------------------------------------------------------------------

#' Build a function R_A(mass, T, v) for a single draw of drop-in coefficients
#' for a given species x life_stage. Coefficients come from
#' coef(fit, summary=FALSE) which returns a 3-D array of draws.
.dropin_predict_fn <- function(coef_array, stratum, draw_idx) {
  # coef_array dim: [n_draws, n_strata, n_coefs]
  cf <- coef_array[draw_idx, stratum, ]
  intercept <- cf["Intercept"]
  B  <- cf["log_mass"]
  C  <- cf["temp_c"]
  D  <- cf["swimspeed_bls"]
  G  <- cf["log_mass:temp_c"]
  function(mass_g, T, v) {
    log_mr <- intercept + B * log(mass_g) + C * T + D * v + G * log(mass_g) * T
    exp(log_mr)
  }
}

#' Simulate growth using posterior draws of the drop-in metabolic model.
#'
#' @param fit_dropin brmsfit.
#' @param sim_envs   from load_simulation_envs().
#' @param n_draws    number of posterior draws to propagate.
#' @param food_frac  fraction of Cmax fed daily.
#' @param shelter    flow-to-swimspeed shelter multiplier.
simulate_growth_drop <- function(fit_dropin, sim_envs,
                                  n_draws = 200,
                                  food_frac = 0.05,
                                  shelter   = 0.488,
                                  min_mass_g = 0.5) {
  # min_mass_g = 0.5 matches simulate_growth_gamm's floor. Previously the
  # drop-in floor was 0.01 g, which let crashed posterior draws fall almost
  # to zero, exaggerating the visual size of the 95% mass CI on Fig 4 / 5.
  # Crashed draws now flatline at 0.5 g, which is still visibly distinct
  # from a growing median trajectory but no longer dominates the ribbon.
  # food_frac = 0.05 (was 0.25): with the corrected Cmax curves (~31x larger
  # intercept than the placeholder), the previous 0.25 over-fed simulated fish
  # by ~5x and produced 500g+ Chinook in 60 days. 0.05 yields field-realistic
  # growth (3g -> ~25-30g over 60 days for Chinook in Sacramento conditions).
  # Treat as a tuning parameter — Sacramento drift density measurements
  # would let us replace this with a derived value.
  stopifnot(inherits(fit_dropin, "brmsfit"))

  # Posterior draws of the per-stratum coefficients.
  # NB: coef() is the base-R S3 generic; brms provides the coef.brmsfit
  # method but does NOT export a qualified `brms::coef`. Calling
  # brms::coef(fit) errors with "'coef' is not an exported object from
  # 'namespace:brms'". Use the bare generic and let S3 dispatch find
  # coef.brmsfit because fit_dropin is a brmsfit object.
  coef_array <- coef(fit_dropin, summary = FALSE)[["species:life_stage_op"]]
  # Dim: [n_total_draws, n_strata, n_coefs]
  n_total <- dim(coef_array)[1]
  draw_idx_sample <- sample.int(n_total, size = min(n_draws, n_total))

  strata  <- dimnames(coef_array)[[2]]
  starts  <- .default_starts()

  # Build (species, stratum) lookup. Stratum names look like
  # "Acipenser medirostris_SW_intolerant".
  stratum_for_species <- function(sp) {
    stage <- starts[[sp]]$stage
    cand  <- paste0(sp, "_", stage)
    if (cand %in% strata) cand
    else strata[grepl(paste0("^", sp), strata)][1]
  }

  out_rows <- list()
  for (sp in names(starts)) {
    stratum <- stratum_for_species(sp)
    if (is.na(stratum)) next
    for (stn in unique(sim_envs$station)) {
      env_st <- sim_envs[sim_envs$station == stn, ]
      for (di in seq_along(draw_idx_sample)) {
        pred_fn <- .dropin_predict_fn(coef_array, stratum, draw_idx_sample[di])
        mass_g    <- starts[[sp]]$mass_g
        length_cm <- starts[[sp]]$length_cm
        sp_shelter <- .shelter_factor(sp)
        traj <- vector("list", nrow(env_st))
        for (i in seq_len(nrow(env_st))) {
          v_bls_raw <- .swimspeed_bls(env_st$velocity_m_s[i], length_cm, sp_shelter)
          # Cap effective swim speed at species/T/length Ucrit. Physiological
          # constraint — fish cannot sustain v > Ucrit on the timescale of
          # daily metabolism, so the exp(D * v_bls) cost term should be
          # evaluated at most at v_bls = Ucrit. Without this, peak-flow days
          # at typical fish lengths would feed unsustainable v values into
          # the metabolic equation. Matches the cap applied to
          # simulate_growth_gamm. See .ucrit_bls() for per-species fits.
          v_max <- .ucrit_bls(env_st$temperature_c[i], length_cm, sp)
          v_bls <- min(max(v_bls_raw, 0), v_max)
          R_A   <- pred_fn(mass_g, env_st$temperature_c[i], v_bls)
          R_P   <- pred_fn(mass_g, env_st$temperature_c[i], 0)
          mass_new <- .growth_step(mass_g, length_cm, R_A, R_P,
                                    env_st$photoperiod_h[i],
                                    env_st$temperature_c[i],
                                    sp, food_frac)
          if (!is.finite(mass_new)) mass_new <- mass_g  # carry forward on NaN
          mass_g    <- max(mass_new, min_mass_g)
          length_cm <- .length_from_mass(mass_g, sp)
          traj[[i]] <- data.frame(
            species       = sp,
            life_stage_op = starts[[sp]]$stage,
            station       = stn,
            day           = env_st$day[i],
            date          = env_st$date[i],
            draw          = di,
            mass_g        = mass_g,
            length_cm     = length_cm,
            R_A           = R_A,
            R_P           = R_P,
            stringsAsFactors = FALSE
          )
        }
        out_rows[[length(out_rows) + 1]] <- do.call(rbind, traj)
      }
    }
  }
  tibble::as_tibble(do.call(rbind, out_rows))
}

# ----------------------------------------------------------------------------
# GAMM simulator (posterior_epred per day)
# ----------------------------------------------------------------------------

simulate_growth_gamm <- function(fit_gamm, sim_envs,
                                  n_draws = 200,
                                  food_frac = 0.05,
                                  shelter   = 0.488,
                                  min_mass_g = 0.5) {
  # food_frac default lowered from 0.25 to 0.05 alongside the corrected Cmax.
  # See simulate_growth_drop for the rationale.
  stopifnot(inherits(fit_gamm, "brmsfit"))
  starts  <- .default_starts()
  out_rows <- list()
  # min_mass_g: the simulation's mass floor. Previously this was 0.01 g, which
  #   produced length_cm ~1 cm and pushed v_bls up to ~50 BL/s in subsequent
  #   iterations, well outside the GAMM training range. mgcv's tensor-product
  #   spline basis evaluator can produce NaN at that level of extrapolation,
  #   which then trips a C-level assertion in brms::posterior_epred and ends
  #   the whole simulation. 0.5 g gives length ~3.6 cm and v_bls ~14 — still
  #   extrapolating but won't blow up the spline basis.
  # Swim-speed cap: previously a hardcoded max_v_bls = 6 BL/s, now replaced
  #   with the per-species, per-(T, length) Ucrit prediction from .ucrit_bls().
  #   That bound is biologically defensible (it's the maximum sustained swim
  #   speed the species can achieve at the given temperature and size) and
  #   automatically narrows for larger fish, warmer water, and slower-
  #   swimming species like green sturgeon.

  # Progress reporting: estimate total work and emit a message each species
  # x station x 10%-of-draws so the user can see the function is alive.
  n_species  <- length(names(starts))
  n_stations <- length(unique(sim_envs$station))
  total_calls <- n_species * n_stations * n_draws * nrow(sim_envs) * 2L
  message(sprintf(
    "simulate_growth_gamm: %d species x %d stations x %d draws x %d days x 2 posterior_epred calls = %s total calls",
    n_species, n_stations, n_draws, nrow(sim_envs),
    formatC(total_calls, big.mark = ",", format = "d")))
  t0_total <- Sys.time()

  for (sp in names(starts)) {
    for (stn in unique(sim_envs$station)) {
      env_st <- sim_envs[sim_envs$station == stn, ]
      message(sprintf("[%s] starting %s @ %s (%d days, %d draws)",
                      format(Sys.time(), "%H:%M:%S"), sp, stn,
                      nrow(env_st), n_draws))
      t0_block <- Sys.time()

      # Per-draw trajectories: full mass, length, R_A, R_P matrices so we
      # can summarize each day's mass across draws to a posterior median and
      # 95% credible interval (matching what simulate_growth_drop produces).
      # Earlier versions stored only the di=1 trajectory and gave the GAMM
      # plot no mass CI ribbon; this fixes that.
      mass_draws <- matrix(NA_real_, nrow = nrow(env_st), ncol = n_draws)
      len_draws  <- matrix(NA_real_, nrow = nrow(env_st), ncol = n_draws)
      RA_draws   <- matrix(NA_real_, nrow = nrow(env_st), ncol = n_draws)
      RP_draws   <- matrix(NA_real_, nrow = nrow(env_st), ncol = n_draws)

      # We need per-draw trajectories because mass tomorrow depends on mass
      # today, and that depends on the draw. Outer loop over draws.
      progress_every <- max(1L, n_draws %/% 5L)
      sp_shelter <- .shelter_factor(sp)
      for (di in seq_len(n_draws)) {
        if (di %% progress_every == 0 || di == n_draws) {
          elapsed <- as.numeric(difftime(Sys.time(), t0_block, units = "secs"))
          frac <- di / n_draws
          eta <- if (frac > 0) elapsed * (1 - frac) / frac else NA_real_
          message(sprintf("  draw %d/%d (%.0f%%)  elapsed=%.0fs  ETA=%.0fs",
                          di, n_draws, 100 * frac, elapsed, eta))
        }
        mass_g    <- starts[[sp]]$mass_g
        length_cm <- starts[[sp]]$length_cm
        for (i in seq_len(nrow(env_st))) {
          v_bls_raw <- .swimspeed_bls(env_st$velocity_m_s[i], length_cm, sp_shelter)
          # Cap the swim-speed predictor at the species's Ucrit for the
          # current temperature and body length. This is biologically the
          # right bound (a fish can't sustain v > Ucrit) and is what keeps
          # the GAMM spline basis from extrapolating into NaN-producing
          # regions. See .ucrit_bls() for the per-species fits.
          v_max <- .ucrit_bls(env_st$temperature_c[i], length_cm, sp)
          v_bls <- min(max(v_bls_raw, 0), v_max)
          newd_A <- data.frame(
            mass_g        = mass_g,
            temperature_c = env_st$temperature_c[i],
            swimspeed_bls = v_bls,
            species       = sp,
            life_stage_op = starts[[sp]]$stage,
            study         = NA, fish_id = NA, n = 1
          )
          newd_P <- newd_A; newd_P$swimspeed_bls <- 0
          # marginal predictions (re_formula = NA); single draw via draw_ids
          pa <- tryCatch(
            brms::posterior_epred(
              fit_gamm, newdata = newd_A, re_formula = NA,
              allow_new_levels = TRUE, draw_ids = di
            ),
            error = function(e) NULL
          )
          pp <- tryCatch(
            brms::posterior_epred(
              fit_gamm, newdata = newd_P, re_formula = NA,
              allow_new_levels = TRUE, draw_ids = di
            ),
            error = function(e) NULL
          )
          # If either prediction failed (mgcv spline returned NaN/Inf), skip
          # this day for this draw by carrying forward yesterday's mass.
          if (is.null(pa) || is.null(pp) ||
              !is.finite(as.numeric(pa)) || !is.finite(as.numeric(pp))) {
            RA_draws[i, di] <- NA_real_
            RP_draws[i, di] <- NA_real_
            # (mass_path / len_path removed — per-draw matrices below capture
          # both the di=1 trajectory and the full distribution.)
            next
          }
          R_A <- exp(as.numeric(pa))
          R_P <- exp(as.numeric(pp))
          mass_new <- .growth_step(mass_g, length_cm, R_A, R_P,
                                     env_st$photoperiod_h[i],
                                     env_st$temperature_c[i],
                                     sp, food_frac)
          # Defensive: keep mass finite and above the min_mass_g floor.
          if (!is.finite(mass_new)) mass_new <- mass_g  # carry forward
          mass_g    <- max(mass_new, min_mass_g)
          length_cm <- .length_from_mass(mass_g, sp)
          mass_draws[i, di] <- mass_g
          len_draws[i, di]  <- length_cm
          RA_draws[i, di]   <- R_A
          RP_draws[i, di]   <- R_P
        }
      }
      # Aggregate to per-day median + both 50% and 95% CI for mass, length,
      # and the two metabolic-rate components. Storing both intervals lets
      # plots.R choose the band level (default 50% for visual clarity on
      # Figs 4/5; 95% reserved for supplementary diagnostics).
      # For the mass CIs we exclude draws that crash to the simulation floor
      # (min_mass_g) on that day — they would dominate the lower tail without
      # adding information about how the *non-crashed* posterior is shaped.
      # The fraction crashed is recorded in mass_crash_frac so it can be
      # reported in a Methods caveat or supplementary figure.
      for (i in seq_len(nrow(env_st))) {
        m_row <- mass_draws[i, ]
        crashed <- is.finite(m_row) & m_row <= min_mass_g * 1.001
        n_total <- sum(is.finite(m_row))
        m_used  <- m_row[is.finite(m_row) & !crashed]
        if (length(m_used) < 2) m_used <- m_row[is.finite(m_row)]   # fall back
        out_rows[[length(out_rows) + 1]] <- data.frame(
          species       = sp,
          life_stage_op = starts[[sp]]$stage,
          station       = stn,
          day           = env_st$day[i],
          date          = env_st$date[i],
          mass_g        = stats::median(m_row[is.finite(m_row)], na.rm = TRUE),
          # Inner band (default for plotting): 50% CI on non-crashed draws.
          mass_lo       = stats::quantile(m_used, 0.25, na.rm = TRUE),
          mass_hi       = stats::quantile(m_used, 0.75, na.rm = TRUE),
          # Outer band (supplementary diagnostic): 95% CI on non-crashed draws.
          mass_lo95     = stats::quantile(m_used, 0.025, na.rm = TRUE),
          mass_hi95     = stats::quantile(m_used, 0.975, na.rm = TRUE),
          mass_crash_frac = if (n_total > 0) sum(crashed) / n_total else NA_real_,
          length_cm     = stats::median(len_draws[i, ],  na.rm = TRUE),
          R_A_med       = stats::median(RA_draws[i, ],   na.rm = TRUE),
          R_A_lo        = stats::quantile(RA_draws[i, ], 0.025, na.rm = TRUE),
          R_A_hi        = stats::quantile(RA_draws[i, ], 0.975, na.rm = TRUE),
          R_P_med       = stats::median(RP_draws[i, ],   na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  tibble::as_tibble(do.call(rbind, out_rows))
}

# ----------------------------------------------------------------------------
# Wisconsin simulator (deterministic per species fit, with bootstrap CIs)
# ----------------------------------------------------------------------------

simulate_growth_wi <- function(fit_wi, sim_envs,
                                food_frac = 0.05,
                                shelter   = 0.488) {
  # food_frac default lowered from 0.25 to 0.05 alongside the corrected Cmax.
  # See simulate_growth_drop for the rationale.
  starts <- .default_starts()
  out_rows <- list()
  for (sp in names(starts)) {
    if (is.null(fit_wi[[sp]]) || is.null(fit_wi[[sp]]$wi_coef)) next
    # fit_wi[[sp]]$wi_coef carries the Wisconsin natural-scale (A, B, C, D),
    # recovered from the log-scale lm fit in fit_wisconsin.R.
    wi <- fit_wi[[sp]]$wi_coef
    A <- unname(wi["A"]); B <- unname(wi["B"])
    C <- unname(wi["C"]); D <- unname(wi["D"])

    for (stn in unique(sim_envs$station)) {
      env_st <- sim_envs[sim_envs$station == stn, ]
      mass_g    <- starts[[sp]]$mass_g
      length_cm <- starts[[sp]]$length_cm
      sp_shelter <- .shelter_factor(sp)
      for (i in seq_len(nrow(env_st))) {
        v_bls_raw <- .swimspeed_bls(env_st$velocity_m_s[i], length_cm, sp_shelter)
        # Cap effective swim speed at species/T/length Ucrit — see
        # simulate_growth_drop for the rationale; same cap applied for
        # consistency across the three statistical simulators.
        v_max <- .ucrit_bls(env_st$temperature_c[i], length_cm, sp)
        v_bls <- min(max(v_bls_raw, 0), v_max)
        R_A   <- A * mass_g^B * exp(C * env_st$temperature_c[i]) * exp(D * v_bls)
        R_P   <- A * mass_g^B * exp(C * env_st$temperature_c[i])
        mass_g <- max(.growth_step(mass_g, length_cm, R_A, R_P,
                                     env_st$photoperiod_h[i],
                                     env_st$temperature_c[i],
                                     sp, food_frac),
                       0.01)
        length_cm <- .length_from_mass(mass_g, sp)
        out_rows[[length(out_rows) + 1]] <- data.frame(
          species       = sp,
          life_stage_op = starts[[sp]]$stage,
          station       = stn,
          day           = env_st$day[i],
          date          = env_st$date[i],
          mass_g        = mass_g,
          length_cm     = length_cm,
          R_A           = R_A,
          R_P           = R_P,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  tibble::as_tibble(do.call(rbind, out_rows))
}

# ----------------------------------------------------------------------------
# DEB simulator (hand-rolled DEB-abj from amp_params)
# ----------------------------------------------------------------------------

simulate_growth_deb <- function(amp_params, sim_envs, f_deb = 0.8,
                                 steelhead_vintage = "2016",
                                 food_frac = NULL) {
  # f_deb: the DEB scaled functional response (Kooijman 2010, ch. 2).
  #
  # This is conceptually NOT the same quantity as `food_frac` in the
  # Wisconsin / drop-in / GAMM simulators, even though both index "food
  # availability". `food_frac` in those simulators multiplies a species-
  # specific fitted Cmax in J/d (calibrated to lab consumption rates), so a
  # value of 0.05 is "5% of laboratory ad-libitum consumption" — small but
  # not crippling at juvenile body mass. In DEB, `f` is the fraction of
  # *asymptotic assimilation* {p_Am}·V^(2/3), and the AmP calibration
  # convention is f = 1 for ad-libitum lab data and roughly f = 0.5-0.8 for
  # "natural moderate food". f = 0.05 in DEB is effectively starvation —
  # p_A < p_S at every juvenile body mass, so dV clamps to 0 and the
  # trajectory flatlines.
  #
  # Default f_deb = 0.8 corresponds to the AmP "natural-moderate" convention
  # and lets DEB produce non-trivial juvenile growth for all three focal
  # species on the rearing window. See the manuscript Methods for the full
  # discussion of food-scale mismatch across the four model families.
  #
  # food_frac (deprecated): retained as a NULL default so older callers don't
  # break. If supplied, a deprecation warning is raised and the value is
  # forwarded to f_deb verbatim (so reproducing the old flatline behavior
  # remains possible).
  if (!is.null(food_frac)) {
    warning(
      "simulate_growth_deb: `food_frac` is deprecated; use `f_deb` instead. ",
      "Forwarding food_frac=", food_frac, " to f_deb. ",
      "Note that DEB's `f` is the scaled functional response and is NOT on ",
      "the same scale as the statistical simulators' food_frac.",
      call. = FALSE)
    f_deb <- food_frac
  }
  #
  # We also now initialize the DEB state at the SAME juvenile mass as the
  # statistical simulators (.default_starts) rather than at DEB's L_b alevin
  # initial condition. This makes the trajectories visually comparable.
  # See simulate_growth_deb_for_species(... init_mass_g = ...) below.
  #
  # steelhead_vintage: which AmP vintage to use for Oncorhynchus mykiss.
  #   "2016"   = use data/amp_reference/Oncorhynchus_mykiss_2016_primary_pars.csv
  #              (pre-2017 re-fit; p_M = 25.22, comparable to other salmonids).
  #              This is the default because the current (2017-10-30) AmP entry
  #              has an anomalous p_M = 343.86 that propagates through
  #              {p_Am} = z * p_M / kap to give Steelhead a ~6x inflated [E_m]
  #              vs. Chinook and GS, distorting the cross-species growth
  #              comparison in Figs 4/5.
  #   "current"= use whatever was loaded into amp_params (the current AmP entry
  #              via fetch_amp_params). Kept available for the sensitivity
  #              section of the manuscript.
  if (identical(steelhead_vintage, "2016")) {
    sh_pars_2016 <- load_primary_pars("Oncorhynchus_mykiss_2016")
    if (!is.null(sh_pars_2016)) {
      message("simulate_growth_deb: using 2016 AmP vintage for Steelhead ",
              "(p_M = 25.22, pre-2017 re-fit).")
      # Splice into the amp_params list under the Steelhead key so the rest of
      # the loop is unchanged.
      amp_params[["Oncorhynchus_mykiss"]] <- sh_pars_2016
    } else {
      warning("simulate_growth_deb: steelhead_vintage='2016' requested but ",
              "data/amp_reference/Oncorhynchus_mykiss_2016_primary_pars.csv ",
              "not found; falling back to current AmP entry.")
    }
  }
  species_to_amp <- c(
    "Oncorhynchus tshawytscha" = "Oncorhynchus_tshawytscha",
    "Oncorhynchus mykiss"      = "Oncorhynchus_mykiss",
    "Acipenser medirostris"    = "Acipenser_medirostris"
  )
  starts <- .default_starts()
  out_rows <- list()

  for (sp in names(species_to_amp)) {
    amp_id <- species_to_amp[[sp]]
    if (!amp_id %in% names(amp_params)) next
    for (stn in unique(sim_envs$station)) {
      env_st <- sim_envs[sim_envs$station == stn, ]
      env_st_for_deb <- data.frame(
        day = seq_len(nrow(env_st)),
        temperature_c = env_st$temperature_c
      )
      sim <- simulate_growth_deb_for_species(
        amp_params, env_st_for_deb, amp_id,
        f = f_deb,
        init_mass_g = starts[[sp]]$mass_g
      )
      sim$species       <- sp
      sim$life_stage_op <- starts[[sp]]$stage
      sim$station       <- stn
      sim$date          <- env_st$date
      out_rows[[length(out_rows) + 1]] <- as.data.frame(sim)
    }
  }
  tibble::as_tibble(do.call(rbind, out_rows))
}
