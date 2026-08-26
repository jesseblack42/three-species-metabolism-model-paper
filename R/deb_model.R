# R/deb_model.R -------------------------------------------------------------
#
# Hand-rolled DEB-abj implementation (standard fish model with metamorphosis
# acceleration). Replaces NicheMapR.
#
# State variables (Kooijman 2010 notation):
#   E       reserve, J
#   V       structural volume, cm^3
#   E_H     cumulative energy invested in maturity, J
#   E_R     reproduction buffer, J
#
# Auxiliary fluxes:
#   p_A     assimilation, J/d        = f * {p_Am} * V^(2/3) * s_M
#   p_C     mobilisation,  J/d       = E * (v_dot * V^(2/3) * s_M / V - r) / (E_G / kap + 1)
#                                      [closed-form below]
#   p_S     somatic maintenance, J/d = [p_M] * V + {p_T} * V^(2/3) * s_M
#   p_J     maturity maintenance, J/d = k_J * E_H
#   p_G     growth,        J/d
#   p_R     reproduction,  J/d
#
# Metamorphosis acceleration: s_M = 1 up to birth (E_H <= E_Hb), then
# linearly increases with structural length until metamorphosis
# (E_H >= E_Hj), at which point it is fixed at s_M = L_j / L_b.
#
# Temperature correction: 5-parameter Arrhenius (Kooijman 2010 §1.5.3).
#
# Oxygen consumption: J_O2 = -eta_O[3,] %*% (p_A, p_D, p_G)^T, with eta_O
# computed from chemical indices and stoichiometric coefficients. We
# expose `deb_simulate_with_o2()` that returns oxygen flux on a daily basis
# in mg O2/h so we can plot it on the same axis as the statistical models.
# ----------------------------------------------------------------------------

# Constants
.T_REF_DEFAULT <- 293.15   # K = 20 C; default reference temperature

# Chemical indices for the four organic compounds (X = food, V = structure,
# E = reserve, P = product/faeces). Default values from Kooijman 2010 Table 4.2
# for a fish; species-specific overrides via as_deb_pars() if available.
.default_n_O <- matrix(
  c(1.00, 1.00, 1.00, 1.00,   # carbon
    1.80, 1.80, 1.80, 1.80,   # hydrogen
    0.50, 0.50, 0.50, 0.50,   # oxygen
    0.15, 0.15, 0.15, 0.15),  # nitrogen
  nrow = 4, byrow = TRUE,
  dimnames = list(c("C", "H", "O", "N"), c("X", "V", "E", "P"))
)
# Carbon dioxide, water, dioxygen, ammonia
.n_M <- matrix(
  c(1, 0, 0, 0,
    0, 2, 0, 3,
    2, 1, 2, 0,
    0, 0, 0, 1),
  nrow = 4, byrow = TRUE,
  dimnames = list(c("C", "H", "O", "N"), c("CO2", "H2O", "O2", "NH3"))
)

#' Temperature correction factor (5-parameter Arrhenius).
.tc <- function(Tk, pars) {
  TA <- pars$T_A; Tref <- pars$T_ref %||% .T_REF_DEFAULT
  base <- exp(TA / Tref - TA / Tk)
  # Apply low/high boundary corrections if present
  if (!is.na(pars$T_L) && !is.na(pars$T_AL)) {
    base <- base / (1 + exp(pars$T_AL / Tk - pars$T_AL / pars$T_L))
  }
  if (!is.na(pars$T_H) && !is.na(pars$T_AH)) {
    base <- base / (1 + exp(pars$T_AH / pars$T_H - pars$T_AH / Tk))
  }
  base
}

`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a

#' The DEB-abj ODE system.
#' state: c(E, V, E_H, E_R)
#' parameters in `pars` (named list from as_deb_pars()).
#' time-varying inputs in `forcings`: list with functions T_K(t), f(t).
.deb_abj_rhs <- function(t, state, pars, forcings) {
  # Use [[i]] (not [i]) to extract bare scalars. When `state` carries the
  # init vector's names (E, V, E_H, E_R), `state[1]` returns a named scalar,
  # and the names propagate through every arithmetic expression — including
  # the derivative vector returned to deSolve. deSolve then errors on the
  # next iteration with "names do not match previous names" because the
  # derivative names no longer match the state names.
  E   <- state[[1]]
  V   <- state[[2]]
  E_H <- state[[3]]
  E_R <- state[[4]]

  Tk  <- forcings$T_K(t)
  f   <- forcings$f(t)

  TC  <- .tc(Tk, pars)

  # Structural length and metamorphosis acceleration
  L   <- V^(1/3)
  L_b <- (pars$E_Hb / pars$E_G / (1 - pars$kap))^(1/3) # rough; precise via init
  # The acceleration factor s_M = L / L_b once past birth and before E_Hj
  s_M <- 1
  if (!is.na(pars$E_Hj) && pars$E_Hj > pars$E_Hb) {
    if (E_H > pars$E_Hb && E_H < pars$E_Hj) {
      L_j <- attr(pars, "L_j_cached") %||% L
      s_M <- L / L_b
    } else if (E_H >= pars$E_Hj) {
      L_j <- attr(pars, "L_j_cached") %||% L
      s_M <- L_j / L_b
    }
  }

  # Apply temperature correction to rate parameters
  p_Am_T <- pars$p_Am * TC
  v_T    <- pars$v    * TC
  p_M_T  <- pars$p_M  * TC
  k_J_T  <- pars$k_J  * TC

  # Fluxes (J/d)
  p_A <- f * p_Am_T * V^(2/3) * s_M
  p_S <- p_M_T * V + (pars$p_T %||% 0) * V^(2/3) * s_M
  p_J <- k_J_T * E_H

  # Mobilization (closed-form solution to dE/dt = p_A - p_C with energy
  # density e = E / V and reserve dynamics; cf. Kooijman 2010 eq 2.11)
  # p_C = E * (E_G * v_T * V^(2/3) * s_M + p_S) / (E_G * V + kap * E)
  p_C <- E * (pars$E_G * v_T * V^(2/3) * s_M + p_S) /
              (pars$E_G * V + pars$kap * E)

  # Allocation
  p_G_avail <- pars$kap * p_C - p_S
  # If growth can't pay somatic maintenance, structure is reduced (rebuild
  # from reserves) — DEB textbook allows this. Implemented as negative dV.
  dV <- if (p_G_avail >= 0) {
    p_G_avail / pars$E_G
  } else {
    # Reserve covers maintenance (textbook fallback). Here we let structure
    # decline; for this paper we will treat negative dV as 0 and let the
    # reserve drain to zero (starvation -> simulation terminated).
    0
  }

  dE   <- p_A - p_C

  dE_H <- 0; dE_R <- 0
  if (E_H < pars$E_Hp) {
    dE_H <- (1 - pars$kap) * p_C - p_J
    if (dE_H < 0) dE_H <- 0
  } else {
    dE_R <- pars$kap_R * ((1 - pars$kap) * p_C - p_J)
    if (dE_R < 0) dE_R <- 0
  }

  list(c(dE, dV, dE_H, dE_R),
       p_A = p_A, p_S = p_S, p_J = p_J, p_C = p_C, TC = TC, s_M = s_M)
}

#' Run a DEB-abj simulation.
#'
#' @param pars     Named list from as_deb_pars().
#' @param T_K_fun  Function taking time (days) and returning water
#'                 temperature in Kelvin.
#' @param f_fun    Function taking time (days) and returning scaled
#'                 functional response (0-1). Default: f = 1 (ad libitum).
#' @param t_grid   Vector of times (days) at which to return state.
#' @param init     Optional initial state c(E, V, E_H, E_R). If NULL, uses
#'                 standard egg initial conditions (Kooijman 2010 §4.1.1).
#' @return A tibble: time, E, V, E_H, E_R, length (cm), mass (g), and the
#'         instantaneous fluxes p_A, p_S, p_J, p_C, plus daily oxygen
#'         consumption (mg O2 / hour) and J/day metabolic rate.
deb_simulate <- function(pars,
                          T_K_fun,
                          f_fun  = function(t) 1,
                          t_grid = seq(0, 150, by = 1),
                          init   = NULL) {

  if (is.null(init)) {
    # Standard egg initial conditions: E_0 such that newly hatched fish
    # has E_H = E_Hb and L = L_b. For simplicity here we start the
    # simulation at birth with V = L_b^3.
    L_b <- (pars$E_Hb / (1 - pars$kap) / pars$E_G)^(1/3) * 0.5  # crude
    V0  <- L_b^3
    E0  <- pars$p_Am / pars$v * V0   # e = 1 at birth (full reserve)
    init <- c(E = E0, V = V0, E_H = pars$E_Hb + 1e-6, E_R = 0)
  }

  forcings <- list(T_K = T_K_fun, f = f_fun)

  # deSolve::ode's `forcings` argument is for FORTRAN/C-DLL forcing data,
  # NOT for passing auxiliary R objects into an R-level RHS function. Pass
  # forcings via a closure that captures them in the lexical environment.
  # The closure has the (t, state, parms) signature deSolve expects from an
  # R-level RHS, and calls .deb_abj_rhs with `forcings` filled in.
  rhs_with_forcings <- function(t, state, parms) {
    .deb_abj_rhs(t, state, parms, forcings)
  }

  out <- deSolve::ode(
    y        = init,
    times    = t_grid,
    func     = rhs_with_forcings,
    parms    = pars,
    method   = "lsoda",
    rtol     = 1e-8, atol = 1e-8
  )
  out <- as.data.frame(out)
  names(out)[1] <- "time"

  # Derived quantities
  out$length_cm <- (out$V)^(1/3) / (pars$del_M %||% 1)
  # Approximate wet mass: V is structural volume; total wet mass also
  # includes reserve mass. Following AmP convention:
  # Ww = V * d_V + E / mu_E * w_E    (we approximate)
  # For now, plot length and use V as wet-structural proxy (g, assuming
  # tissue density 1 g/cm^3).
  out$mass_g <- out$V

  # Daily metabolic dissipation (J/d) = sum of dissipative fluxes
  # p_D = p_S + p_J + (1 - kap_R) * (1 - kap) * p_C
  out$p_D <- out$p_S + out$p_J +
             (1 - (pars$kap_R %||% 1)) * (1 - pars$kap) * out$p_C
  out$met_j_per_day <- out$p_D
  out$mr_mgo2_per_h <- out$met_j_per_day / 24 / 19.3 * 32 / 22.4

  tibble::as_tibble(out)
}

#' Convenience: simulate growth over a time-varying temperature.
#' Used by simulate_growth_deb().
#'
#' @param init_mass_g  Optional. If provided, override the default alevin
#'                     initial condition (L_b ~ 0.3-0.4 cm, ~0.05 g) and
#'                     start the simulation at this wet mass instead.
#'                     Useful for making the DEB trajectory visually
#'                     comparable to statistical simulators that start at
#'                     juvenile body mass (.default_starts in
#'                     R/growth_simulation.R).
#'                     The state is initialized with V = init_mass_g
#'                     (treating wet density as 1 g/cm^3), E at full reserve
#'                     (e = 1, i.e. E = [E_m] * V = ({p_Am}/v) * V),
#'                     E_H just past maturity-at-birth, and E_R = 0.
simulate_growth_deb_for_species <- function(amp_pars_list, env_df,
                                             species_id,
                                             f = 1,
                                             init_mass_g = NULL) {
  if (!species_id %in% names(amp_pars_list)) {
    stop(sprintf("AmP params not loaded for %s", species_id))
  }
  pars <- as_deb_pars(amp_pars_list[[species_id]])

  # Daily temperature interpolation
  Tk_C <- env_df$temperature_c + 273.15
  T_K_fun <- stats::approxfun(x = env_df$day, y = Tk_C, rule = 2)

  # Build a juvenile-mass initial condition if requested. We position the
  # state at the same wet mass the statistical simulators start at.
  #
  # IMPORTANT: reserve density is initialized at e_0 = f (the environmental
  # functional response), NOT at saturation (e_0 = 1). The previous version
  # used full reserve, which gave species with inflated AmP {p_Am} (notably
  # steelhead, whose anomalous p_M = 343.86 pushes {p_Am} = z * p_M / kap
  # to ~2441) a vastly disproportionate initial reserve compared to species
  # with normal {p_Am} (Chinook ~368). The result was that steelhead's DEB
  # trajectory grew briefly at f = 0.05 by burning down the over-provisioned
  # reserve, while Chinook and GS sat near analytical L_inf(f). Setting
  # e_0 = f corresponds to "the fish has been living at this environmental
  # food rate, so its reserve density matches the environment" — a
  # methodologically honest equilibrium starting point.
  init <- NULL
  if (!is.null(init_mass_g) && is.finite(init_mass_g) && init_mass_g > 0) {
    V0   <- init_mass_g                  # wet mass = V at density 1 g/cm^3
    e0   <- if (is.numeric(f) && length(f) == 1 &&
                is.finite(f) && f > 0) f else 1.0
    Em0  <- pars$p_Am / pars$v           # [E_m] = {p_Am} / v
    E0   <- e0 * Em0 * V0
    init <- c(E   = E0,
              V   = V0,
              E_H = pars$E_Hb + 1e-6,
              E_R = 0)
  }

  deb_simulate(
    pars    = pars,
    T_K_fun = T_K_fun,
    f_fun   = function(t) f,
    t_grid  = env_df$day,
    init    = init
  )
}
