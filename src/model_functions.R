### Main model functions here are modified from Baldan et al 2018 R package for aquaculture.
### https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0195732
### https://github.com/cran/RAC/tree/master/R

# library(qs)
# library(terra)
library(readxl)
library(matrixStats)
library(dplyr)
library(msm)
library(reshape2)
library(purrr)
library(future)
library(furrr)
library(here)

# species_params named vector — parameter definitions
# --- Bioenergetic parameters ---
# species_params['alpha']         [-]            Feeding catabolism coefficient - Dimensionless proportion (0–1) of assimilated feed energy lost to the catabolic cost of digestion and processing (specific dynamic action / heat increment of feeding)
# species_params['epsprot']       [J/gprot]      Energy content of protein - how much energy is gained from protein, essentially the "assimilation efficiecy"
# species_params['epslip']        [J/glip]       Energy content of lipid
# species_params['epscarb']       [J/gcarb]      Energy content of carbohydrate
# species_params['epsO2']         [J/gO2]        Oxycalorific coefficient: energy released per gram of oxygen consumed in respiration
# species_params['pk']            [1/°C]         Coefficient that scales fasting (basal) catabolism with temperature. Larger pk means basal energy losses climb faster with warming
# species_params['k0']            [1/d]          Mass-specific fasting catabolism rate at 0 °C: the allometric coefficient for the rate at which a fish catabolises its own body mass when unfed, before temperature scaling
# species_params['m']             [-]            Allometric weight exponent governing how ingestion (and therefore anabolism) scales with body mass
# species_params['n']             [-]            Allometric weight exponent for fasting catabolism. Catabolism scales sub-linearly with body mass — larger species have a lower mass-specific metabolic rate
# species_params['betac']         [/°C]          Shape coefficient for the H(Tw) function, setting how sharply the temperature-feeding response peaks around the optimum (larger betac = sharper peak)
# species_params['Tma']           [°C]           Maximum feeding temperature
# species_params['Toa']           [°C]           Optimal feeding temperature
# species_params['Taa']           [°C]           Lowest (minimum) feeding temperature
# species_params['omega']         [gO2/g]        Oxygen-consumption-to-weight-loss ratio: grams of O₂ consumed per gram of body tissue catabolised. Together with epsO2, gives the energy yield per gram of tissue oxidised.
# species_params['a']             [J/gtissue]    Coefficient of the whole-body energy-content allometry
# species_params['k']             [-]            Allometric exponent for whole-body energy content vs weight (k = 1 means size-independent energy density, k > 1 means energy density increases with size)
# species_params['eff']           [-]            Food ingestion efficiency (range 0-1) - the proportion of encountered feed which is actually ingested
# --- Population / individual-variability parameters ---
# species_params['meanW']         [g]            Mean initial individual weight
# species_params['deltaW']        [g]            SD of initial individual weight
# species_params['meanImax']      [g/day]        Mean maximum ingestion rate
# species_params['deltaImax']     [g/day]        SD of maximum ingestion rate
# species_params['overFmean']     [-]            Mean overfeeding multiplier (added to 1)
# species_params['overFdelta']    [-]            SD of overfeeding multiplier


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

#' Convert protein mass to nitrogen mass
#'
#' Uses the standard 6.25 nitrogen-to-protein conversion factor (Jones factor).
#'
#' @param P Numeric. Protein mass (g).
#'
#' @return Numeric. Nitrogen mass (g).
get_nitrogen <- function(P) {unname(P / 6.25)}


#' Convert macronutrient masses to carbon mass
#'
#' Estimates the total carbon content (g) from the masses of lipid, carbohydrate
#' and protein, using fixed elemental conversion factors.
#'
#' @param P Numeric. Protein mass (g).
#' @param L Numeric. Lipid mass (g).
#' @param C Numeric. Carbohydrate mass (g).
#'
#' @return Numeric. Carbon mass (g).
get_carbon <- function(P, L, C) {
  carbon_1 <- L * 0.75
  carbon_2 <- C * 0.41
  mol_N_P  <- get_nitrogen(P = P) / 14.007
  mol_C_P  <- mol_N_P * 3.7
  carbon_3 <- mol_C_P * 12.011
  unname(carbon_1 + carbon_2 + carbon_3)
}


# ---------------------------------------------------------------------------
# Population functions
# ---------------------------------------------------------------------------

#' Generate a population time-series by back-calculating from harvest
#'
#' Starting from a known harvest number of individuals and a fixed daily
#' mortality rate, integrates the population ODE backwards in time using
#' Euler's method, returning a vector of population size at each time-step
#' in forward chronological order.
#'
#' @param harvest_n Numeric. Number of individuals at harvest (end of grow-out).
#' @param mort      Numeric. Daily mortality rate (proportional mortality, use negative for gains).
#' @param times     Named numeric vector with elements:
#'   \describe{
#'     \item{t_start}{Integer start time-step index.}
#'     \item{t_end}{Integer end time-step index.}
#'     \item{dt}{Time-step size (days).}
#'   }
#'
#' @return Numeric vector of population size at each time-step, from
#'   stocking to harvest.
generate_pop <- function(harvest_n, mort, times) {

  ts <- seq(times['t_start'], times['t_end'], by = times['dt'])   # Integration times

  # Initial condition and vectors initialization
  N_pop <- rep(0, length(ts))                              # Initialize vector N_pop
  N_pop[1] <- harvest_n                                    # Impose harvest condition

  # for cycle that solves population ODE with Euler method
  for (t in 2:length(ts)){
    dN <- unname(mort * N_pop[t - 1])                       # Individuals increment
    N_pop[t] <- N_pop[t - 1] + dN                          # Individuals at time t+1
  }
  return(rev(N_pop))
}


# ---------------------------------------------------------------------------
# Bioenergetic sub-functions
# ---------------------------------------------------------------------------

#' Calculate the temperature-dependent relative feeding rate
#'
#' Implements the H(Tw) function from Baldan et al. (2018), which scales
#' potential ingestion between zero (at thermal limits) and one (at the
#' optimal temperature).
#'
#' @param water_temp   Numeric (scalar or vector). Water temperature (°C).
#' @param species_params Named numeric vector of species parameters. Must
#'   contain \code{betac}, \code{Toa}, and \code{Tma} (see file header for
#'   definitions).
#'
#' @return Numeric. Relative feeding rate in [0, 1].
feeding_rate <- function(water_temp, species_params) {
  exp(species_params['betac'] * (water_temp - species_params['Toa'])) *
    ((species_params['Tma'] - water_temp) / (species_params['Tma'] - species_params['Toa']))^
    (species_params['betac'] * (species_params['Tma'] - species_params['Toa']))
}


#' Calculate the amount of food provided at a time-step
#'
#' If water temperature is within the species' viable feeding range the
#' ration is set to the potential ingestion scaled by a stochastic
#' overfeeding factor; outside that range a baseline minimum ration is
#' returned instead.
#'
#' @param species_params Named numeric vector of species parameters. Must
#'   contain \code{Taa}, \code{Tma}, \code{overFmean}, and \code{overFdelta}
#'   (see file header for definitions).
#' @param water_temp   Numeric. Current water temperature (°C).
#' @param ing_pot      Numeric. Potential ingestion at the current weight and
#'   temperature (g/day).
#' @param ing_pot_min  Numeric. Minimum (baseline) ingestion rate used outside
#'   the viable temperature range (g/day).
#'
#' @return Numeric. Food ration provided (g/day).
food_prov_rate <- function(species_params, water_temp, ing_pot, ing_pot_min, overF) {
  if (water_temp > species_params['Taa'] & water_temp < species_params['Tma']) {
    ing_pot * overF
  } else {
    ing_pot_min
  }
}


#' Apportion provided and ingested feed into waste and assimilated fractions
#'
#' For a single macronutrient component, partitions the provided ration into
#' uneaten feed, faecal excretion, and assimilated material.
#'
#' @param provided           Numeric. Total feed provided (g/day).
#' @param ingested           Numeric. Total feed ingested (g/day).
#' @param ingred_proportion  Numeric. Proportion of this ingredient in the feed
#'   (0–1).
#' @param ingred_macro              Numeric. Energy or mass content per gram of this
#'   macronutrient.
#' @param digestibility Numeric. Digestibility coefficient for this macronutrient
#'   (0–1).
#'
#' @return Named numeric vector with three elements:
#'   \describe{
#'     \item{uneaten}{Mass of uneaten macronutrient (g/day).}
#'     \item{assimilated}{Mass of assimilated macronutrient (g/day).}
#'     \item{excreted}{Mass of faecally excreted macronutrient (g/day).}
#'   }
apportion_feed <- function(provided, ingested, ingred_proportion, ingred_macro, digestibility) {
  provided_g    <- provided * ingred_proportion * ingred_macro
  ingested_g    <- ingested * ingred_proportion * ingred_macro
  assimilated_g <- ingested_g * digestibility

  c(
    uneaten      = sum(provided_g - ingested_g, na.rm = T),
    assimilated  = sum(assimilated_g, na.rm = T),
    excreted     = sum(ingested_g - assimilated_g, na.rm = T)
  )
}

apportion_feed_v <- function(provided, ingested, ingred_proportion, ingred_macro, digestibility) {
  # ingredient-level constants (collapsed over ingredients within this macro)
  k_mass  <- sum(ingred_proportion * ingred_macro, na.rm = TRUE)                  # g macro per unit feed
  k_assim <- sum(ingred_proportion * ingred_macro * digestibility, na.rm = TRUE) # g assimilated per unit feed

  list(
    uneaten     = (provided - ingested) * k_mass,   # 0 here since provided == ingested
    assimilated = ingested * k_assim,
    excreted    = ingested * (k_mass - k_assim)
  )
}


# ---------------------------------------------------------------------------
# Input validation for fish_growth()
# ---------------------------------------------------------------------------

#' Check that all inputs required by \code{fish_growth()} are present and valid
#'
#' Performs comprehensive pre-flight checks on every argument accepted by
#' \code{\link{fish_growth}} without actually running the model.  All detected
#' problems are collected and printed as human-readable messages at the end of
#' the call, so every issue is visible at once rather than surfacing one at a
#' time as runtime errors.
#'
#' @param species_params Named numeric vector of combined species and population
#'   parameters (see file header for full definitions). Must contain all 24
#'   required names: \code{alpha}, \code{epsprot}, \code{epslip},
#'   \code{epscarb}, \code{epsO2}, \code{pk}, \code{k0}, \code{m}, \code{n},
#'   \code{betac}, \code{Tma}, \code{Toa}, \code{Taa}, \code{omega}, \code{a},
#'   \code{k}, \code{eff}, \code{meanW}, \code{deltaW},
#'   \code{meanImax}, \code{deltaImax}, \code{overFmean}, \code{overFdelta}.
#' @param water_temp Numeric vector. Water temperature (°C) at each time-step.
#'   Length must equal the number of days in the simulation as defined by
#'   \code{times}.
#' @param feed_params Named list with one element per macronutrient
#'   (\code{protein}, \code{lipid}, \code{carb}). Each element is
#'   itself a named list with fields \code{proportion}, \code{macro}, and
#'   \code{digestibility}.
#' @param times Named numeric vector with elements \code{t_start},
#'   \code{t_end}, and \code{dt}.
#' @param init_weight Numeric scalar. Initial individual weight (g).
#' @param ingmax Numeric scalar. Maximum mass-specific ingestion coefficient.
#' @param output_vars Character vector. Must contain only names from the 31
#'   valid output variables (see \code{\link{fish_growth}} for the full list).
#'   Defaults to all 31 variables and is not required to be supplied.
#' @param .return_problems Logical. Internal switch used by wrapper checkers
#'   (e.g. \code{\link{check_farm_growth_inputs}}). If \code{TRUE}, nothing is
#'   printed and the character vector of problem messages is returned instead
#'   (zero-length if all checks pass). Default \code{FALSE}.
#'
#' @return Invisibly returns \code{TRUE} if all checks pass, or \code{FALSE} if
#'   any problems were found.  In both cases a summary is printed to the console.
#'   If \code{.return_problems = TRUE}, returns the character vector of problems.
check_fish_growth_inputs <- function(
  species_params,
  water_temp,
  feed_params,
  times,
  init_weight,
  ingmax,
  output_vars = c(
    "weight", "dw", "water_temp", "T_response",
    "P_excr", "L_excr", "C_excr",
    "P_uneat", "L_uneat", "C_uneat",
    "food_prov", "food_enc", "rel_feeding",
    "ing_pot", "ing_act", "E_assim", "E_somat",
    "anab", "catab", "O2", "NH4",
    "total_excr", "total_uneat", "metab",
    "nitrogen_excr", "nitrogen_uneat",
    "carbon_excr", "carbon_uneat",
    "total_carbon", "total_nitrogen", "SGR"
  ),
  .return_problems = FALSE
) {

  problems <- character(0)   # Accumulate all issues here

  # ---- Helpers ---------------------------------------------------------------
  add_problem <- function(...) {
    problems <<- c(problems, paste0(...))
  }

  # ---- 1. species_params -----------------------------------------------------
  required_sp_names <- c(
    "alpha", "epsprot", "epslip", "epscarb", "epsO2",
    "pk", "k0", "m", "n", "betac",
    "Tma", "Toa", "Taa", "omega",
    "a", "k", "eff", 
    "meanW", "deltaW", "meanImax", "deltaImax",
    "overFmean", "overFdelta"
  )

  if (missing(species_params)) {
    add_problem("Parameter `species_params` is missing. Provide a named numeric vector containing: ",
                paste(required_sp_names, collapse = ", "), ".")
  } else {
    if (!is.numeric(species_params)) {
      add_problem("Provided parameter `species_params` must be a numeric vector, but has class: <",
                  paste(class(species_params), collapse = "/"), ">.")
    }
    if (is.null(names(species_params)) || !is.character(names(species_params))) {
      add_problem("Provided parameter `species_params` must be a *named* numeric vector ",
                  "(e.g. c(\"alpha\" = 0.3, \"m\" = 0.7, ...)).")
    } else {
      missing_sp <- setdiff(required_sp_names, names(species_params))
      for (nm in missing_sp) {
        add_problem("Parameter `", nm, "` is missing. Provide it in `species_params`.")
      }
      # Warn about any NA values in present required params
      present_sp <- intersect(required_sp_names, names(species_params))
      na_sp <- present_sp[is.na(species_params[present_sp])]
      for (nm in na_sp) {
        add_problem("Parameter `", nm, "` in `species_params` is NA. Provide a valid numeric value.")
      }

      # Check the biologically required ordering of the thermal-response
      # parameters (Taa <= Toa <= Tma), only when all three are present and
      # non-NA (otherwise the missing/NA checks above already flag the issue).
      thermal_params <- c("Taa", "Toa", "Tma")
      if (all(thermal_params %in% present_sp) && !anyNA(species_params[thermal_params])) {
        if (species_params["Toa"] > species_params["Tma"]) {
          add_problem("`Toa` (", species_params["Toa"], ") must not exceed `Tma` (",
                      species_params["Tma"], ") in `species_params`.")
        }
        if (species_params["Taa"] > species_params["Toa"]) {
          add_problem("`Taa` (", species_params["Taa"], ") must not exceed `Toa` (",
                      species_params["Toa"], ") in `species_params`.")
        }
      }
    }
  }

  # ---- 2. times --------------------------------------------------------------
  required_times_names <- c("t_start", "t_end", "dt")

  if (missing(times)) {
    add_problem("Parameter `times` is missing. Provide a named numeric vector ",
                "e.g. c(\"t_start\" = 1, \"t_end\" = 365, \"dt\" = 1).")
    times <- NULL   # ensure later checks that depend on times fail gracefully
  } else {
    if (!is.numeric(times)) {
      add_problem("Provided parameter `times` must be a numeric vector, but has class: <",
                  paste(class(times), collapse = "/"), ">.")
      times <- NULL
    } else if (is.null(names(times)) || !is.character(names(times))) {
      add_problem("Provided parameter `times` needs to be in the form of a named vector ",
                  "e.g. c(\"t_start\" = 1, \"t_end\" = 365, \"dt\" = 1).")
      times <- NULL
    } else {
      missing_t <- setdiff(required_times_names, names(times))
      for (nm in missing_t) {
        add_problem("Provided parameter `times` is missing the \"", nm, "\" element. ",
                    "Provide a named numeric vector e.g. c(\"t_start\" = 1, \"t_end\" = 365, \"dt\" = 1).")
      }
      if (length(missing_t) == 0) {
        if (times["t_end"] <= times["t_start"]) {
          add_problem("In `times`, `t_end` (", times["t_end"], ") must be greater than `t_start` (",
                      times["t_start"], ").")
        }
        if (times["dt"] <= 0) {
          add_problem("In `times`, `dt` must be a positive number (currently ", times["dt"], ").")
        }
      }
    }
  }

  # Compute expected n_days for water_temp length check (only if times is valid)
  expected_n_days <- tryCatch({
    if (!is.null(times) && all(required_times_names %in% names(times)))
      length(times["t_start"]:times["t_end"])
    else
      NA_integer_
  }, error = function(e) NA_integer_)

  # ---- 3. water_temp ---------------------------------------------------------
  if (missing(water_temp)) {
    add_problem("Parameter `water_temp` is missing. Provide a numeric vector of water temperatures (°C) ",
                "with one value per day of the simulation.")
  } else {
    if (!is.numeric(water_temp)) {
      add_problem("Provided parameter `water_temp` must be a numeric vector, but has class: <",
                  paste(class(water_temp), collapse = "/"), ">.")
    } else {
      if (any(is.na(water_temp))) {
        add_problem("Provided parameter `water_temp` contains ", sum(is.na(water_temp)),
                    " NA value(s). All temperatures must be non-missing.")
      }
      if (!is.na(expected_n_days) && length(water_temp) != expected_n_days) {
        add_problem("Provided parameter `water_temp` has length ", length(water_temp),
                    " but `times` implies ", expected_n_days, " days (t_start:",
                    times["t_start"], " to t_end:", times["t_end"], "). ",
                    "Provide one temperature value per simulation day.")
      }
    }
  }

  # ---- 4. feed_params --------------------------------------------------------
  required_nutrients  <- c("protein", "lipid", "carb")
  required_feed_fields <- c("proportion", "macro", "digestibility")

  if (missing(feed_params)) {
    add_problem("Parameter `feed_params` is missing. Provide a named list with elements ",
                "\"protein\", \"lipid\", and \"carb\", each being a list with ",
                "fields \"proportion\", \"macro\", and \"digestibility\".")
  } else {
    if (!is.list(feed_params)) {
      add_problem("Provided parameter `feed_params` must be a list, but has class: <",
                  paste(class(feed_params), collapse = "/"), ">.")
    } else {
      missing_nuts <- setdiff(required_nutrients, names(feed_params))
      for (nm in missing_nuts) {
        add_problem("Provided parameter `feed_params` is missing a \"", nm, "\" list. ",
                    "Add a list named \"", nm, "\" with fields \"proportion\", \"macro\", and \"digestibility\".")
      }
      # Check sub-fields for each present nutrient
      present_nuts <- intersect(required_nutrients, names(feed_params))
      for (nut in present_nuts) {
        elem <- feed_params[[nut]]
        if (!is.list(elem)) {
          add_problem("`feed_params[[\"", nut, "\"]]` must be a list, but has class: <",
                      paste(class(elem), collapse = "/"), ">.")
        } else {
          missing_fields <- setdiff(required_feed_fields, names(elem))
          for (fld in missing_fields) {
            add_problem("`feed_params[[\"", nut, "\"]]` is missing the \"", fld, "\" field. ",
                        "Each nutrient list must have \"proportion\", \"macro\", and \"digestibility\".")
          }
          # Check that present fields are numeric scalars
          present_fields <- intersect(required_feed_fields, names(elem))
          for (fld in present_fields) {
            val <- elem[[fld]]
            if (!is.numeric(val)) {
              add_problem("`feed_params[[\"", nut, "\"]]$", fld,
                          "` must be numeric, but has class: <",
                          paste(class(val), collapse = "/"), ">.")
            } else if (length(val) != 1 || is.na(val)) {
              add_problem("`feed_params[[\"", nut, "\"]]$", fld,
                          "` must be a single non-NA numeric value.")
            }
          }
        }
      }
    }
  }

  # ---- 5. init_weight --------------------------------------------------------
  if (missing(init_weight)) {
    add_problem("Parameter `init_weight` is missing. Provide a single positive numeric value ",
                "for the initial individual weight (g).")
  } else {
    if (!is.numeric(init_weight)) {
      add_problem("Provided parameter `init_weight` must be numeric, but has class: <",
                  paste(class(init_weight), collapse = "/"), ">.")
    } else if (length(init_weight) != 1 || is.na(init_weight)) {
      add_problem("Provided parameter `init_weight` must be a single non-NA numeric value.")
    } else if (init_weight <= 0) {
      add_problem("Provided parameter `init_weight` must be a positive number ",
                  "(currently ", init_weight, ").")
    }
  }

  # ---- 6. ingmax -------------------------------------------------------------
  if (missing(ingmax)) {
    add_problem("Parameter `ingmax` is missing. Provide it as a single positive numeric value ",
                "for the maximum mass-specific ingestion coefficient (g g^-m day^-1).")
  } else {
    if (!is.numeric(ingmax)) {
      add_problem("Provided parameter `ingmax` must be numeric, but has class: <",
                  paste(class(ingmax), collapse = "/"), ">.")
    } else if (length(ingmax) != 1 || is.na(ingmax)) {
      add_problem("Provided parameter `ingmax` must be a single non-NA numeric value.")
    } else if (ingmax <= 0) {
      add_problem("Provided parameter `ingmax` must be a positive number (currently ", ingmax, ").")
    }
  }

  # ---- 7. output_vars --------------------------------------------------------
  valid_output_vars <- c(
    "weight", "dw", "water_temp", "T_response",
    "P_excr", "L_excr", "C_excr",
    "P_uneat", "L_uneat", "C_uneat",
    "food_prov", "food_enc", "rel_feeding",
    "ing_pot", "ing_act", "E_assim", "E_somat",
    "anab", "catab", "O2", "NH4",
    "total_excr", "total_uneat", "metab",
    "nitrogen_excr", "nitrogen_uneat",
    "carbon_excr", "carbon_uneat",
    "total_carbon", "total_nitrogen", "SGR"
  )

  if (!missing(output_vars)) {
    if (!is.character(output_vars)) {
      add_problem("Provided parameter `output_vars` must be a character vector, but has class: <",
                  paste(class(output_vars), collapse = "/"), ">.")
    } else {
      invalid_vars <- setdiff(output_vars, valid_output_vars)
      if (length(invalid_vars) > 0) {
        add_problem("Provided parameter `output_vars` contains unrecognised variable(s): ",
                    paste(paste0("\"", invalid_vars, "\""), collapse = ", "), ". ",
                    "Valid options are: ",
                    paste(paste0("\"", valid_output_vars, "\""), collapse = ", "), ".")
      }
    }
  }

  # ---- Summary ---------------------------------------------------------------
  # Wrapper checkers collect these problems and print their own summary
  if (.return_problems) {
    return(problems)
  }

  if (length(problems) == 0) {
    message("All inputs look good — `fish_growth()` should run without errors.")
    return(invisible(TRUE))
  } else {
    message(sprintf(
      "Found %d problem%s with the inputs to `fish_growth()`:\n",
      length(problems), if (length(problems) == 1) "" else "s"
    ))
    for (i in seq_along(problems)) {
      message(sprintf("  [%d] %s", i, problems[i]))
    }
    return(invisible(FALSE))
  }
}


# ---------------------------------------------------------------------------
# Individual fish growth model
# ---------------------------------------------------------------------------

#' Simulate bioenergetic growth of a single individual over time
#'
#' Integrates the full bioenergetic model (based on Baldan et al. 2018) for
#' one individual fish over the specified time period, returning a matrix of
#' state variables at each time-step. Feed composition is supplied via
#' \code{feed_params} and all species biology and population variability
#' parameters are in \code{species_params}.
#'
#' @param species_params Named numeric vector of combined species and population
#'   parameters (see file header for full definitions). Key elements used here
#'   include \code{m}, \code{n}, \code{alpha}, \code{pk}, \code{k0},
#'   \code{omega}, \code{epsO2}, \code{epsprot}, \code{epslip},
#'   \code{epscarb}, \code{a}, \code{k}, \code{eff}, \code{Taa}, \code{Tma},
#'   \code{overFmean}, and \code{overFdelta}.
#' @param water_temp     Numeric vector. Water temperature (°C) at each
#'   time-step. Length must equal the number of days in the simulation.
#' @param feed_params    Named list with one element per macronutrient
#'   (\code{protein}, \code{lipid}, \code{carb}). Each element is
#'   itself a list with fields \code{ingred_proportion}, \code{ingred_macro}, and
#'   \code{digestibility}.
#' @param times          Named numeric vector with elements \code{t_start},
#'   \code{t_end}, and \code{dt} (time-step size in days).
#' @param init_weight    Numeric. Initial individual weight (g).
#' @param ingmax         Numeric. Maximum mass-specific ingestion coefficient
#'   (g g\eqn{^{-m}} day\eqn{^{-1}}).
#' @param output_vars    Character vector. Names of variables to include in the
#'   returned matrix. Any subset of the 22 base variables (\code{weight},
#'   \code{dw}, \code{water_temp}, \code{T_response}, \code{P_excr},
#'   \code{L_excr}, \code{C_excr}, \code{P_uneat}, \code{L_uneat},
#'   \code{C_uneat}, \code{food_prov}, \code{food_enc}, \code{rel_feeding},
#'   \code{ing_pot}, \code{ing_act}, \code{E_assim}, \code{E_somat},
#'   \code{anab}, \code{catab}, \code{O2}, \code{NH4}) and/or the 9 derived
#'   aggregate variables (\code{total_excr}, \code{total_uneat}, \code{metab},
#'   \code{nitrogen_excr}, \code{nitrogen_uneat}, \code{carbon_excr},
#'   \code{carbon_uneat}, \code{total_carbon}, \code{total_nitrogen}). Defaults
#'   to all 31 variables.
#'
#' @return Numeric matrix with one row per day. The \code{days} column is always
#'   present; remaining columns are those specified in \code{output_vars}.
fish_growth <- function(
  species_params,
  water_temp,
  feed_params,
  times,
  init_weight,
  ingmax,
  output_vars = c("weight", "dw", "water_temp", "T_response", "P_excr", "L_excr", "C_excr", "P_uneat", "L_uneat", "C_uneat", "food_prov", "food_enc", "rel_feeding", "ing_pot", "ing_act", "E_assim", "E_somat", "anab", "catab", "O2", "NH4", "total_excr", "total_uneat", "metab", "nitrogen_excr", "nitrogen_uneat", "carbon_excr", "carbon_uneat", "total_carbon", "total_nitrogen", "SGR")
) {
  # Pre-calculate array sizes and MC values
  n_days <- length(times['t_start']:times['t_end'])
  overF  <- (1 + rnorm(n_days, species_params['overFmean'], species_params['overFdelta']))

  # Always allocate all 22 base columns — the computation loop requires all of
  # them regardless of output_vars. Aggregate columns are appended after the loop.
  base_cols <- c('days', 'weight', 'dw', 'water_temp', 'T_response', 'P_excr',
                 'L_excr', 'C_excr', 'P_uneat', 'L_uneat', 'C_uneat', 'food_prov',
                 'food_enc', 'rel_feeding', 'ing_pot', 'ing_act', 'E_assim',
                 'E_somat', 'anab', 'catab', 'O2', 'NH4')
  result <- matrix(NA, nrow = n_days, ncol = length(base_cols))
  colnames(result) <- base_cols

  # Initialize first values
  result[, 'days']       <- (times['t_start']:times['t_end']) * times['dt']
  result[1, 'weight']    <- init_weight
  result[, 'water_temp'] <- water_temp

  # Main calculation loop
  for (i in 1:(n_days - 1)) {
    # Temperature response and ingestion calculations
    result[i, 'rel_feeding'] <- feeding_rate(result[i, 'water_temp'], species_params)
    result[i, 'ing_pot']     <- ingmax * (result[i, 'weight']^species_params['m']) * result[i, 'rel_feeding']

    # Food provision and ingestion
    result[i, 'food_prov'] <- food_prov_rate(
      species_params = species_params,
      water_temp     = result[i, 'water_temp'],
      ing_pot        = result[i, 'ing_pot']/species_params['eff'],
      ing_pot_min    = ingmax * (result[i, 'weight']^species_params['m']) * feeding_rate(species_params['Taa'], species_params),
      overF          = overF[i]
    )
    result[i, 'food_enc'] <- species_params['eff'] * result[i, 'food_prov']
    result[i, 'ing_act']  <- min(result[i, 'food_enc'], result[i, 'ing_pot'])

    # Energy content of somatic tissue at current weight
    result[i, 'E_somat'] <- species_params['a'] * result[i, 'weight']^species_params['k']

    # Process feed components
    app_carbs    <- apportion_feed(
      result[i, 'food_prov'],
      result[i, 'ing_act'],
      feed_params[['carb']]$proportion,
      feed_params[['carb']]$macro,
      feed_params[['carb']]$digestibility
    )
    app_lipids   <- apportion_feed(
      result[i, 'food_prov'], result[i, 'ing_act'],
      feed_params[['lipid']]$proportion,
      feed_params[['lipid']]$macro,
      feed_params[['lipid']]$digestibility
    )
    app_proteins <- apportion_feed(
      result[i, 'food_prov'], result[i, 'ing_act'],
      feed_params[['protein']]$proportion,
      feed_params[['protein']]$macro,
      feed_params[['protein']]$digestibility
    )

    # Excretion and uneaten-feed waste
    result[i, c('C_excr', 'L_excr', 'P_excr')]   <- c(app_carbs['excreted'],  app_lipids['excreted'],  app_proteins['excreted'])
    result[i, c('C_uneat', 'L_uneat', 'P_uneat')] <- c(app_carbs['uneaten'],   app_lipids['uneaten'],   app_proteins['uneaten'])

    # Energy assimilated from feed
    result[i, 'E_assim'] <-
      app_carbs['assimilated']    * species_params['epscarb'] +
      app_lipids['assimilated']   * species_params['epslip']  +
      app_proteins['assimilated'] * species_params['epsprot']

    # Temperature-dependent metabolism
    result[i, 'T_response'] <- exp(species_params['pk'] * result[i, 'water_temp'])
    result[i, 'anab']       <- result[i, 'E_assim'] * (1 - species_params['alpha'])
    result[i, 'catab']      <- species_params['epsO2'] * species_params['k0'] *
      result[i, 'T_response'] * (result[i, 'weight']^species_params['n']) *
      species_params['omega']

    # Oxygen consumption and ammonium excretion
    result[i, 'O2']  <- result[i, 'catab'] / species_params['epsO2']
    result[i, 'NH4'] <- result[i, 'O2'] * 0.06

    # Weight increment (Euler integration)
    result[i, 'dw']           <- (result[i, 'anab'] - result[i, 'catab']) / result[i, 'E_somat']
    result[i + 1, 'weight']   <- result[i, 'weight'] + result[i, 'dw'] * times['dt']
  }

  # Always compute all aggregate variables — they all source from base columns
  # which are guaranteed to be present. This ensures dependency chains (e.g.
  # total_carbon requires carbon_excr) are always satisfied regardless of what
  # the user puts in output_vars. Subset to output_vars only at return.
  nitrogen_excr  <- get_nitrogen(result[, 'P_excr'])
  nitrogen_uneat <- get_nitrogen(result[, 'P_uneat'])
  carbon_excr    <- get_carbon(P = result[, 'P_excr'],  L = result[, 'L_excr'],  C = result[, 'C_excr'])
  carbon_uneat   <- get_carbon(P = result[, 'P_uneat'], L = result[, 'L_uneat'], C = result[, 'C_uneat'])
  SGR            <- ((log(result[, 'weight']) - log(result[1, 'weight'])) / (result[, 'days']-1)) * 100

  agg_mat <- cbind(
    total_excr     = result[, 'P_excr']  + result[, 'L_excr']  + result[, 'C_excr'],
    total_uneat    = result[, 'P_uneat'] + result[, 'L_uneat'] + result[, 'C_uneat'],
    metab          = result[, 'anab'] - result[, 'catab'],
    nitrogen_excr  = nitrogen_excr,
    nitrogen_uneat = nitrogen_uneat,
    carbon_excr    = carbon_excr,
    carbon_uneat   = carbon_uneat,
    total_carbon   = carbon_excr   + carbon_uneat,
    total_nitrogen = nitrogen_excr + nitrogen_uneat,
    SGR            = SGR
  )

  result <- cbind(result, agg_mat)

  # Subset to days + the user-requested output_vars
  keep_cols <- c('days', base::intersect(output_vars, colnames(result)))
  return(result[, keep_cols, drop = FALSE])
}

# ---------------------------------------------------------------------------
# Farm-level growth models
# ---------------------------------------------------------------------------

#' Simulate all individuals in a farm and return full per-individual trajectories
#'
#' The core farm simulation function. Runs \code{fish_growth()} for \code{MC_pop}
#' individuals in parallel (via \pkg{furrr}) and collects each individual's full
#' time-series into a list of \code{MC_pop × n_days} matrices. Derived aggregate
#' and elemental variables are computed at the farm level (more efficient than
#' per-individual calculation). No consolidation to farm-level summaries or
#' population scaling is applied — use \code{consolidate_farm()} and
#' \code{scale_farm_population()} for those steps, or the \code{farm_growth()}
#' wrapper which calls all three in sequence.
#'
#' When \code{use_MC_population = TRUE} (default), individual initial weights and
#' maximum ingestion rates are drawn from normal distributions parameterised by
#' \code{meanW}/\code{deltaW} and \code{meanImax}/\code{deltaImax} in
#' \code{species_params}. When \code{use_MC_population = FALSE}, all individuals
#' are identical (variability parameters are zeroed) and \code{MC_pop} is forced
#' to 1.
#'
#' @param species_params    Named numeric vector of combined species and
#'   population parameters (see file header). Must include \code{meanW},
#'   \code{deltaW}, \code{meanImax}, and \code{deltaImax} in addition to all
#'   bioenergetic parameters required by \code{fish_growth()}.
#' @param feed_params       Named list of macronutrient parameters (see
#'   \code{fish_growth()}).
#' @param water_temp        Numeric vector. Water temperature (°C) at each
#'   time-step.
#' @param times             Named numeric vector with \code{t_start},
#'   \code{t_end}, and \code{dt}.
#' @param use_MC_population Logical. If \code{TRUE} (default), sample individual
#'   weights and ingestion rates from normal distributions to represent
#'   population variability. If \code{FALSE}, all individuals are identical.
#' @param MC_pop            Integer. Number of individuals to simulate. Ignored
#'   (forced to 1) when \code{use_MC_population = FALSE}.
#' @param output_vars       Character vector. Names of variables to return (see
#'   \code{fish_growth()} for the full list of available base and aggregate
#'   variables). Defaults to all 31 variables. The \code{days} variable is always
#'   retained internally for use by \code{consolidate_farm()}.
#'
#' @return Named list of matrices, one per variable in \code{output_vars} plus
#'   \code{days}, each of dimensions \code{MC_pop × n_days} (individuals as
#'   rows, time-steps as columns).
farm_growth_full <- function(
  species_params, 
  feed_params, 
  water_temp, 
  times,
  use_MC_population = TRUE, 
  MC_pop, 
  output_vars = c("weight", "dw", "water_temp", "T_response", "P_excr", "L_excr", "C_excr", "P_uneat", "L_uneat", "C_uneat", "food_prov", "food_enc", "rel_feeding", "ing_pot", "ing_act", "E_assim", "E_somat", "anab", "catab", "O2", "NH4", "total_excr", "total_uneat", "metab", "nitrogen_excr", "nitrogen_uneat", "carbon_excr", "carbon_uneat", "total_carbon", "total_nitrogen","SGR")
) {

  # When uniform population is requested, zero out variability and use one individual
  if (!use_MC_population) {
    species_params['deltaW']    <- 0
    species_params['deltaImax'] <- 0
    species_params['deltaW'] <- 0
    MC_pop <- 1
  }

  # Generate all random values upfront
  init_weights <- rnorm(MC_pop, mean = species_params['meanW'],    sd = species_params['deltaW'])
  ingmaxes     <- rnorm(MC_pop, mean = species_params['meanImax'], sd = species_params['deltaImax'])

  # Run parallel simulation for individuals
  # init_w <- init_weights[1]
  # ing_m <- ingmaxes[1]
  mc_results <- future_map2(
    init_weights, 
    ingmaxes, 
    function(init_w, ing_m) {
      fish_growth(
        species_params = species_params,
        water_temp     = water_temp,
        feed_params    = feed_params,
        times          = times,
        init_weight    = init_w,
        ingmax         = ing_m,
        output_vars    = output_vars
      )
  },
  .options = furrr_options(seed = TRUE)
  )

  stat_names <- colnames(mc_results[[1]])
  # Stack all individuals — individuals are rows, time-steps are columns
  all_results <- lapply(1:length(stat_names), function(col_idx) {
    t(sapply(mc_results, function(mat_idx) mat_idx[, col_idx]))
  }) %>%
    setNames(stat_names)

  # Subset to only the requested output_vars (days always kept for consolidate_farm())
  return(all_results)
}


#' Consolidate individual fish results to farm-level means and standard deviations
#'
#' Takes the list-of-matrices output from \code{farm_growth_full()} and reduces
#' each variable across individuals, producing a per-time-step mean and standard
#' deviation. The \code{days} variable is extracted and returned separately as it
#' is the same for all individuals and does not require summarising.
#'
#' @param full_results Named list of \code{MC_pop × n_days} matrices as returned
#'   by \code{farm_growth_full()}.
#'
#' @return Named list with two elements:
#'   \describe{
#'     \item{days}{Numeric vector of time values (days).}
#'     \item{stats}{Named list of \code{n_days × 2} matrices, one per variable
#'       (excluding \code{days}). Column 1 is the cross-individual mean;
#'       column 2 is the cross-individual standard deviation.}
#'   }
consolidate_farm <- function(full_results) {

  days      <- full_results[["days"]][1, ]   # identical for all individuals; take first row
  var_names <- names(full_results)[names(full_results) != "days"]

  stats <- lapply(var_names, function(nm) {
    cbind(
      colMeans(full_results[[nm]]),
      matrixStats::colSds(full_results[[nm]])
    ) %>%
      as.matrix() %>% unname()
  }) %>%
    setNames(var_names)

  list(days = days, stats = stats)
}


#' Combine consolidated results from several chunks of individuals
#'
#' Pools a list of \code{consolidate_farm()} outputs, each computed on a
#' separate chunk of individuals, into a single consolidated result equivalent
#' to running \code{consolidate_farm()} on all individuals at once. Means are
#' combined as a size-weighted average; standard deviations are pooled using the
#' within- and between-chunk sums of squares with an \code{N - 1} denominator,
#' matching \code{matrixStats::colSds()}.
#'
#' @param chunk_results List of outputs from \code{consolidate_farm()}.
#' @param chunk_sizes   Integer vector. Number of individuals in each chunk.
#'
#' @return Named list with elements \code{days} and \code{stats}, in the same
#'   structure as \code{consolidate_farm()}.
combine_consolidated <- function(chunk_results, chunk_sizes) {

  if (length(chunk_results) == 1) return(chunk_results[[1]])

  days      <- chunk_results[[1]][["days"]]
  var_names <- names(chunk_results[[1]][["stats"]])
  N         <- sum(chunk_sizes)

  stats <- lapply(var_names, function(nm) {
    means <- sapply(chunk_results, function(cr) cr[["stats"]][[nm]][, 1])
    sds   <- sapply(chunk_results, function(cr) cr[["stats"]][[nm]][, 2])
    if (is.null(dim(means))) {
      means <- matrix(means, nrow = 1)
      sds   <- matrix(sds,   nrow = 1)
    }
    # A chunk of one individual has SD NA but contributes zero within-chunk SS
    sds[, chunk_sizes == 1] <- 0

    pooled_mean <- as.vector(means %*% chunk_sizes) / N
    ss_within   <- as.vector(sds^2 %*% (chunk_sizes - 1))
    ss_between  <- as.vector((means - pooled_mean)^2 %*% chunk_sizes)
    pooled_sd   <- sqrt((ss_within + ss_between) / (N - 1))

    unname(cbind(pooled_mean, pooled_sd))
  }) %>%
    setNames(var_names)

  list(days = days, stats = stats)
}


#' Scale population-level farm outputs by the stocking/mortality trajectory
#'
#' Takes the output of \code{consolidate_farm()} and multiplies a defined set of
#' population-total variables (waste fluxes, elemental outputs, O2, NH4, etc.)
#' by \code{N_pop} at each time-step. The standard deviation column for each
#' scaled variable is converted from absolute to relative (CV) before scaling,
#' then back to absolute afterwards. The result mirrors the structure returned by
#' \code{consolidate_farm()}.
#'
#' @param consolidated Named list as returned by \code{consolidate_farm()}, with
#'   elements \code{days} (numeric vector) and \code{stats} (named list of
#'   \code{n_days × 2} matrices).
#' @param N_pop        Numeric vector. Number of individuals in the farm at each
#'   time-step (from \code{generate_pop()}). Must be at least as long as the
#'   number of time-steps.
#' @param scaled_vars  Character vector. Names of variables in \code{stats} to
#'   scale by \code{N_pop} and return. Only variables present in both
#'   \code{scaled_vars} and \code{consolidated$stats} are processed. Defaults to
#'   a selection of population-scalable variables: \code{weight}, \code{P_excr}, 
#'   \code{L_excr}, \code{C_excr}, \code{P_uneat}, \code{L_uneat}, \code{C_uneat},
#'   \code{total_excr}, \code{total_uneat}, \code{NH4}, \code{food_prov},
#'   \code{nitrogen_excr}, \code{nitrogen_uneat}, \code{carbon_excr},
#'   \code{carbon_uneat}, \code{total_carbon}, \code{total_nitrogen}.
#'
#' @return Named list with two elements:
#'   \describe{
#'     \item{days}{Numeric vector of time values (days).}
#'     \item{stats}{Named list of \code{n_days × 2} matrices, one per variable
#'       in \code{scaled_vars} (intersected with available variables), with names
#'       suffixed by \code{_scaled}. Column 1 is the population-scaled mean;
#'       column 2 is the population-scaled standard deviation.}
#'   }
scale_farm_population <- function(
  consolidated, 
  N_pop, 
  scaled_vars = c("weight", "P_excr", "L_excr", "C_excr", "P_uneat", 
  "L_uneat", "C_uneat", "total_excr", "total_uneat", "NH4", 
  "food_prov", "nitrogen_excr", "nitrogen_uneat", "carbon_excr", "carbon_uneat", 
  "total_carbon", "total_nitrogen")
) {

  days  <- consolidated[["days"]]
  stats <- consolidated[["stats"]]

  # Variables whose values represent per-individual means and must be
  # multiplied by N_pop to obtain farm-level totals
  for (stat_nm in scaled_vars) {
    # Convert SD from absolute to relative (CV), scale mean, then back to absolute
    stats[[stat_nm]][, 2] <- stats[[stat_nm]][, 2] / stats[[stat_nm]][, 1]
    stats[[stat_nm]][, 1] <- stats[[stat_nm]][, 1] * N_pop[1:length(days)]
    stats[[stat_nm]][, 2] <- stats[[stat_nm]][, 1] * stats[[stat_nm]][, 2]
  }

  # Subset to only the scaled variables, rename with _scaled suffix,
  # and return in consolidate_farm() structure
  stats <- stats[base::intersect(scaled_vars, names(stats))]
  names(stats) <- paste0(names(stats), "_scaled")

  list(days = days, stats = stats)
}


# ---------------------------------------------------------------------------
# Input validation for farm_growth()
# ---------------------------------------------------------------------------

#' Check that all inputs required by \code{farm_growth()} are present and valid
#'
#' Wrapper around \code{\link{check_fish_growth_inputs}}, mirroring the
#' relationship between \code{fish_growth()} and \code{farm_growth()}. Checks on
#' the shared arguments (\code{species_params}, \code{water_temp},
#' \code{feed_params}, \code{times}, \code{output_vars}) are delegated to
#' \code{check_fish_growth_inputs()}; this function adds the farm-level checks:
#' \itemize{
#'   \item \code{use_MC_population} is a single \code{TRUE}/\code{FALSE}.
#'   \item \code{MC_pop} is a single positive whole number (only when
#'     \code{use_MC_population = TRUE}).
#'   \item The population-variability parameters \code{meanW}, \code{deltaW},
#'     \code{meanImax}, \code{deltaImax} in \code{species_params} are present,
#'     numeric, non-NA, with positive means and (when
#'     \code{use_MC_population = TRUE}) non-negative SDs.
#'   \item When \code{use_MC_population = TRUE}, 5000 test draws from the
#'     \code{rnorm()} distributions used by \code{farm_growth_full()} for
#'     initial weight and maximum ingestion rate produce no negative values and
#'     no values below 10\% of the respective mean. 5000 draws are always used,
#'     regardless of \code{MC_pop}. The session's RNG state is restored
#'     afterwards, so calling this function does not alter subsequent random
#'     draws.
#'   \item \code{N_pop} is a non-NA, non-negative numeric vector the same length
#'     as \code{water_temp}.
#'   \item \code{scaled_vars} is a character vector whose elements are all
#'     available in \code{output_vars} (or in the full set of model outputs when
#'     \code{output_vars = NULL}).
#' }
#' As with \code{check_fish_growth_inputs()}, all problems are collected and
#' printed together at the end.
#'
#' @inheritParams farm_growth
#'
#' @return Invisibly returns \code{TRUE} if all checks pass, or \code{FALSE} if
#'   any problems were found. In both cases a summary is printed to the console.
check_farm_growth_inputs <- function(
  species_params,
  feed_params,
  water_temp,
  times,
  N_pop,
  use_MC_population = TRUE,
  MC_pop,
  output_vars = NULL,
  scaled_vars = c("weight", "dw", "P_excr", "L_excr", "C_excr", "P_uneat", "L_uneat", "C_uneat", "ing_act", "total_excr", "total_uneat", "O2", "NH4", "food_prov", "nitrogen_excr", "nitrogen_uneat", "carbon_excr", "carbon_uneat", "total_carbon", "total_nitrogen")
) {

  problems <- character(0)

  add_problem <- function(...) {
    problems <<- c(problems, paste0(...))
  }

  # ---- 1. Shared checks, delegated to check_fish_growth_inputs() -------------
  # init_weight and ingmax are drawn from meanW / meanImax inside
  # farm_growth_full(), so placeholders satisfy the scalar checks here; the
  # distribution parameters themselves are checked in sections 4-5 below.
  # Arguments are only forwarded when supplied so that missing() propagates.
  fg_args <- list(init_weight = 1, ingmax = 1, .return_problems = TRUE)
  if (!missing(species_params)) fg_args$species_params <- species_params
  if (!missing(water_temp))     fg_args$water_temp     <- water_temp
  if (!missing(feed_params))    fg_args$feed_params    <- feed_params
  if (!missing(times))          fg_args$times          <- times
  if (!is.null(output_vars))    fg_args$output_vars    <- output_vars

  problems <- c(problems, do.call(check_fish_growth_inputs, fg_args))

  # ---- 2. use_MC_population --------------------------------------------------
  mc_flag_valid <- is.logical(use_MC_population) &&
    length(use_MC_population) == 1 && !is.na(use_MC_population)

  if (!mc_flag_valid) {
    add_problem("Provided parameter `use_MC_population` must be a single TRUE or FALSE value, ",
                "but is: <", paste(deparse(use_MC_population), collapse = ""), ">.")
  }
  use_MC <- mc_flag_valid && use_MC_population

  # ---- 3. MC_pop (only required when use_MC_population = TRUE) ---------------
  if (use_MC) {
    if (missing(MC_pop)) {
      add_problem("Parameter `MC_pop` is missing. Provide a single positive whole number giving the ",
                  "number of Monte Carlo individuals to simulate (required when `use_MC_population = TRUE`).")
    } else if (!is.numeric(MC_pop)) {
      add_problem("Provided parameter `MC_pop` must be a whole number, but has class: <",
                  paste(class(MC_pop), collapse = "/"), ">.")
    } else if (length(MC_pop) != 1 || is.na(MC_pop)) {
      add_problem("Provided parameter `MC_pop` must be a single non-NA whole number.")
    } else if (MC_pop != round(MC_pop) || MC_pop < 1) {
      add_problem("Provided parameter `MC_pop` must be a positive whole number (currently ", MC_pop, ").")
    }
  }

  # ---- 4. Population-variability parameters ----------------------------------
  # Presence, numeric class and NA status of these are already flagged by
  # check_fish_growth_inputs(); here we check the values make sense as
  # rnorm() mean / sd arguments.
  pop_params <- c("meanW", "deltaW", "meanImax", "deltaImax")
  pop_labels <- c(meanW = "initial weights", meanImax = "maximum ingestion rates")

  sp_usable <- !missing(species_params) && is.numeric(species_params) &&
    !is.null(names(species_params)) &&
    all(pop_params %in% names(species_params)) &&
    !anyNA(species_params[pop_params])

  dist_ok <- FALSE
  if (sp_usable) {
    dist_ok <- TRUE
    for (nm in c("meanW", "meanImax")) {
      if (species_params[nm] <= 0) {
        dist_ok <- FALSE
        add_problem("`", nm, "` in `species_params` must be positive (currently ", species_params[nm],
                    "); it is the mean of the distribution from which individual ",
                    pop_labels[nm], " are drawn.")
      }
    }
    if (use_MC) {
      for (nm in c("deltaW", "deltaImax")) {
        if (species_params[nm] < 0) {
          dist_ok <- FALSE
          add_problem("`", nm, "` in `species_params` must be non-negative (currently ",
                      species_params[nm], "); it is a standard deviation.")
        }
      }
    }
  }

  # ---- 5. Test draws of init_weight and ingmax -------------------------------
  # farm_growth_full() draws from unbounded normals; flag parameterisations
  # that would yield negative or implausibly small individuals.
  if (use_MC && dist_ok) {
    n_test_draws <- 5000

    # Preserve the session RNG state so this check has no side effects
    has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (has_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)

    check_draws <- function(mean_nm, sd_nm, quantity, arg_nm) {
      mu <- unname(species_params[mean_nm])
      sd <- unname(species_params[sd_nm])
      x  <- rnorm(n_test_draws, mean = mu, sd = sd)
      n_neg <- sum(x < 0)
      n_low <- sum(x < 0.1 * mu)
      if (n_low > 0) {
        add_problem(
          "With `", mean_nm, "` = ", mu, " and `", sd_nm, "` = ", sd, ", ",
          n_low, " of ", n_test_draws, " test draws (", round(100 * n_low / n_test_draws, 2), "%) of `",
          arg_nm, "` fell below 10% of `", mean_nm, "` (", 0.1 * mu, "), of which ",
          n_neg, " were negative. `farm_growth_full()` draws ", quantity,
          " with rnorm(), so these would produce implausible individuals. ",
          "Reduce `", sd_nm, "` (`", sd_nm, "`/`", mean_nm, "` is currently ", round(sd / mu, 3),
          "; roughly <= 0.25 avoids this) or use a truncated distribution (e.g. msm::rtnorm())."
        )
      }
    }

    check_draws("meanW",    "deltaW",    "initial weights",         "init_weight")
    check_draws("meanImax", "deltaImax", "maximum ingestion rates", "ingmax")

    if (has_seed) assign(".Random.seed", old_seed, envir = globalenv())
  }

  # ---- 6. N_pop --------------------------------------------------------------
  if (missing(N_pop)) {
    add_problem("Parameter `N_pop` is missing. Provide a numeric vector of the number of individuals ",
                "in the farm at each time-step (e.g. from `generate_pop()`), the same length as `water_temp`.")
  } else if (!is.numeric(N_pop)) {
    add_problem("Provided parameter `N_pop` must be a numeric vector, but has class: <",
                paste(class(N_pop), collapse = "/"), ">.")
  } else {
    if (anyNA(N_pop)) {
      add_problem("Provided parameter `N_pop` contains ", sum(is.na(N_pop)),
                  " NA value(s). All population values must be non-missing.")
    }
    if (any(N_pop < 0, na.rm = TRUE)) {
      add_problem("Provided parameter `N_pop` contains ", sum(N_pop < 0, na.rm = TRUE),
                  " negative value(s). Population size cannot be negative.")
    }
    if (!missing(water_temp) && is.numeric(water_temp) && length(N_pop) != length(water_temp)) {
      add_problem("Provided parameter `N_pop` has length ", length(N_pop), " but `water_temp` has length ",
                  length(water_temp), ". Provide one population value per simulation day.")
    }
  }

  # ---- 7. scaled_vars --------------------------------------------------------
  all_model_vars <- c(
    "weight", "dw", "water_temp", "T_response",
    "P_excr", "L_excr", "C_excr",
    "P_uneat", "L_uneat", "C_uneat",
    "food_prov", "food_enc", "rel_feeding",
    "ing_pot", "ing_act", "E_assim", "E_somat",
    "anab", "catab", "O2", "NH4",
    "total_excr", "total_uneat", "metab",
    "nitrogen_excr", "nitrogen_uneat",
    "carbon_excr", "carbon_uneat",
    "total_carbon", "total_nitrogen", "SGR"
  )

  if (!is.character(scaled_vars)) {
    add_problem("Provided parameter `scaled_vars` must be a character vector, but has class: <",
                paste(class(scaled_vars), collapse = "/"), ">.")
  } else {
    # scale_farm_population() errors on any variable that was not simulated
    available_vars <- if (is.character(output_vars)) output_vars else all_model_vars
    unavailable <- setdiff(scaled_vars, available_vars)
    if (length(unavailable) > 0) {
      add_problem("Provided parameter `scaled_vars` contains variable(s) that will not be simulated: ",
                  paste(paste0("\"", unavailable, "\""), collapse = ", "), ". ",
                  "Either add them to `output_vars` or remove them from `scaled_vars`.")
    }
  }

  # ---- Summary ---------------------------------------------------------------
  if (length(problems) == 0) {
    message("All inputs look good — `farm_growth()` should run without errors.")
    return(invisible(TRUE))
  } else {
    message(sprintf(
      "Found %d problem%s with the inputs to `farm_growth()`:\n",
      length(problems), if (length(problems) == 1) "" else "s"
    ))
    for (i in seq_along(problems)) {
      message(sprintf("  [%d] %s", i, problems[i]))
    }
    return(invisible(FALSE))
  }
}


#' Simulate farm-level growth with optional Monte Carlo population variability
#'
#' Convenience wrapper that calls \code{farm_growth_full()},
#' \code{consolidate_farm()}, and \code{scale_farm_population()} in sequence,
#' returning consolidated, population-scaled farm output. When
#' \code{use_MC_population = TRUE} (default), individual initial weights and
#' maximum ingestion rates are drawn from normal distributions; when
#' \code{FALSE}, all individuals are identical and \code{MC_pop} is forced to 1.
#'
#' @param species_params    Named numeric vector of combined species and
#'   population parameters (see file header). Must include \code{meanW},
#'   \code{deltaW}, \code{meanImax}, and \code{deltaImax} in addition to all
#'   bioenergetic parameters required by \code{fish_growth()}.
#' @param feed_params       Named list of macronutrient parameters (see
#'   \code{fish_growth()}).
#' @param water_temp        Numeric vector. Water temperature (°C) at each
#'   time-step.
#' @param times             Named numeric vector with \code{t_start},
#'   \code{t_end}, and \code{dt}.
#' @param N_pop             Numeric vector. Number of individuals in the farm
#'   at each time-step (from \code{generate_pop()}).
#' @param use_MC_population Logical. If \code{TRUE} (default), sample
#'   individual weights and ingestion rates from normal distributions to
#'   represent population variability. If \code{FALSE}, all individuals are
#'   identical.
#' @param MC_pop            Integer. Number of Monte Carlo individuals to
#'   simulate. Ignored (forced to 1) when \code{use_MC_population = FALSE}.
#' @param output_vars       Character vector or \code{NULL}. Names of variables
#'   to simulate and return (passed to \code{farm_growth_full()}; see
#'   \code{fish_growth()} for the full variable list). \code{NULL} (default)
#'   returns all 31 variables.
#' @param scaled_vars       Character vector. Names of variables to scale by
#'   \code{N_pop} (passed to \code{scale_farm_population()}). Defaults to all
#'   population-scalable variables (see \code{scale_farm_population()}).
#'
#' @return Named list with two elements:
#'   \describe{
#'     \item{days}{Numeric vector of time values (days).}
#'     \item{stats}{Named list of \code{n_days × 2} matrices combining the
#'       outputs of \code{consolidate_farm()} (per-individual means/SDs for
#'       variables in \code{output_vars}) and \code{scale_farm_population()}
#'       (population-scaled means/SDs for variables in \code{scaled_vars},
#'       with names suffixed by \code{_scaled}).}
#'   }
farm_growth <- function(
  species_params,
  feed_params,
  water_temp,
  times,
  N_pop,
  use_MC_population = TRUE,
  MC_pop,
  output_vars = NULL,
  scaled_vars = c("weight", "dw", "P_excr", "L_excr", "C_excr", "P_uneat", "L_uneat", "C_uneat", "ing_act", "total_excr", "total_uneat", "O2", "NH4", "food_prov", "nitrogen_excr", "nitrogen_uneat", "carbon_excr", "carbon_uneat", "total_carbon", "total_nitrogen")
) {
  # Simulate individuals in chunks so that the full MC_pop x n_days matrices
  # are never held in memory at once; each chunk is consolidated immediately
  # and the chunk summaries are pooled afterwards.
  chunk_size  <- 250
  n_indiv     <- if (use_MC_population) MC_pop else 1
  chunk_sizes <- rep(chunk_size, n_indiv %/% chunk_size)
  if (n_indiv %% chunk_size > 0) chunk_sizes <- c(chunk_sizes, n_indiv %% chunk_size)

  chunk_results <- lapply(chunk_sizes, function(n_chunk) {
    # NULL output_vars defers to farm_growth_full()'s own default (all variables)
    if (is.null(output_vars)) {
      full_results <- farm_growth_full(species_params, feed_params, water_temp, times, use_MC_population, n_chunk)
    } else {
      full_results <- farm_growth_full(species_params, feed_params, water_temp, times, use_MC_population, n_chunk, output_vars = output_vars)
    }
    consolidate_farm(full_results)
  })
  consolidated <- combine_consolidated(chunk_results, chunk_sizes)

  if (!is.null(scaled_vars)) {
    scaled      <- scale_farm_population(consolidated, N_pop, scaled_vars = scaled_vars)
    stats       <- c(consolidated[["stats"]], scaled[["stats"]])
  } else {
    stats       <- consolidated[["stats"]]
  }

  list(
    days  = consolidated[["days"]],
    stats = stats
  )
}


# ---------------------------------------------------------------------------
# Utility / post-processing
# ---------------------------------------------------------------------------

#' Subset and reshape full farm results to a tidy long-format data frame
#'
#' Takes the list-of-matrices output from \code{farm_growth_full()} and
#' converts a selected subset of variables into a single tidy (long-format)
#' data frame suitable for plotting and analysis with \pkg{ggplot2} or
#' \pkg{dplyr}.
#'
#' @param full_results Named list of matrices as returned by
#'   \code{farm_growth_full()}. Each matrix is \code{MC_pop} × \code{n_days}.
#' @param out_vars Character vector. Names of variables to retain. Must be
#'   valid names present in \code{full_results}. Available variables include
#'   the 22 base outputs from \code{fish_growth()} plus the 9 derived aggregate
#'   variables: \code{total_excr}, \code{total_uneat}, \code{metab},
#'   \code{nitrogen_excr}, \code{nitrogen_uneat}, \code{carbon_excr},
#'   \code{carbon_uneat}, \code{total_carbon}, \code{total_nitrogen}.
#'
#' @return A tidy long-format data frame with columns:
#'   \describe{
#'     \item{fish}{Integer index identifying each simulated individual.}
#'     \item{prod_t}{Integer time-step index.}
#'     \item{value}{Numeric value of the output variable.}
#'     \item{measure}{Factor indicating the output variable name.}
#'   }
decomposed_to_tidy <- function(
  full_results, 
  output_vars = NULL
) {

  selected_vars <- if (is.null(output_vars)) {
    names(full_results)[names(full_results) != "days"]
  } else {
    output_vars
  }

  subset_results <- full_results[selected_vars]

  map_dfr(1:length(subset_results), function(col_idx) {
    res <- reshape2::melt(subset_results[[col_idx]]) %>%
      mutate(measure = as.factor(selected_vars[col_idx]))
    colnames(res) <- c("fish", "prod_t", "value", "measure")
    res
  })
}

# Same as above but for MC farm results (without individual fish)
decomposed_to_tidy_2 <- function(
  full_results, 
  output_vars = NULL
) {

  selected_vars <- if (is.null(output_vars)) {
    names(full_results[["stats"]])[names(full_results[["stats"]]) != "days"]
  } else {
    output_vars
  }

  subset_results <- full_results[["stats"]][selected_vars]

  map_dfr(1:length(subset_results), function(col_idx) {
    res <- as.data.frame(subset_results[[col_idx]])
    colnames(res) <- c("mean", "sd")
    res$doy <- full_results[["days"]]
    res$measure <- as.factor(selected_vars[col_idx])
    res
  })
}

format_feeds <- function(feeds_df, ingredients_df, digestibility_df) {
  feed_names <- unique(feeds_df$feed)
  ing_names <- unique(feeds_df$ingredient)
  macro_names <- c("protein", "lipid", "carb")

  # check for missing ingredients
  missing_from_ingredients <- setdiff(ing_names, ingredients_df$ingredient)
  missing_from_digestibility <- setdiff(ing_names, digestibility_df$ingredient)

  if (length(missing_from_ingredients) > 0) {
    stop("The following ingredients in `feeds_df` are missing from `ingredients_df`: ",
        paste(missing_from_ingredients, collapse = ", "))
  }

  if (length(missing_from_digestibility) > 0) {
    stop("The following ingredients in `feeds_df` are missing from `digestibility_df`: ",
        paste(missing_from_digestibility, collapse = ", "))
  }
  
  feeds_df_full <- feeds_df %>% 
    left_join(
      ingredients_df %>% dplyr::select(ingredient, protein, lipid, carb),
      by = "ingredient",
      relationship = "many-to-many"
    ) %>% 
    left_join(
      digestibility_df %>% dplyr::select(ingredient, protein_digestibility, lipid_digestibility, carb_digestibility),
      by = "ingredient",
      relationship = "many-to-many"
    )
  
  # Make sure the ingredients sum to 1
  feeds_df_full <- feeds_df_full %>% 
    filter(!is.na(proportion)) %>% 
    group_by(feed) %>% 
    mutate(sum_proportion = sum(proportion)) %>% 
    ungroup() %>% 
    mutate(proportion = proportion/sum_proportion) %>% 
    dplyr::select(-sum_proportion)

    map(feed_names, function(fn) {
      df <- feeds_df_full %>% 
        filter(feed == fn)
      map(macro_names, function(mn) {
        df2 <- df %>% dplyr::select(feed, ingredient, proportion, contains(mn))
        colnames(df2) <- c("feed", "ingredient", "proportion", "macro", "digestibility")
        df2
      }) %>% 
      setNames(macro_names)
    }) %>% 
    setNames(feed_names)
}

sum_feeds <- function(feed_params) {
  map(feed_params, function(ls) {
    map(ls, function(macro_df) {
      macro_df %>% 
        group_by(feed) %>% 
        reframe(
          p = sum(proportion),
          m = sum(proportion * macro)/sum(proportion),
          d = sum(proportion) * sum(proportion * digestibility * macro)/sum(proportion * macro)
        ) %>% 
        rename(proportion = p, macro = m, digestibility = d)
    })
  })
}

# The names available in the production data are:
# "weight"
# "dw"
# "T_response"
# "rel_feeding"
# "food_prov"
# "ing_act"
# "anab"
# "catab"
# "total_excr"
# "metab"
# "weight_scaled"
# "dw_scaled"
# "ing_act_scaled"
# "total_excr_scaled"
# "food_prov_scaled"
tidy_stat <- function(prod_data, stat_name) {
  imap_dfr(prod_data, function(year_data, year_name) {
    tibble(
      year = as.integer(year_name),
      day  = year_data$days,
      mean = year_data$stats[[stat_name]][, 1],
      sd   = year_data$stats[[stat_name]][, 2]
    ) %>% 
      mutate(prod_day = day - min(day) + 1)
  })
}

get_metabolism <- function(water_temp, species_params, feed_params, rep_size) {
  # Anabolic portion
  rel_feeding <- feeding_rate(water_temp, species_params)
  ing_pot     <- species_params[['meanImax']] * (rep_size^species_params['m']) * rel_feeding
  overF       <- (1 + rnorm(length(water_temp), species_params['overFmean'], species_params['overFdelta']))

  food_prov   <- food_prov_rate(
    species_params = species_params,
    water_temp     = water_temp,
    ing_pot        = ing_pot/species_params['eff'],
    ing_pot_min    = species_params[['meanImax']] * (rep_size^species_params['m']) * feeding_rate(species_params['Taa'], species_params),
    overF          = overF
  )
  food_enc <- species_params['eff'] * food_prov
  ing_act  <- min(food_enc, ing_pot)
  
  app_carbs    <- apportion_feed(
    food_prov, ing_act,
    feed_params[['carb']]$proportion,
    feed_params[['carb']]$macro,
    feed_params[['carb']]$digestibility
  )
  app_lipids   <- apportion_feed(
    food_prov, ing_act,
    feed_params[['lipid']]$proportion,
    feed_params[['lipid']]$macro,
    feed_params[['lipid']]$digestibility
  )
  app_proteins <- apportion_feed(
    food_prov, ing_act,
    feed_params[['protein']]$proportion,
    feed_params[['protein']]$macro,
    feed_params[['protein']]$digestibility
  )
  
  # Catabolic portion
  T_response <- exp(species_params['pk'] * water_temp)
  E_assim <- 
    app_carbs['assimilated']    * species_params['epscarb'] +
    app_lipids['assimilated']   * species_params['epslip']  +
    app_proteins['assimilated'] * species_params['epsprot']
  anab       <- E_assim * (1 - species_params['alpha'])
  catab      <- species_params['epsO2'] * species_params['k0'] * T_response * (rep_size^species_params['n']) * species_params['omega']

  anab - catab
}

# get_metabolism() is scalar (uses if()/min()), so it is evaluated once per unique temperature (rounded to `digits`) and the results are looked up for every cell/day, rather than calling it per cell. The overfeeding draw in food_prov_rate() is made deterministic for this application by setting overFdelta = 0, so rnorm() returns overFmean exactly.
get_metabolism_r <- function(temp_stack, species_params, feed_params, digits = 2) {
  species_params["overFdelta"] <- 0

  temp_vec <- as.vector(terra::values(temp_stack))
  ok       <- is.finite(temp_vec)

  temp_round  <- round(temp_vec[ok], digits)
  temp_unique <- sort(unique(temp_round))
  mr_unique   <- vapply(
    temp_unique,
    function(tt) unname(get_metabolism(
      water_temp     = tt,
      species_params = species_params,
      feed_params    = feed_params,
      rep_size       = species_params[["CS"]]
    )),
    numeric(1)
  )

  full     <- rep(NA_real_, length(temp_vec))
  full[ok] <- mr_unique[match(temp_round, temp_unique)]

  r <- terra::setValues(temp_stack, matrix(full, nrow = terra::ncell(temp_stack), ncol = terra::nlyr(temp_stack)))
  names(r) <- names(temp_stack)
  r
}
