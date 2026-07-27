#' Simulate 1D Continuous Trial Data
#'
#' Generates synthetic trial data for a 1D continuous intervention (e.g., dosage).
#'
#' @param n_obs Number of simulated trial observations. Default is 100.
#' @param min_level Minimum intervention level. Default is 0.
#' @param max_level Maximum intervention level. Default is 10.
#' @param cost_sd Standard deviation of Gaussian noise for cost. Default is 1.5.
#' @param effect_sd Standard deviation of Gaussian noise for effectiveness. Default is 0.3.
#' @param seed Optional random seed for reproducibility. Default is 123.
#' @return A data.frame containing `intervention_level`, `observed_effect`, and `observed_cost`.
#' @export
#' @examples
#' data <- sim_data_1d(n_obs = 100)
#' head(data)
sim_data_1d <- function(n_obs = 100, min_level = 0, max_level = 10,
                        cost_sd = 1.5, effect_sd = 0.3, seed = 123) {
  if (!is.null(seed)) set.seed(seed)
  
  intervention_level <- sort(stats::runif(n_obs, min_level, max_level))
  
  # Underlying true non-linear functions
  true_effect <- 2 * log(intervention_level + 1)
  true_cost   <- 0.5 * (intervention_level^1.5)
  
  observed_effect <- true_effect + stats::rnorm(n_obs, sd = effect_sd)
  observed_cost   <- true_cost + stats::rnorm(n_obs, sd = cost_sd)
  
  data.frame(
    intervention_level = intervention_level,
    observed_effect = observed_effect,
    observed_cost = observed_cost,
    true_effect = true_effect,
    true_cost = true_cost
  )
}

#' Simulate 2D Continuous Trial Data
#'
#' Generates synthetic trial data for a 2D continuous strategy space (e.g., Dose x Time).
#'
#' @param n_obs Number of simulated trial observations. Default is 300.
#' @param dose_range Range of dose values (min, max). Default c(0, 100).
#' @param time_range Range of treatment duration values (min, max). Default c(0, 52).
#' @param cost_sd Noise SD for cost. Default is 10.
#' @param effect_sd Noise SD for effectiveness. Default is 0.5.
#' @param seed Optional random seed. Default is 101.
#' @return A data.frame with `dose`, `time`, `obs_effect`, and `obs_cost`.
#' @export
#' @examples
#' data <- sim_data_2d(n_obs = 300)
#' head(data)
sim_data_2d <- function(n_obs = 300, dose_range = c(0, 100), time_range = c(0, 52),
                        cost_sd = 10, effect_sd = 0.5, seed = 101) {
  if (!is.null(seed)) set.seed(seed)
  
  dose <- stats::runif(n_obs, dose_range[1], dose_range[2])
  time <- stats::runif(n_obs, time_range[1], time_range[2])
  
  # Diminishing effectiveness saturation curve
  true_effect <- 5 * (1 - exp(-0.02 * dose)) * (1 - exp(-0.05 * time))
  
  # Cost increases with time and quadratically with dose
  true_cost   <- (2 * time) + (0.05 * (dose^2)) + (0.1 * time * dose)
  
  obs_effect <- true_effect + stats::rnorm(n_obs, sd = effect_sd)
  obs_cost   <- true_cost + stats::rnorm(n_obs, sd = cost_sd)
  
  data.frame(
    dose = dose,
    time = time,
    obs_effect = obs_effect,
    obs_cost = obs_cost,
    true_effect = true_effect,
    true_cost = true_cost
  )
}
