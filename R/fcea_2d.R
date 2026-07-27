#' Fit 2D Continuous Functional Cost-Effectiveness Model
#'
#' Fits 2D continuous cost and effectiveness surfaces using tensor product splines (`mgcv::gam`).
#' Computes Net Monetary Benefit (NMB) surface, decision boundary (NMB = 0), optimal strategy point,
#' 2D gradient fields (sensitivity analysis), and uncertainty quantification.
#'
#' @param data Data frame with 2D continuous strategy variables and outcome columns.
#' @param x_col First continuous strategy variable (e.g., "dose"). Default is "dose".
#' @param y_col Second continuous strategy variable (e.g., "time"). Default is "time".
#' @param effect_col Effectiveness column name. Default is "obs_effect".
#' @param cost_col Cost column name. Default is "obs_cost".
#' @param wtp Willingness to Pay threshold (lambda). Default is 150.
#' @param k Number of basis functions for tensor product splines (`te`). Default is 5.
#' @param grid_res Grid resolution per dimension (grid size will be `grid_res x grid_res`). Default is 100.
#' @param n_boot Number of posterior/bootstrap samples for uncertainty quantification. Default is 100.
#' @param ci_level Confidence level. Default is 0.95.
#' @return An object of class `fcea_2d` containing raw data, GAM model fits, prediction grid, optimal strategy, gradients, decision boundary, and uncertainty bounds.
#' @export
#' @examples
#' dat <- sim_data_2d(n_obs = 300)
#' fit <- fit_fcea_2d(dat, wtp = 150, n_boot = 30)
#' print(fit)
fit_fcea_2d <- function(data, x_col = "dose", y_col = "time",
                        effect_col = "obs_effect", cost_col = "obs_cost",
                        wtp = 150, k = 5, grid_res = 100, n_boot = 100, ci_level = 0.95) {
  
  if (!x_col %in% colnames(data)) stop("x_col not found in data.")
  if (!y_col %in% colnames(data)) stop("y_col not found in data.")
  if (!effect_col %in% colnames(data)) stop("effect_col not found in data.")
  if (!cost_col %in% colnames(data)) stop("cost_col not found in data.")
  
  # Fit GAM models with Tensor Product Splines
  formula_eff  <- stats::as.formula(paste0(effect_col, " ~ te(", x_col, ", ", y_col, ", k = ", k, ")"))
  formula_cost <- stats::as.formula(paste0(cost_col,   " ~ te(", x_col, ", ", y_col, ", k = ", k, ")"))
  
  gam_effect <- mgcv::gam(formula_eff,  data = data)
  gam_cost   <- mgcv::gam(formula_cost, data = data)
  
  # Evaluation Grid
  x_seq <- seq(min(data[[x_col]]), max(data[[x_col]]), length.out = grid_res)
  y_seq <- seq(min(data[[y_col]]), max(data[[y_col]]), length.out = grid_res)
  grid_data <- expand.grid(x_val = x_seq, y_val = y_seq)
  colnames(grid_data) <- c(x_col, y_col)
  
  # Predictions
  grid_data$pred_effect <- as.vector(mgcv::predict.gam(gam_effect, newdata = grid_data))
  grid_data$pred_cost   <- as.vector(mgcv::predict.gam(gam_cost,   newdata = grid_data))
  grid_data$nmb         <- (wtp * grid_data$pred_effect) - grid_data$pred_cost
  
  # Identify Optimal Strategy Point
  opt_idx <- which.max(grid_data$nmb)
  opt_strategy <- list(
    x = grid_data[[x_col]][opt_idx],
    y = grid_data[[y_col]][opt_idx],
    max_nmb = grid_data$nmb[opt_idx],
    pred_effect = grid_data$pred_effect[opt_idx],
    pred_cost = grid_data$pred_cost[opt_idx]
  )
  
  # Calculate 2D Gradient (Sensitivity) d(NMB)/dx and d(NMB)/dy via finite differences
  dx <- (max(x_seq) - min(x_seq)) / grid_res
  dy <- (max(y_seq) - min(y_seq)) / grid_res
  
  grid_mat_nmb <- matrix(grid_data$nmb, nrow = grid_res, ncol = grid_res)
  
  grad_x <- matrix(0, nrow = grid_res, ncol = grid_res)
  grad_y <- matrix(0, nrow = grid_res, ncol = grid_res)
  
  # Central differences for internal grid, forward/backward at edges
  for (i in 1:grid_res) {
    for (j in 1:grid_res) {
      # dNMB / dx
      if (i == 1) {
        grad_x[i, j] <- (grid_mat_nmb[i + 1, j] - grid_mat_nmb[i, j]) / dx
      } else if (i == grid_res) {
        grad_x[i, j] <- (grid_mat_nmb[i, j] - grid_mat_nmb[i - 1, j]) / dx
      } else {
        grad_x[i, j] <- (grid_mat_nmb[i + 1, j] - grid_mat_nmb[i - 1, j]) / (2 * dx)
      }
      
      # dNMB / dy
      if (j == 1) {
        grad_y[i, j] <- (grid_mat_nmb[i, j + 1] - grid_mat_nmb[i, j]) / dy
      } else if (j == grid_res) {
        grad_y[i, j] <- (grid_mat_nmb[i, j] - grid_mat_nmb[i, j - 1]) / dy
      } else {
        grad_y[i, j] <- (grid_mat_nmb[i, j + 1] - grid_mat_nmb[i, j - 1]) / (2 * dy)
      }
    }
  }
  
  grid_data$grad_x <- as.vector(grad_x)
  grid_data$grad_y <- as.vector(grad_y)
  grid_data$grad_magnitude <- sqrt(grid_data$grad_x^2 + grid_data$grad_y^2)
  
  # Uncertainty Quantification via GAM Posterior Simulation
  if (n_boot > 0) {
    alpha <- (1 - ci_level) / 2
    
    # Bayesian posterior simulation using GAM coefficients & covariance matrix
    beta_eff <- mgcv::rmvn(n_boot, stats::coef(gam_effect), stats::vcov(gam_effect, unconditional = TRUE))
    beta_cost <- mgcv::rmvn(n_boot, stats::coef(gam_cost), stats::vcov(gam_cost, unconditional = TRUE))
    
    X_mat_eff <- mgcv::predict.gam(gam_effect, newdata = grid_data, type = "lpmatrix")
    X_mat_cost <- mgcv::predict.gam(gam_cost, newdata = grid_data, type = "lpmatrix")
    
    sim_eff  <- X_mat_eff %*% t(beta_eff)
    sim_cost <- X_mat_cost %*% t(beta_cost)
    sim_nmb  <- (wtp * sim_eff) - sim_cost
    
    grid_data$nmb_lower <- apply(sim_nmb, 1, stats::quantile, probs = alpha)
    grid_data$nmb_upper <- apply(sim_nmb, 1, stats::quantile, probs = 1 - alpha)
    grid_data$nmb_sd    <- apply(sim_nmb, 1, stats::sd)
    
    # Probability of being Cost-Effective (NMB > 0)
    grid_data$prob_ce   <- apply(sim_nmb > 0, 1, mean)
  }
  
  res <- list(
    raw_data = data,
    x_col = x_col,
    y_col = y_col,
    effect_col = effect_col,
    cost_col = cost_col,
    wtp = wtp,
    gam_effect = gam_effect,
    gam_cost = gam_cost,
    grid_data = grid_data,
    opt_strategy = opt_strategy,
    n_boot = n_boot,
    ci_level = ci_level
  )
  
  class(res) <- "fcea_2d"
  return(res)
}

#' Print method for fcea_2d objects
#' @param x An fcea_2d object.
#' @param ... Additional arguments.
#' @export
print.fcea_2d <- function(x, ...) {
  cat("=== 2D Continuous Functional Cost-Effectiveness Model ===\n")
  cat("Willingness to Pay (WTP):", x$wtp, "\n")
  cat("Strategy Dimensions:", x$x_col, "x", x$y_col, "\n")
  cat("Optimal Strategy Coordinates:\n")
  cat("  ", x$x_col, ":", round(x$opt_strategy$x, 2), "\n")
  cat("  ", x$y_col, ":", round(x$opt_strategy$y, 2), "\n")
  cat("  Max NMB:", round(x$opt_strategy$max_nmb, 2), "\n")
  cat("  Predicted Effect:", round(x$opt_strategy$pred_effect, 2), "\n")
  cat("  Predicted Cost:", round(x$opt_strategy$pred_cost, 2), "\n")
  invisible(x)
}
