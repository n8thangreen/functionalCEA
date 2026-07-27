#' Fit 1D Functional Cost-Effectiveness Analysis Model
#'
#' Fits functional data objects for continuous cost and effectiveness using B-splines.
#' Evaluates derivatives, instantaneous Incremental Cost-Effectiveness Ratio (ICER),
#' Net Monetary Benefit (NMB), and non-parametric bootstrap confidence intervals.
#'
#' @param data A data.frame containing the continuous intervention and outcome measurements.
#' @param x_col Name of the continuous intervention variable column. Default is "intervention_level".
#' @param effect_col Name of the observed effectiveness column. Default is "observed_effect".
#' @param cost_col Name of the observed cost column. Default is "observed_cost".
#' @param wtp Willingness-To-Pay threshold (lambda). Default is 5.
#' @param nbasis Number of B-spline basis functions. Default is 8.
#' @param norder Order of B-spline basis (degree + 1). Default is 4 (cubic splines).
#' @param grid_res Number of points in evaluation grid across intervention domain. Default is 200.
#' @param n_boot Number of bootstrap iterations for uncertainty quantification. Default is 200 (set 0 to disable).
#' @param ci_level Confidence level for bootstrap intervals. Default is 0.95.
#' @return An object of class `fcea_1d` containing raw data, fitted B-spline models, evaluation grid, derivatives, NMB, and confidence intervals.
#' @export
#' @examples
#' dat <- sim_data_1d(n_obs = 100)
#' fit <- fit_fcea_1d(dat, wtp = 5, n_boot = 50)
#' print(fit)
fit_fcea_1d <- function(data, x_col = "intervention_level", effect_col = "observed_effect",
                        cost_col = "observed_cost", wtp = 5, nbasis = 8, norder = 4,
                        grid_res = 200, n_boot = 200, ci_level = 0.95) {
  
  if (!x_col %in% colnames(data)) stop("x_col not found in data.")
  if (!effect_col %in% colnames(data)) stop("effect_col not found in data.")
  if (!cost_col %in% colnames(data)) stop("cost_col not found in data.")
  
  # Ensure sorted data
  ord <- order(data[[x_col]])
  data <- data[ord, ]
  
  x <- data[[x_col]]
  y_effect <- data[[effect_col]]
  y_cost   <- data[[cost_col]]
  
  rangeval <- c(min(x), max(x))
  basis_obj <- fda::create.bspline.basis(rangeval = rangeval, nbasis = nbasis, norder = norder)
  
  # Fit main smooth FDA objects
  cost_fd_obj   <- fda::smooth.basis(x, y_cost, basis_obj)$fd
  effect_fd_obj <- fda::smooth.basis(x, y_effect, basis_obj)$fd
  
  eval_points <- seq(rangeval[1], rangeval[2], length.out = grid_res)
  
  fitted_cost   <- as.vector(fda::eval.fd(eval_points, cost_fd_obj))
  fitted_effect <- as.vector(fda::eval.fd(eval_points, effect_fd_obj))
  
  cost_deriv   <- as.vector(fda::eval.fd(eval_points, cost_fd_obj, Lfdobj = 1))
  effect_deriv <- as.vector(fda::eval.fd(eval_points, effect_fd_obj, Lfdobj = 1))
  
  # Instantaneous ICER: d(Cost)/d(Effect) = (dC/dx) / (dE/dx)
  # Avoid division by zero
  instant_icer <- ifelse(abs(effect_deriv) < 1e-8, NA, cost_deriv / effect_deriv)
  
  # Continuous Net Monetary Benefit
  nmb_curve <- (wtp * fitted_effect) - fitted_cost
  
  grid_df <- data.frame(
    intervention = eval_points,
    fit_cost = fitted_cost,
    fit_effect = fitted_effect,
    cost_deriv = cost_deriv,
    effect_deriv = effect_deriv,
    instant_icer = instant_icer,
    nmb = nmb_curve
  )
  
  # Bootstrap Uncertainty Quantification
  ci_results <- NULL
  if (n_boot > 0) {
    n_obs <- nrow(data)
    boot_cost_mat   <- matrix(NA, nrow = grid_res, ncol = n_boot)
    boot_effect_mat <- matrix(NA, nrow = grid_res, ncol = n_boot)
    boot_nmb_mat    <- matrix(NA, nrow = grid_res, ncol = n_boot)
    boot_icer_mat   <- matrix(NA, nrow = grid_res, ncol = n_boot)
    
    alpha <- (1 - ci_level) / 2
    
    for (b in seq_len(n_boot)) {
      idx <- sample.int(n_obs, replace = TRUE)
      boot_data <- data[idx, ]
      boot_ord <- order(boot_data[[x_col]])
      boot_data <- boot_data[boot_ord, ]
      
      bx <- boot_data[[x_col]]
      by_eff <- boot_data[[effect_col]]
      by_cost <- boot_data[[cost_col]]
      
      tryCatch({
        b_c_fd <- fda::smooth.basis(bx, by_cost, basis_obj)$fd
        b_e_fd <- fda::smooth.basis(bx, by_eff, basis_obj)$fd
        
        b_c_eval <- as.vector(fda::eval.fd(eval_points, b_c_fd))
        b_e_eval <- as.vector(fda::eval.fd(eval_points, b_e_fd))
        
        b_c_deriv <- as.vector(fda::eval.fd(eval_points, b_c_fd, Lfdobj = 1))
        b_e_deriv <- as.vector(fda::eval.fd(eval_points, b_e_fd, Lfdobj = 1))
        
        boot_cost_mat[, b]   <- b_c_eval
        boot_effect_mat[, b] <- b_e_eval
        boot_nmb_mat[, b]    <- (wtp * b_e_eval) - b_c_eval
        boot_icer_mat[, b]   <- ifelse(abs(b_e_deriv) < 1e-8, NA, b_c_deriv / b_e_deriv)
      }, error = function(e) NULL)
    }
    
    grid_df$cost_lower   <- apply(boot_cost_mat, 1, stats::quantile, probs = alpha, na.rm = TRUE)
    grid_df$cost_upper   <- apply(boot_cost_mat, 1, stats::quantile, probs = 1 - alpha, na.rm = TRUE)
    grid_df$effect_lower <- apply(boot_effect_mat, 1, stats::quantile, probs = alpha, na.rm = TRUE)
    grid_df$effect_upper <- apply(boot_effect_mat, 1, stats::quantile, probs = 1 - alpha, na.rm = TRUE)
    grid_df$nmb_lower    <- apply(boot_nmb_mat, 1, stats::quantile, probs = alpha, na.rm = TRUE)
    grid_df$nmb_upper    <- apply(boot_nmb_mat, 1, stats::quantile, probs = 1 - alpha, na.rm = TRUE)
    grid_df$icer_lower   <- apply(boot_icer_mat, 1, stats::quantile, probs = alpha, na.rm = TRUE)
    grid_df$icer_upper   <- apply(boot_icer_mat, 1, stats::quantile, probs = 1 - alpha, na.rm = TRUE)
  }
  
  res <- list(
    raw_data = data,
    x_col = x_col,
    effect_col = effect_col,
    cost_col = cost_col,
    wtp = wtp,
    basis_obj = basis_obj,
    cost_fd_obj = cost_fd_obj,
    effect_fd_obj = effect_fd_obj,
    eval_grid = grid_df,
    n_boot = n_boot,
    ci_level = ci_level
  )
  
  class(res) <- "fcea_1d"
  return(res)
}

#' Print method for fcea_1d objects
#' @param x An fcea_1d object.
#' @param ... Additional arguments.
#' @export
print.fcea_1d <- function(x, ...) {
  cat("=== 1D Functional Cost-Effectiveness Model ===\n")
  cat("Willingness to Pay (WTP):", x$wtp, "\n")
  cat("Intervention Domain:", range(x$eval_grid$intervention), "\n")
  cat("Max NMB:", max(x$eval_grid$nmb, na.rm = TRUE), "at intervention level:",
      x$eval_grid$intervention[which.max(x$eval_grid$nmb)], "\n")
  if (x$n_boot > 0) {
    cat("Bootstrap Iterations:", x$n_boot, "(CI level:", x$ci_level, ")\n")
  }
  invisible(x)
}
