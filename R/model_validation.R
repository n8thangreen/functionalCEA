#' Validate 1D FCEA Basis Selection via Cross-Validation
#'
#' Performs k-fold cross-validation across a candidate vector of `nbasis` values for 1D B-splines.
#' Computes out-of-sample RMSE for cost and effect models to select optimal basis flexibility.
#'
#' @param data Data frame containing intervention and outcome data.
#' @param x_col Intervention column name. Default "intervention_level".
#' @param effect_col Effectiveness column name. Default "observed_effect".
#' @param cost_col Cost column name. Default "observed_cost".
#' @param nbasis_range Vector of basis sizes to evaluate. Default 4:12.
#' @param norder Order of B-splines. Default 4.
#' @param k_fold Number of cross-validation folds. Default 5.
#' @param seed Optional random seed. Default 123.
#' @return A data.frame with CV RMSE metrics for each nbasis candidate.
#' @export
validate_fcea_1d <- function(data, x_col = "intervention_level", effect_col = "observed_effect",
                             cost_col = "observed_cost", nbasis_range = 4:12, norder = 4,
                             k_fold = 5, seed = 123) {
  if (!is.null(seed)) set.seed(seed)
  n_obs <- nrow(data)
  folds <- sample(rep(1:k_fold, length.out = n_obs))
  
  results <- list()
  
  for (nb in nbasis_range) {
    eff_rmse_vec  <- numeric(k_fold)
    cost_rmse_vec <- numeric(k_fold)
    
    for (f in 1:k_fold) {
      train_df <- data[folds != f, ]
      test_df  <- data[folds == f, ]
      
      rangeval <- c(min(data[[x_col]]), max(data[[x_col]]))
      basis_obj <- fda::create.bspline.basis(rangeval = rangeval, nbasis = nb, norder = norder)
      
      # Train
      eff_fd  <- fda::smooth.basis(train_df[[x_col]], train_df[[effect_col]], basis_obj)$fd
      cost_fd <- fda::smooth.basis(train_df[[x_col]], train_df[[cost_col]], basis_obj)$fd
      
      # Predict on test
      pred_eff  <- as.vector(fda::eval.fd(test_df[[x_col]], eff_fd))
      pred_cost <- as.vector(fda::eval.fd(test_df[[x_col]], cost_fd))
      
      eff_rmse_vec[f]  <- sqrt(mean((test_df[[effect_col]] - pred_eff)^2))
      cost_rmse_vec[f] <- sqrt(mean((test_df[[cost_col]] - pred_cost)^2))
    }
    
    results[[length(results) + 1]] <- data.frame(
      nbasis = nb,
      effect_rmse_mean = mean(eff_rmse_vec),
      cost_rmse_mean = mean(cost_rmse_vec),
      total_rmse = mean(eff_rmse_vec) + mean(cost_rmse_vec)
    )
  }
  
  res_df <- do.call(rbind, results)
  best_nbasis <- res_df$nbasis[which.min(res_df$total_rmse)]
  attr(res_df, "best_nbasis") <- best_nbasis
  return(res_df)
}

#' Validate 2D FCEA Basis Selection via GCV / AIC & Cross-Validation
#'
#' Evaluates candidate spline dimension parameters `k` for 2D tensor product splines (`mgcv::gam`).
#' Returns AIC, GCV, and k-fold cross-validation scores.
#'
#' @param data Data frame with 2D strategy variables.
#' @param x_col Strategy variable 1 name. Default "dose".
#' @param y_col Strategy variable 2 name. Default "time".
#' @param effect_col Effectiveness column name. Default "obs_effect".
#' @param cost_col Cost column name. Default "obs_cost".
#' @param k_range Vector of candidate basis sizes `k`. Default 3:9.
#' @param k_fold Folds for cross validation. Default 5.
#' @param seed Optional random seed. Default 101.
#' @return A data.frame with AIC, GCV, and CV RMSE scores across candidate basis sizes.
#' @export
validate_fcea_2d <- function(data, x_col = "dose", y_col = "time",
                             effect_col = "obs_effect", cost_col = "obs_cost",
                             k_range = 3:9, k_fold = 5, seed = 101) {
  if (!is.null(seed)) set.seed(seed)
  n_obs <- nrow(data)
  folds <- sample(rep(1:k_fold, length.out = n_obs))
  
  results <- list()
  
  for (kv in k_range) {
    form_eff  <- stats::as.formula(paste0(effect_col, " ~ te(", x_col, ", ", y_col, ", k = ", kv, ")"))
    form_cost <- stats::as.formula(paste0(cost_col,   " ~ te(", x_col, ", ", y_col, ", k = ", kv, ")"))
    
    # Full dataset GAM fit metrics
    full_eff  <- mgcv::gam(form_eff, data = data)
    full_cost <- mgcv::gam(form_cost, data = data)
    
    eff_aic <- stats::AIC(full_eff)
    cost_aic <- stats::AIC(full_cost)
    eff_gcv <- full_eff$gcv.ubre
    cost_gcv <- full_cost$gcv.ubre
    
    # Cross Validation
    eff_cv <- numeric(k_fold)
    cost_cv <- numeric(k_fold)
    
    for (f in 1:k_fold) {
      train_df <- data[folds != f, ]
      test_df  <- data[folds == f, ]
      
      fit_e <- mgcv::gam(form_eff, data = train_df)
      fit_c <- mgcv::gam(form_cost, data = train_df)
      
      p_e <- mgcv::predict.gam(fit_e, newdata = test_df)
      p_c <- mgcv::predict.gam(fit_c, newdata = test_df)
      
      eff_cv[f]  <- sqrt(mean((test_df[[effect_col]] - p_e)^2))
      cost_cv[f] <- sqrt(mean((test_df[[cost_col]] - p_c)^2))
    }
    
    results[[length(results) + 1]] <- data.frame(
      k = kv,
      eff_aic = eff_aic,
      cost_aic = cost_aic,
      total_aic = eff_aic + cost_aic,
      eff_gcv = eff_gcv,
      cost_gcv = cost_gcv,
      cv_rmse_eff = mean(eff_cv),
      cv_rmse_cost = mean(cost_cv),
      total_cv_rmse = mean(eff_cv) + mean(cost_cv)
    )
  }
  
  res_df <- do.call(rbind, results)
  attr(res_df, "best_k") <- res_df$k[which.min(res_df$total_cv_rmse)]
  return(res_df)
}
