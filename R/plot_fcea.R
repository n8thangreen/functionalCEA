#' Plot 1D Functional Cost-Effectiveness Model
#'
#' Custom visualization options for 1D FCEA objects.
#'
#' @param x An object of class `fcea_1d`.
#' @param type Type of visualization: "ce_plane" (Cost-Effectiveness plane), "nmb" (Net Monetary Benefit curve),
#' "derivatives" (rate of change curves), or "icer" (instantaneous ICER curve). Default is "ce_plane".
#' @param show_ci Logical. If TRUE and bootstrap CIs are available, displays confidence ribbons. Default TRUE.
#' @param ... Additional arguments.
#' @return A `ggplot2` object.
#' @export
plot_fcea_1d <- function(x, type = c("ce_plane", "nmb", "derivatives", "icer"), show_ci = TRUE, ...) {
  type <- match.arg(type)
  df <- x$eval_grid
  raw <- x$raw_data
  
  if (type == "ce_plane") {
    p <- ggplot2::ggplot() +
      ggplot2::geom_point(data = raw, ggplot2::aes(x = .data[[x$effect_col]], y = .data[[x$cost_col]]),
                          color = "grey60", alpha = 0.6) +
      ggplot2::geom_path(data = df, ggplot2::aes(x = fit_effect, y = fit_cost),
                         color = "black", linewidth = 1.2) +
      ggplot2::geom_abline(intercept = 0, slope = x$wtp, linetype = "dashed", color = "red") +
      ggplot2::labs(
        title = "Continuous Cost-Effectiveness Plane (FDA Model)",
        subtitle = paste0("Red dashed line = WTP slope (lambda = ", x$wtp, ")"),
        x = "Incremental Effectiveness (Delta e)",
        y = "Incremental Cost (Delta c)"
      ) +
      ggplot2::theme_minimal()
    
    return(p)
  }
  
  if (type == "nmb") {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = intervention, y = nmb))
    
    if (show_ci && "nmb_lower" %in% colnames(df)) {
      p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = nmb_lower, ymax = nmb_upper),
                                    fill = "steelblue", alpha = 0.25)
    }
    
    opt_idx <- which.max(df$nmb)
    opt_val <- df$intervention[opt_idx]
    
    p <- p +
      ggplot2::geom_line(color = "steelblue", linewidth = 1.2) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "darkred") +
      ggplot2::geom_point(data = df[opt_idx, ], ggplot2::aes(x = intervention, y = nmb),
                          color = "forestgreen", size = 3.5) +
      ggplot2::labs(
        title = "Continuous Net Monetary Benefit (NMB) Curve",
        subtitle = paste0("Optimal Intervention Level = ", round(opt_val, 2), " (Green dot)"),
        x = "Intervention Level",
        y = "Net Monetary Benefit (NMB)"
      ) +
      ggplot2::theme_minimal()
    
    return(p)
  }
  
  if (type == "derivatives") {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = intervention)) +
      ggplot2::geom_line(ggplot2::aes(y = cost_deriv, color = "Cost Derivative (dC/dx)"), linewidth = 1) +
      ggplot2::geom_line(ggplot2::aes(y = effect_deriv, color = "Effect Derivative (dE/dx)"), linewidth = 1) +
      ggplot2::scale_color_manual(values = c("Cost Derivative (dC/dx)" = "firebrick", "Effect Derivative (dE/dx)" = "navy")) +
      ggplot2::labs(
        title = "1D FDA Derivatives (Rate of Change)",
        subtitle = "Identifies regions of high marginal cost and benefit sensitivity",
        x = "Intervention Level",
        y = "Derivative Value",
        color = "Derivative"
      ) +
      ggplot2::theme_minimal()
    
    return(p)
  }
  
  if (type == "icer") {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = intervention, y = instant_icer)) +
      ggplot2::geom_line(color = "purple4", linewidth = 1.1) +
      ggplot2::geom_hline(yintercept = x$wtp, linetype = "dashed", color = "red") +
      ggplot2::labs(
        title = "Instantaneous ICER Curve: d(Cost) / d(Effect)",
        subtitle = paste0("Red line = Willingness to Pay threshold (WTP = ", x$wtp, ")"),
        x = "Intervention Level",
        y = "Instantaneous ICER"
      ) +
      ggplot2::theme_minimal()
    
    return(p)
  }
}

#' Plot 2D Continuous Functional Cost-Effectiveness Model
#'
#' Custom visualizer for 2D FCEA objects.
#'
#' @param x An object of class `fcea_2d`.
#' @param type Visualization type: "nmb_heatmap" (NMB surface & decision boundary),
#' "gradient_field" (sensitivity vector field), or "prob_ce" (probability of cost-effectiveness heatmap). Default "nmb_heatmap".
#' @param show_boundary Logical. Displays decision boundary line (NMB = 0). Default TRUE.
#' @param ... Additional arguments.
#' @return A `ggplot2` object.
#' @export
plot_fcea_2d <- function(x, type = c("nmb_heatmap", "gradient_field", "prob_ce"), show_boundary = TRUE, ...) {
  type <- match.arg(type)
  df <- x$grid_data
  opt <- x$opt_strategy
  
  if (type == "nmb_heatmap") {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x$x_col]], y = .data[[x$y_col]])) +
      ggplot2::geom_tile(ggplot2::aes(fill = nmb)) +
      viridis::scale_fill_viridis(option = "magma", name = "Net Monetary\nBenefit (NMB)")
    
    if (show_boundary && min(df$nmb, na.rm = TRUE) < 0 && max(df$nmb, na.rm = TRUE) > 0) {
      p <- p + ggplot2::geom_contour(ggplot2::aes(z = nmb), breaks = 0, color = "white", linewidth = 1.2)
    }
    
    p <- p +
      ggplot2::geom_point(data = data.frame(x = opt$x, y = opt$y),
                          ggplot2::aes(x = x, y = y), color = "green", size = 4, shape = 18) +
      ggplot2::labs(
        title = paste0("2D Strategy Space: ", x$x_col, " vs ", x$y_col),
        subtitle = "White line = Decision Boundary (NMB = 0). Green diamond = Optimal Strategy.",
        x = x$x_col,
        y = x$y_col
      ) +
      ggplot2::theme_minimal() +
      ggplot2::coord_cartesian(expand = FALSE)
    
    return(p)
  }
  
  if (type == "gradient_field") {
    # Thin out grid for clean vector field visualization
    sub_df <- df[seq(1, nrow(df), length.out = 400), ]
    
    p <- ggplot2::ggplot(sub_df, ggplot2::aes(x = .data[[x$x_col]], y = .data[[x$y_col]])) +
      ggplot2::geom_tile(ggplot2::aes(fill = grad_magnitude)) +
      viridis::scale_fill_viridis(option = "viridis", name = "Gradient\nMagnitude |dNMB|") +
      ggplot2::geom_segment(ggplot2::aes(
        xend = .data[[x$x_col]] + (grad_x / (grad_magnitude + 1e-6)) * 2,
        yend = .data[[x$y_col]] + (grad_y / (grad_magnitude + 1e-6)) * 1
      ), arrow = ggplot2::arrow(length = ggplot2::unit(0.1, "cm")), color = "white", alpha = 0.6) +
      ggplot2::labs(
        title = "2D NMB Sensitivity Gradient Field (\u2707 NMB)",
        subtitle = "Arrows point in direction of maximal NMB increase; tile color = steepness",
        x = x$x_col,
        y = x$y_col
      ) +
      ggplot2::theme_minimal() +
      ggplot2::coord_cartesian(expand = FALSE)
    
    return(p)
  }
  
  if (type == "prob_ce") {
    if (!"prob_ce" %in% colnames(df)) {
      stop("Posterior uncertainty not computed in 2D object. Fit model with n_boot > 0.")
    }
    
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x$x_col]], y = .data[[x$y_col]])) +
      ggplot2::geom_tile(ggplot2::aes(fill = prob_ce)) +
      viridis::scale_fill_viridis(option = "plasma", name = "Prob(CE)", limits = c(0, 1)) +
      ggplot2::geom_contour(ggplot2::aes(z = prob_ce), breaks = 0.5, color = "white", linetype = "dashed", linewidth = 1) +
      ggplot2::labs(
        title = "Probability of Cost-Effectiveness Surface: P(NMB > 0)",
        subtitle = "White dashed contour indicates 50% probability boundary",
        x = x$x_col,
        y = x$y_col
      ) +
      ggplot2::theme_minimal() +
      ggplot2::coord_cartesian(expand = FALSE)
    
    return(p)
  }
}
