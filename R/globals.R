# Quiet R CMD check notes regarding ggplot2 aes variables
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    ".data", "fit_effect", "fit_cost", "intervention", "nmb", "nmb_lower", "nmb_upper",
    "cost_deriv", "effect_deriv", "instant_icer", "y", "grad_magnitude",
    "grad_x", "grad_y", "prob_ce"
  ))
}
