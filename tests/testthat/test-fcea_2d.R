test_that("2D simulation, GAM tensor product fitting, and 2D gradients work", {
  dat <- sim_data_2d(n_obs = 100, seed = 42)
  expect_equal(nrow(dat), 100)
  
  fit <- fit_fcea_2d(dat, wtp = 100, k = 4, grid_res = 30, n_boot = 20)
  expect_s3_class(fit, "fcea_2d")
  expect_true(!is.null(fit$opt_strategy$x))
  expect_true(!is.null(fit$opt_strategy$y))
  expect_true("grad_x" %in% colnames(fit$grid_data))
  expect_true("prob_ce" %in% colnames(fit$grid_data))
  
  p1 <- plot_fcea_2d(fit, type = "nmb_heatmap")
  p2 <- plot_fcea_2d(fit, type = "gradient_field")
  p3 <- plot_fcea_2d(fit, type = "prob_ce")
  
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
  expect_s3_class(p3, "ggplot")
})
