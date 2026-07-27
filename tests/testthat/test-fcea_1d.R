test_that("1D simulation and FDA fitting work correctly", {
  dat <- sim_data_1d(n_obs = 60, seed = 42)
  expect_equal(nrow(dat), 60)
  expect_true(all(c("intervention_level", "observed_effect", "observed_cost") %in% colnames(dat)))
  
  fit <- fit_fcea_1d(dat, wtp = 5, nbasis = 6, n_boot = 20)
  expect_s3_class(fit, "fcea_1d")
  expect_true(!is.null(fit$eval_grid$nmb))
  expect_true(!is.null(fit$eval_grid$nmb_lower))
  expect_true(!is.null(fit$eval_grid$instant_icer))
  
  p1 <- plot_fcea_1d(fit, type = "ce_plane")
  p2 <- plot_fcea_1d(fit, type = "nmb")
  p3 <- plot_fcea_1d(fit, type = "derivatives")
  p4 <- plot_fcea_1d(fit, type = "icer")
  
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
  expect_s3_class(p3, "ggplot")
  expect_s3_class(p4, "ggplot")
})
