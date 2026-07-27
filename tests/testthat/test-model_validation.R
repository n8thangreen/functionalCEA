test_that("Model validation and cross-validation functions run cleanly", {
  dat1 <- sim_data_1d(n_obs = 50, seed = 12)
  val1 <- validate_fcea_1d(dat1, nbasis_range = 4:6, k_fold = 3)
  expect_true(nrow(val1) == 3)
  expect_true(!is.null(attr(val1, "best_nbasis")))
  
  dat2 <- sim_data_2d(n_obs = 80, seed = 12)
  val2 <- validate_fcea_2d(dat2, k_range = 3:5, k_fold = 3)
  expect_true(nrow(val2) == 3)
  expect_true(!is.null(attr(val2, "best_k")))
})
