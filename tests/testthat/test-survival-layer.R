testthat::test_that("the survival feature map is g(stage, Hbar) by default", {
  dat <- generate_dataset_fixed(60, "mean_moderate", seed = 11)
  stage <- dat$subjects$A_obs
  x <- silk_survival_features(dat$subjects, dat$visits, stage)
  testthat::expect_true("stage" %in% colnames(x))
  biomarkers <- grep("^current_B", colnames(x), value = TRUE)
  testthat::expect_true(length(biomarkers) >= 1L)
  testthat::expect_equal(nrow(x), nrow(dat$subjects))

  spec <- silk_data_spec(
    biomarker_cols = c("B1", "B2"),
    covariate_cols = c("X1", "X2"),
    survival_biomarkers = character(0)
  )
  x_none <- silk_survival_features(dat$subjects, dat$visits, stage, data_spec = spec)
  testthat::expect_identical(colnames(x_none), c("stage", "X1", "X2"))
})

testthat::test_that("fit_silk fits the residual-time Cox layer on g(stage, Hbar)", {
  dat <- generate_dataset_fixed(80, "mean_moderate", seed = 21)
  fit <- fit_silk(dat$subjects, dat$visits, shift_range = c(-6, 6), seed = 21)
  testthat::expect_identical(fit$survival_time_scale, "residual_time")
  testthat::expect_true("stage" %in% fit$survival_features)
  testthat::expect_true(any(grepl("^current_B", fit$survival_features)))
  testthat::expect_true(fit$fit$type %in% c("cox_residual", "km"))

  test <- generate_dataset_fixed(40, "mean_moderate", seed = 22)
  pred <- predict_silk(fit, test$subjects, test$visits, horizons = c(1, 2))
  testthat::expect_equal(nrow(pred), 40L * 2L)
  testthat::expect_true(all(is.finite(pred$risk_pred)))
  testthat::expect_true(all(pred$risk_pred > 0 & pred$risk_pred < 1))
})

testthat::test_that("the held-out profile search defaults to the full candidate grid", {
  testthat::expect_identical(silk_default_options()$PROFILE_SEARCH_RADIUS, Inf)

  dat <- generate_dataset_fixed(40, "mean_moderate", seed = 31)
  grid <- seq(-6, 6, by = 0.5)
  registration <- fit_silk_registration(
    dat$subjects, dat$visits, shift_grid = grid, seed = 31
  )
  test <- generate_dataset_fixed(15, "mean_moderate", seed = 32)
  old <- options(silk.PROFILE_SEARCH_RADIUS = Inf, silk.SHIFT_RIDGE = 0)
  on.exit(options(old), add = TRUE)
  prediction <- predict_silk_registration(registration, test$visits)
  loss <- SILK:::loss_grid_from_template(
    registration$final_template, test$visits, grid
  )
  # The selected grid minimizer must be the unmasked argmin over the whole grid.
  grid_argmin <- grid[apply(loss, 1L, which.min)]
  testthat::expect_equal(prediction$e_hat_grid, grid_argmin, tolerance = 1e-8)
})

testthat::test_that("residual Cox layer degrades to KM with no informative features", {
  set.seed(41)
  time <- rexp(50)
  status <- rbinom(50, 1, 0.6)
  fit <- fit_residual_cox(time, status, matrix(1, nrow = 50, ncol = 1))
  testthat::expect_identical(fit$type, "km")
  risk <- predict_residual_cox_risk(fit, matrix(1, nrow = 5, ncol = 1), c(0.5, 1))
  testthat::expect_equal(dim(risk), c(5L, 2L))
  testthat::expect_true(all(diff(t(risk)[, 1]) >= 0))
})

testthat::test_that("a collinear feature is dropped instead of discarding the Cox fit", {
  set.seed(5)
  n <- 200
  z <- stats::rnorm(n)
  x <- cbind(a = z, b = 2 * z, c = stats::rnorm(n))
  fit <- fit_residual_cox(stats::rexp(n, exp(0.7 * z)), stats::rbinom(n, 1, 0.8), x)
  testthat::expect_identical(fit$type, "cox_residual")
  testthat::expect_identical(unname(fit$keep), c(TRUE, FALSE, TRUE))
  testthat::expect_true(all(is.finite(predict_residual_cox_risk(fit, x, c(1, 2)))))
})
