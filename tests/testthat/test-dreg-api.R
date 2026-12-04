# Tests for the user-facing API and the review fixes.

small_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      train <- dreg_simulate(80, "mean_moderate", seed = 101)
      fit <<- dreg_fit(train$subjects, train$visits, shift_range = c(-6, 6), seed = 101)
    }
    fit
  }
})

testthat::test_that("subject weighting equals visit weighting on balanced visits", {
  dat <- dreg_simulate(40, "mean_moderate", seed = 5)
  visits <- dat$visits
  ids <- sort(unique(visits$id))
  testthat::expect_true(length(unique(table(visits$id))) == 1L)
  data <- DReg:::prepare_registration_data(visits)
  shift <- rep(0, length(ids))
  old <- options(dreg.TEMPLATE_WEIGHTS = "subject")
  on.exit(options(old), add = TRUE)
  a <- DReg:::build_position_template(visits, dat$subjects, shift, ids, data)
  options(dreg.TEMPLATE_WEIGHTS = "visit")
  b <- DReg:::build_position_template(visits, dat$subjects, shift, ids, data)
  testthat::expect_equal(a$templates[[1]]$A, b$templates[[1]]$A, tolerance = 1e-8)

  # Unbalanced: drop the last visit of half the subjects; the weights now matter.
  drop <- visits$id %in% ids[1:20] & visits$visit == max(visits$visit)
  unbalanced <- visits[!drop, ]
  data_u <- DReg:::prepare_registration_data(unbalanced)
  options(dreg.TEMPLATE_WEIGHTS = "subject")
  a <- DReg:::build_position_template(unbalanced, dat$subjects, shift, ids, data_u)
  options(dreg.TEMPLATE_WEIGHTS = "visit")
  b <- DReg:::build_position_template(unbalanced, dat$subjects, shift, ids, data_u)
  testthat::expect_false(isTRUE(all.equal(a$templates[[1]]$A, b$templates[[1]]$A)))
})

testthat::test_that("subject-weighted template minimizes the registration objective", {
  dat <- dreg_simulate(30, "mean_moderate", seed = 6)
  visits <- dat$visits
  ids <- sort(unique(visits$id))
  visits <- visits[!(visits$id %in% ids[1:12] & visits$visit == max(visits$visit)), ]
  data <- DReg:::prepare_registration_data(visits)
  shift <- rep(0, length(ids))
  old <- options(dreg.TEMPLATE_WEIGHTS = "subject")
  on.exit(options(old), add = TRUE)
  tpl <- DReg:::build_position_template(visits, dat$subjects, shift, ids, data)
  base <- DReg:::registration_total_objective(tpl, visits, shift)
  # Scaling one position's coefficients away from the ridge solution must not
  # lower the objective.
  for (scale in c(0.9, 1.1)) {
    perturbed <- tpl
    pos <- perturbed$templates[[1]]
    pos$A <- pos$A * scale
    pos$M_B <- crossprod(pos$A, pos$K_B %*% pos$A)
    pos$penalty_norm <- sum(diag(pos$M_B))
    perturbed$templates[[1]] <- pos
    testthat::expect_gt(DReg:::registration_total_objective(perturbed, visits, shift), base)
  }
})

testthat::test_that("a subject with no pre-landmark visit gets the training mean", {
  subjects <- data.frame(id = 1:3, A_obs = c(30, 30, 20))
  visits <- data.frame(id = c(1, 1, 2, 3), A_obs_il = c(28, 29, 27, 25),
                       B1 = c(1, 2, 4, 9))
  x <- DReg:::current_biomarker_matrix(subjects, visits, "B1")
  testthat::expect_equal(as.numeric(x[, 1]), c(2, 4, 3))
  x_new <- DReg:::current_biomarker_matrix(subjects[3, ], visits, "B1",
                                           impute = attr(x, "impute"))
  testthat::expect_equal(as.numeric(x_new[, 1]), 3)
})

testthat::test_that("inputs are validated with the column name in the message", {
  dat <- dreg_simulate(20, "mean_moderate", seed = 7)
  bad <- dat$visits
  bad$B1[3] <- NA
  testthat::expect_error(dreg_register(dat$subjects, bad), "'B1'.*missing")
  spec <- dreg_spec(covariate_cols = "sex")
  subjects <- dat$subjects
  subjects$sex <- rep(c("M", "F"), length.out = nrow(subjects))
  testthat::expect_error(dreg_fit(subjects, dat$visits, data_spec = spec), "'sex'.*numeric")
  noisy <- dat$subjects
  noisy$delta[1] <- 2
  testthat::expect_error(dreg_fit(noisy, dat$visits), "coded 0")
  testthat::expect_error(
    dreg_fit(dat$subjects, dat$visits[dat$visits$id != dat$subjects$id[1], ]),
    "No biomarker visits for subject"
  )
})

testthat::test_that("dreg_options warns on unknown option names", {
  testthat::expect_warning(dreg_options(SHIFT_GRID_STP = 0.1), "Unknown DReg option")
  options(dreg.SHIFT_GRID_STP = NULL)
})

testthat::test_that("predict, evaluate and plot work end to end", {
  fit <- small_fit()
  testthat::expect_s3_class(fit, "dreg")
  testthat::expect_output(print(fit), "DReg risk model")
  test <- dreg_simulate(60, "mean_moderate", seed = 102)
  pred <- predict(fit, test$subjects, test$visits, horizons = 1:3)
  testthat::expect_s3_class(pred, "dreg_prediction")
  testthat::expect_true(all(c("time", "status") %in% names(pred)))
  ev <- dreg_evaluate(pred)
  testthat::expect_identical(ev$weighting, "ipcw_km")
  testthat::expect_equal(nrow(ev$metrics), 3L)
  testthat::expect_true(all(ev$metrics$auc >= 0 & ev$metrics$auc <= 1, na.rm = TRUE))
  known <- dreg_evaluate(pred, weighting = "known")
  testthat::expect_identical(known$weighting, "known_outcome")
  # The simulation evaluator no longer drops rows with NA bookkeeping labels.
  testthat::expect_gt(nrow(evaluate_prediction_frame(pred)$replicate_metrics), 0L)
  plots <- list(
    plot(fit), plot(fit, type = "ages"), plot(fit, type = "gap"), plot(pred),
    plot(ev), plot(ev, type = "calibration"),
    plot(dreg_profiles(fit, test$visits, ids = test$subjects$id[1:2]))
  )
  for (p in plots) testthat::expect_s3_class(p, "ggplot")
  shifts <- predict(fit$registration, test$visits)
  testthat::expect_equal(nrow(shifts), nrow(test$subjects))
})

testthat::test_that("IPCW metrics equal the plain metrics without censoring", {
  set.seed(9)
  n <- 200
  time <- rexp(n, 0.3)
  risk <- pmin(pmax(1 - exp(-0.3 * 2) + rnorm(n, 0, 0.1), 0.01), 0.99)
  pred <- data.frame(subject_id = seq_len(n), method = "m", horizon = 2,
                     risk_pred = risk, time = time, status = 1L)
  ev <- dreg_evaluate(pred)
  y <- as.integer(time <= 2)
  testthat::expect_equal(ev$metrics$auc, binary_auc(y, risk), tolerance = 1e-10)
  testthat::expect_equal(ev$metrics$brier, mean((y - risk)^2), tolerance = 1e-10)
})

testthat::test_that("Beran estimator matches its product-limit definition", {
  set.seed(4)
  n <- 120
  x <- cbind(a = rnorm(n), b = rnorm(n))
  time <- round(rexp(n, exp(0.4 * x[, 1])), 1)  # rounding creates ties
  status <- rbinom(n, 1, 0.7)
  h <- c(0.5, 1, 2)
  # Flat weights (huge bandwidth) give the marginal Kaplan-Meier curve.
  flat <- fit_beran_risk(time, status, x, bandwidth = 1e8)
  km <- summary(survival::survfit(survival::Surv(time, status) ~ 1), times = h, extend = TRUE)
  testthat::expect_equal(as.numeric(predict_beran_risk(flat, x[1:3, ], h)[1, ]),
                         1 - km$surv, tolerance = 1e-6)
  # Direct evaluation of the weighted product-limit formula for one query.
  fit <- fit_beran_risk(time, status, x, bandwidth = 0.7)
  q <- c(a = 0.3, b = -0.2)
  z <- sweep(sweep(x, 2, fit$center, "-"), 2, fit$scale, "/")
  zq <- (q - fit$center) / fit$scale
  w <- exp(-0.5 * colSums((t(z) - zq)^2) / 0.7^2)
  s <- sapply(h, function(u) {
    tt <- sort(unique(time[status == 1 & time <= u]))
    prod(sapply(tt, function(t) 1 - sum(w * (time == t) * status) / sum(w * (time >= t))))
  })
  testthat::expect_equal(as.numeric(predict_beran_risk(fit, rbind(q), h)), 1 - s,
                         tolerance = 1e-10)
})

testthat::test_that("the Beran layer reuses a fitted registration", {
  fit <- small_fit()
  train <- dreg_simulate(80, "mean_moderate", seed = 101)
  ber <- dreg_fit(train$subjects, train$visits, registration = fit$registration,
                  survival_model = "beran")
  testthat::expect_identical(ber$survival_model, "beran")
  testthat::expect_identical(ber$method, "DReg-Gaussian-Beran")
  testthat::expect_equal(ber$train_stage, fit$train_stage)
  testthat::expect_output(print(ber), "Beran on time since landmark")
  test <- dreg_simulate(30, "mean_moderate", seed = 104)
  pred <- predict(ber, test$subjects, test$visits, horizons = 1:3)
  testthat::expect_s3_class(pred, "dreg_prediction")
  wide <- matrix(pred$risk_pred[order(pred$subject_id, pred$horizon)], ncol = 3, byrow = TRUE)
  testthat::expect_true(all(diff(t(wide)) >= -1e-12))
  testthat::expect_identical(dreg_evaluate(pred)$weighting, "ipcw_km")
  testthat::expect_error(
    dreg_fit(train$subjects, train$visits, registration = fit$registration,
             survival_model = "beran", time_scale = "attained"),
    "time since the landmark"
  )
  testthat::expect_error(
    dreg_fit(train$subjects, train$visits, registration = fit$registration,
             beran_bandwidth = 0.5),
    "only to survival_model"
  )
})

testthat::test_that("the attained-age survival layer fits and predicts", {
  fit <- small_fit()
  train <- dreg_simulate(80, "mean_moderate", seed = 101)
  spec <- dreg_spec(covariate_cols = c("X1", "X2"), survival_biomarkers = character(0))
  att <- dreg_fit(train$subjects, train$visits, registration = fit$registration,
                  time_scale = "attained", data_spec = spec)
  testthat::expect_identical(att$survival_time_scale, "attained")
  test <- dreg_simulate(20, "mean_moderate", seed = 103)
  pred <- predict(att, test$subjects, test$visits, horizons = c(1, 4))
  testthat::expect_true(all(pred$risk_pred[pred$horizon == 4] >=
                              pred$risk_pred[pred$horizon == 1]))
})
