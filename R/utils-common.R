# =============================================================================
# utils-common.R
# Shared helpers (from methods_common.R)
# =============================================================================

#' Clip probabilities to (eps, 1-eps)
#'
#' @param x Numeric vector or matrix of probabilities.
#' @param eps Numeric. Small positive number for clipping.
#' @return Clipped probabilities with same dimensions as input.
#' @keywords internal
#' @export
clip_probability <- function(x, eps = 1e-6) {
  y <- pmin(pmax(x, eps), 1 - eps)
  dim(y) <- dim(x)
  y
}

#' @noRd
first_biomarker_col <- function(visits) {
  bio_columns(visits)[1]
}

#' Create a method context object
#'
#' @param method Character. Method name.
#' @param fold_id Integer. Fold identifier.
#' @param replicate_id Integer. Replicate identifier.
#' @param n_train_setting Numeric. Training set size setting.
#' @param time_grid_setting Character. Time grid setting identifier.
#' @return A list with method context fields.
#' @keywords internal
method_context <- function(method, fold_id = 1L, replicate_id = 1L,
                           n_train_setting = NA, time_grid_setting = NA) {
  list(
    method = method,
    fold_id = fold_id,
    replicate_id = replicate_id,
    n_train_setting = n_train_setting,
    time_grid_setting = time_grid_setting
  )
}

#' Build a prediction frame
#'
#' Creates a standardized data frame of risk predictions across subjects and horizons.
#'
#' @param subjects Data frame with column id.  Simulation data may also carry
#'   D_star; real-data predictions return NA for the outcome label because
#'   censoring-aware evaluation belongs to the application code.
#' @param landmark Numeric vector of landmark ages.
#' @param horizons Numeric vector of prediction horizons.
#' @param risk_mat Matrix of predicted risks (subjects x horizons).
#' @param context Method context list from \code{method_context}.
#' @return Data frame with columns: subject_id, landmark, horizon, method,
#'   risk_pred, event_within_horizon, at_risk, fold_id, replicate_id,
#'   n_train_setting, time_grid_setting, and, when \code{subjects} has
#'   \code{U} and \code{delta}, the follow-up \code{time} and \code{status}.
#' @keywords internal
#' @export
prediction_frame <- function(subjects, landmark, horizons, risk_mat, context) {
  horizons <- as.numeric(horizons)
  risk_mat <- as.matrix(risk_mat)
  if (nrow(risk_mat) != nrow(subjects) || ncol(risk_mat) != length(horizons)) {
    stop("risk_mat must have nrow(subjects) rows and length(horizons) columns.", call. = FALSE)
  }
  event_within_horizon <- if ("D_star" %in% names(subjects)) {
    as.integer(as.vector(t(outer(subjects$D_star, horizons, "<="))))
  } else {
    # Real applications generally require IPCW evaluation and do not have
    # the simulation-only latent event time D_star.  Keep the prediction API
    # usable by returning an explicit missing outcome label rather than
    # silently treating censored observations as events/non-events.
    rep(NA_integer_, nrow(subjects) * length(horizons))
  }
  out <- data.frame(
    subject_id = rep(subjects$id, each = length(horizons)),
    landmark = rep(as.numeric(landmark), each = length(horizons)),
    horizon = rep(horizons, times = nrow(subjects)),
    method = context$method,
    risk_pred = clip_probability(as.vector(t(risk_mat))),
    event_within_horizon = event_within_horizon,
    at_risk = TRUE,
    fold_id = context$fold_id,
    replicate_id = context$replicate_id,
    n_train_setting = context$n_train_setting,
    time_grid_setting = context$time_grid_setting,
    stringsAsFactors = FALSE
  )
  out <- out[, c(
    "subject_id", "landmark", "horizon", "method", "risk_pred",
    "event_within_horizon", "at_risk", "fold_id", "replicate_id",
    "n_train_setting", "time_grid_setting"
  ), drop = FALSE]
  # Observed follow-up from the landmark, for censoring-aware evaluation.
  if (all(c("U", "delta") %in% names(subjects))) {
    out$time <- rep(as.numeric(subjects$U), each = length(horizons))
    out$status <- rep(as.integer(subjects$delta), each = length(horizons))
  }
  out
}

#' Standardize a matrix using training statistics
#'
#' @param train_x Numeric matrix. Training data.
#' @param test_x Numeric matrix. Test data (optional; defaults to train_x).
#' @return List with elements train, test, center, scale.
#' @keywords internal
standardize_matrix <- function(train_x, test_x = NULL) {
  train_x <- as.matrix(train_x)
  if (is.null(test_x)) test_x <- train_x
  test_x <- as.matrix(test_x)
  if (ncol(train_x) == 0L) {
    return(list(train = train_x, test = test_x, center = numeric(0), scale = numeric(0)))
  }
  center <- colMeans(train_x, na.rm = TRUE)
  scale <- apply(train_x, 2, stats::sd, na.rm = TRUE)
  scale[!is.finite(scale) | scale < 1e-8] <- 1
  train_std <- sweep(sweep(train_x, 2, center, "-"), 2, scale, "/")
  test_std <- sweep(sweep(test_x, 2, center, "-"), 2, scale, "/")
  train_std[!is.finite(train_std)] <- 0
  test_std[!is.finite(test_std)] <- 0
  list(train = train_std, test = test_std, center = center, scale = scale)
}

#' Apply standardization using stored center/scale
#' @param x Numeric matrix.
#' @param model List with center and scale vectors.
#' @return Standardized matrix.
#' @keywords internal
apply_standardizer <- function(x, model) {
  x <- as.matrix(x)
  if (ncol(x) == 0L) return(x)
  x <- sweep(sweep(x, 2, model$center, "-"), 2, model$scale, "/")
  x[!is.finite(x)] <- 0
  x
}

#' Step-function evaluation
#' @param times Numeric vector.
#' @param values Numeric vector.
#' @param grid Numeric vector.
#' @return Numeric vector.
#' @keywords internal
step_eval <- function(times, values, grid) {
  times <- as.numeric(times)
  values <- as.numeric(values)
  grid <- as.numeric(grid)
  keep <- is.finite(times) & is.finite(values)
  if (!any(keep)) return(rep(0, length(grid)))
  # Recorded ages can be negative. Zero is the value before the first
  # observed time, not a new step at age zero. Ties use the last value.
  ord <- order(times[keep])
  knots <- times[keep][ord]
  heights <- c(0, values[keep][ord])
  out <- rep(0, length(grid))
  valid_grid <- is.finite(grid)
  if (any(valid_grid)) {
    idx <- findInterval(grid[valid_grid], knots)
    out[valid_grid] <- heights[idx + 1L]
  }
  out
}

#' @noRd
fit_km_model <- function(time, status) {
  fit <- survival::survfit(survival::Surv(time, status) ~ 1)
  list(time = fit$time, surv = fit$surv)
}

#' @noRd
predict_km_risk <- function(km, horizons, n) {
  s <- step_eval_survival(km$time, km$surv, horizons)
  matrix(rep(1 - s, n), nrow = n, byrow = TRUE)
}

#' @noRd
make_model_frame <- function(time, status, x) {
  x <- as.matrix(x)
  df <- data.frame(time = time, status = status, x, check.names = FALSE)
  if (ncol(x) > 0L) names(df)[-(1:2)] <- paste0("x", seq_len(ncol(x)))
  df
}

# Drop kept columns that are linear combinations of earlier kept columns.
# coxph() gives such aliased columns NA coefficients; dropping them keeps the
# Cox fit instead of discarding it for a marginal Kaplan--Meier.
independent_columns <- function(x, keep) {
  idx <- which(keep)
  if (length(idx) < 2L) return(keep)
  xs <- x[stats::complete.cases(x[, idx, drop = FALSE]), idx, drop = FALSE]
  q <- qr(scale(xs), tol = 1e-7)
  if (q$rank < length(idx)) keep[idx[q$pivot[-seq_len(q$rank)]]] <- FALSE
  keep
}

#' @noRd
fit_age_scale_cox <- function(subjects, start_age, x) {
  x <- as.matrix(x)
  keep <- if (ncol(x) > 0L) {
    sd_values <- apply(x, 2, stats::sd, na.rm = TRUE)
    is.finite(sd_values) & sd_values > 1e-10
  } else logical(0)
  keep <- independent_columns(x, keep)
  x <- x[, keep, drop = FALSE]
  km <- fit_km_model(subjects$U, subjects$delta)
  df <- data.frame(
    start = as.numeric(start_age),
    stop = as.numeric(start_age) + subjects$U,
    status = subjects$delta,
    check.names = FALSE
  )
  if (ncol(x) == 0L) {
    fit <- tryCatch(
      survival::coxph(
        survival::Surv(start, stop, status) ~ 1,
        data = df, ties = "breslow", x = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      warning("fit_age_scale_cox: null Cox fit failed; using a marginal Kaplan-Meier prediction.",
              call. = FALSE)
      return(list(type = "km", km = km, keep = keep, center = numeric(0), scale = numeric(0)))
    }
    bh <- survival::basehaz(fit, centered = FALSE)
    return(list(
      type = "cox_age_null", fit = fit, basehaz = bh, keep = keep,
      center = numeric(0), scale = numeric(0), km = km
    ))
  }
  std <- standardize_matrix(x)
  df <- cbind(df, as.data.frame(std$train, check.names = FALSE))
  xnames <- paste0("x", seq_len(ncol(std$train)))
  names(df)[-(1:3)] <- xnames
  form <- stats::as.formula(paste("survival::Surv(start, stop, status) ~", paste(xnames, collapse = "+")))
  fit <- tryCatch(
    survival::coxph(form, data = df, ties = "breslow", x = FALSE),
    error = function(e) NULL
  )
  if (is.null(fit) || any(!is.finite(stats::coef(fit)))) {
    warning("fit_age_scale_cox: Cox fit failed; using a marginal Kaplan-Meier prediction.",
            call. = FALSE)
    return(list(type = "km", km = km, keep = keep, center = numeric(0), scale = numeric(0)))
  }
  bh <- survival::basehaz(fit, centered = FALSE)
  list(type = "cox_age", fit = fit, basehaz = bh, keep = keep,
       center = std$center, scale = std$scale, km = km)
}

#' @noRd
predict_age_scale_cox_risk <- function(model, landmark_age, x_new, horizons) {
  x_new <- as.matrix(x_new)
  if (length(model$keep)) x_new <- x_new[, model$keep, drop = FALSE]
  if (identical(model$type, "km")) {
    return(predict_km_risk(model$km, horizons, nrow(x_new)))
  }
  if (identical(model$type, "cox_age_null")) {
    lp <- rep(0, nrow(x_new))
  } else {
    if (ncol(x_new) == 0L) {
      stop("The fitted age-scale Cox model requires covariates.", call. = FALSE)
    }
    x_new <- apply_standardizer(x_new, model)
    beta <- as.numeric(stats::coef(model$fit))
    lp <- as.numeric(x_new %*% beta)
  }
  all_times <- sort(unique(c(as.numeric(landmark_age), as.numeric(landmark_age) + rep(horizons, each = length(landmark_age)))))
  H_all <- step_eval(model$basehaz$time, model$basehaz$hazard, all_times)
  H_lookup <- stats::setNames(H_all, as.character(all_times))
  risk <- matrix(NA_real_, nrow = nrow(x_new), ncol = length(horizons))
  for (h in seq_along(horizons)) {
    H_start <- as.numeric(H_lookup[as.character(as.numeric(landmark_age))])
    H_stop <- as.numeric(H_lookup[as.character(as.numeric(landmark_age) + horizons[h])])
    dH <- pmax(H_stop - H_start, 0)
    risk[, h] <- 1 - exp(-dH * exp(lp))
  }
  clip_probability(risk)
}

#' Fit the DReg residual-time Cox survival layer
#'
#' Fits the manuscript's working model
#' \eqn{\lambda_j(u \mid v) = \lambda_{0j}(u) \exp(\beta^\top v)} for residual
#' time \eqn{u \ge 0} from the landmark, where \eqn{v} is a fixed feature
#' vector built from the calibrated (or recorded) landmark age and the
#' shift-invariant history.  Features are standardized on the training sample;
#' zero-variance columns are dropped.  With no informative columns the layer
#' degrades to the marginal Kaplan--Meier of the residual time.
#'
#' @param time Numeric vector of residual follow-up times from the landmark.
#' @param status Integer vector of event indicators.
#' @param x Numeric matrix of features (subjects by features).
#' @return A fitted residual-Cox object for
#'   \code{\link{predict_residual_cox_risk}}.
#' @export
fit_residual_cox <- function(time, status, x) {
  x <- as.matrix(x)
  time <- as.numeric(time)
  status <- as.integer(status)
  if (nrow(x) != length(time) || length(time) != length(status)) {
    stop("time, status, and x must describe the same subjects.", call. = FALSE)
  }
  feature_names <- colnames(x)
  # An all-NA column has sd NA; it must be dropped, not carried as NA in the
  # logical index (which would keep an NA column and poison the Cox fit).
  keep <- if (ncol(x) > 0L) {
    sd_values <- apply(x, 2, stats::sd, na.rm = TRUE)
    is.finite(sd_values) & sd_values > 1e-10
  } else logical(0)
  keep <- independent_columns(x, keep)
  x <- x[, keep, drop = FALSE]
  km <- fit_km_model(time, status)
  if (ncol(x) == 0L) {
    return(list(type = "km", km = km, keep = keep,
                feature_names = feature_names,
                center = numeric(0), scale = numeric(0)))
  }
  std <- standardize_matrix(x)
  df <- data.frame(time = time, status = status,
                   as.data.frame(std$train, check.names = FALSE),
                   check.names = FALSE)
  xnames <- paste0("x", seq_len(ncol(std$train)))
  names(df)[-(1:2)] <- xnames
  form <- stats::as.formula(
    paste("survival::Surv(time, status) ~", paste(xnames, collapse = "+"))
  )
  fit <- tryCatch(
    survival::coxph(form, data = df, ties = "breslow", x = FALSE),
    error = function(e) NULL
  )
  if (is.null(fit) || any(!is.finite(stats::coef(fit)))) {
    warning("fit_residual_cox: Cox fit failed; using a marginal Kaplan-Meier prediction.",
            call. = FALSE)
    return(list(type = "km", km = km, keep = keep,
                feature_names = feature_names,
                center = numeric(0), scale = numeric(0)))
  }
  bh <- survival::basehaz(fit, centered = FALSE)
  list(type = "cox_residual", fit = fit, basehaz = bh, keep = keep,
       feature_names = feature_names,
       center = std$center, scale = std$scale, km = km)
}

#' Predict residual event risk from a fitted residual-time Cox layer
#'
#' @param model Fitted object from \code{\link{fit_residual_cox}}.
#' @param x_new Numeric matrix of features on the same columns used in fitting.
#' @param horizons Numeric vector of prediction horizons (residual time).
#' @return Matrix of predicted risks (subjects by horizons), clipped to (0, 1).
#' @export
predict_residual_cox_risk <- function(model, x_new, horizons) {
  x_new <- as.matrix(x_new)
  horizons <- as.numeric(horizons)
  # The keep/standardize/coefficient steps below are positional, so the
  # prediction matrix must present the training columns in the training order.
  if (!is.null(model$feature_names)) {
    if (!is.null(colnames(x_new))) {
      missing <- setdiff(model$feature_names, colnames(x_new))
      if (length(missing)) {
        stop("Prediction features are missing training columns: ",
             paste(missing, collapse = ", "), call. = FALSE)
      }
      x_new <- x_new[, model$feature_names, drop = FALSE]
    } else if (ncol(x_new) != length(model$feature_names)) {
      stop("Prediction feature matrix has ", ncol(x_new),
           " columns; the model was fitted on ",
           length(model$feature_names), ".", call. = FALSE)
    }
  } else if (length(model$keep) && ncol(x_new) != length(model$keep)) {
    stop("Prediction feature matrix width does not match the fitted model.",
         call. = FALSE)
  }
  if (length(model$keep)) x_new <- x_new[, model$keep, drop = FALSE]
  if (identical(model$type, "km") || ncol(x_new) == 0L) {
    return(predict_km_risk(model$km, horizons, nrow(x_new)))
  }
  x_new <- apply_standardizer(x_new, model)
  lp <- as.numeric(x_new %*% as.numeric(stats::coef(model$fit)))
  H0 <- step_eval(model$basehaz$time, model$basehaz$hazard, horizons)
  clip_probability(1 - exp(-outer(exp(lp), H0, "*")))
}

# Beran's conditional Kaplan--Meier estimator (manuscript appendix app:beran):
# a product-limit curve with Gaussian weights on the standardized features.
# Default bandwidth n^(-1/(d+4)), as in the simulation benchmarks.
#' @noRd
fit_beran_risk <- function(time, status, x, bandwidth = NULL) {
  x <- as.matrix(x)
  if (is.null(bandwidth)) bandwidth <- length(time)^(-1 / (max(1L, ncol(x)) + 4))
  if (!is.numeric(bandwidth) || length(bandwidth) != 1L ||
      !is.finite(bandwidth) || bandwidth <= 0) {
    stop("The Beran bandwidth must be a single positive number.", call. = FALSE)
  }
  std <- standardize_matrix(x)
  list(type = "beran", time = as.numeric(time), status = as.integer(status),
       state = std$train, center = std$center, scale = std$scale,
       feature_names = colnames(x), bandwidth = bandwidth,
       km = fit_km_model(time, status))
}

# The curve is held constant beyond the last training event; a query with
# total weight <= 1e-10 gets the marginal Kaplan--Meier curve.
# ponytail: builds n_new x n_train weights at once; chunk the rows if that
# ever exceeds memory.
#' @noRd
predict_beran_risk <- function(model, x_new, horizons) {
  x_new <- as.matrix(x_new)
  if (!is.null(model$feature_names) && !is.null(colnames(x_new))) {
    x_new <- x_new[, model$feature_names, drop = FALSE]
  }
  x_new <- apply_standardizer(x_new, model)
  horizons <- as.numeric(horizons)
  km_risk <- predict_km_risk(model$km, horizons, nrow(x_new))
  event_times <- sort(unique(model$time[model$status == 1L & model$time <= max(horizons)]))
  if (!length(event_times)) return(clip_probability(km_risk))
  d2 <- outer(rowSums(x_new^2), rowSums(model$state^2), "+") -
    2 * tcrossprod(x_new, model$state)
  w <- exp(-0.5 * pmax(d2, 0) / model$bandwidth^2)
  at_risk <- w %*% outer(model$time, event_times, ">=")
  events <- w %*% (outer(model$time, event_times, "==") * (model$status == 1L))
  step <- ifelse(at_risk > 1e-10, pmin(pmax(1 - events / at_risk, 0), 1), 1)
  for (m in seq_len(ncol(step))[-1L]) step[, m] <- step[, m - 1L] * step[, m]
  surv <- cbind(1, step)[, findInterval(horizons, event_times) + 1L, drop = FALSE]
  risk <- 1 - surv
  fallback <- rowSums(w) <= 1e-10
  risk[fallback, ] <- km_risk[fallback, ]
  clip_probability(risk)
}

# Most recent biomarker values at or before the recorded landmark. Values and
# within-subject visit order are invariant to a common origin shift, so these
# features belong to the invariant history Hbar. A subject with no
# pre-landmark visit gets the training mean (impute), never a future value.
#' @noRd
current_biomarker_matrix <- function(subjects, visits, biomarker_cols, impute = NULL) {
  biomarker_cols <- unique(as.character(biomarker_cols))
  out <- matrix(NA_real_, nrow = nrow(subjects), ncol = length(biomarker_cols),
                dimnames = list(NULL, paste0("current_", biomarker_cols)))
  if (!length(biomarker_cols)) return(out)
  missing <- setdiff(biomarker_cols, names(visits))
  if (length(missing)) {
    stop("Missing survival biomarker columns: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  row <- match(as.character(visits$id), as.character(subjects$id))
  pre <- !is.na(row) & visits$A_obs_il <= as.numeric(subjects$A_obs)[row] + 1e-8
  pre_visits <- visits[pre, , drop = FALSE]
  pre_row <- row[pre]
  ord <- order(pre_row, -pre_visits$A_obs_il)
  last <- ord[!duplicated(pre_row[ord])]
  out[pre_row[last], ] <- as.matrix(pre_visits[last, biomarker_cols, drop = FALSE])
  if (is.null(impute)) impute <- colMeans(out, na.rm = TRUE)
  impute[!is.finite(impute)] <- 0
  for (j in seq_len(ncol(out))) out[!is.finite(out[, j]), j] <- impute[[j]]
  attr(out, "impute") <- impute
  out
}

#' @noRd
base_covariates <- function(subjects, specification = c("correct", "misspecified"),
                             covariate_cols = NULL) {
  specification <- match.arg(specification)
  columns <- if (!is.null(covariate_cols)) {
    unique(as.character(covariate_cols))
  } else {
    unique(as.character(dreg_opt("SURVIVAL_COVARIATES")))
  }
  columns <- columns[nzchar(columns)]
  missing <- setdiff(columns, names(subjects))
  if (length(missing)) {
    stop("Missing baseline covariates: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (!length(columns)) return(matrix(numeric(0), nrow = nrow(subjects), ncol = 0L))
  as.matrix(subjects[, columns, drop = FALSE])
}

#' @noRd
current_marker_value <- function(subjects, visits, clock = c("recorded", "latent")) {
  clock <- match.arg(clock)
  b <- first_biomarker_col(visits)
  ids <- subjects$id
  out <- numeric(length(ids))
  for (i in seq_along(ids)) {
    sv <- visits[visits$id == ids[i], , drop = FALSE]
    if (!nrow(sv)) {
      out[i] <- NA_real_
      next
    }
    landmark <- if (clock == "recorded") subjects$A_obs[i] else subjects$A_star[i]
    time_col <- if (clock == "recorded") "A_obs_il" else "A_star_il"
    sv <- sv[sv[[time_col]] <= landmark + 1e-8, , drop = FALSE]
    if (!nrow(sv)) sv <- visits[visits$id == ids[i], , drop = FALSE]
    sv <- sv[order(sv[[time_col]], decreasing = TRUE), , drop = FALSE]
    out[i] <- sv[[b]][1]
  }
  out[!is.finite(out)] <- 0
  out
}

#' @noRd
align_covariate_columns <- function(x, column_names) {
  x <- as.data.frame(x, check.names = FALSE)
  missing <- setdiff(column_names, names(x))
  for (nm in missing) x[[nm]] <- 0
  extra <- setdiff(names(x), column_names)
  if (length(extra)) x <- x[, setdiff(names(x), extra), drop = FALSE]
  x[, column_names, drop = FALSE]
}

#' @noRd
draw_time_error <- function(subjects, n_impute, sd = NULL, use_truth = FALSE) {
  if (is.null(sd)) sd <- 1.5
  n <- nrow(subjects)
  if (isTRUE(use_truth) && "eps" %in% names(subjects)) {
    sd <- stats::sd(subjects$eps)
    if (!is.finite(sd) || sd <= 0) sd <- 1.5
  }
  matrix(stats::rnorm(n * n_impute, mean = 0, sd = sd), nrow = n, ncol = n_impute)
}

#' @noRd
shift_recorded_time <- function(subjects, visits, eps_draw) {
  subjects2 <- subjects
  visits2 <- visits
  eps_by_id <- stats::setNames(as.numeric(eps_draw), subjects$id)
  subjects2$A_obs <- subjects2$A_obs - as.numeric(eps_draw)
  for (nm in intersect(c("T_obs", "C_obs"), names(subjects2))) {
    subjects2[[nm]] <- subjects2[[nm]] - as.numeric(eps_draw)
  }
  if (!is.null(visits2)) {
    visits2$A_obs_il <- visits2$A_obs_il - as.numeric(eps_by_id[as.character(visits2$id)])
  }
  list(subjects = subjects2, visits = visits2)
}
