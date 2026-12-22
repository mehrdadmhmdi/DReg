# =============================================================================
# dreg-method.R
# User-facing fit and predict functions: dreg_register(), dreg_fit(),
# predict() methods, and print methods.
# =============================================================================

#' @noRd
resolve_dreg_shift_grid <- function(shift_grid = NULL, shift_range = NULL) {
  if (!is.null(shift_grid)) {
    if (is.character(shift_grid) && length(shift_grid) == 1L) {
      warning(
        "Passing a simulation scenario name as shift_grid is deprecated. ",
        "Use shift_range or shift_grid for real data, or make_shift_grid() ",
        "explicitly in simulation code.",
        call. = FALSE
      )
      return(make_shift_grid(shift_grid))
    }
    grid <- sort(unique(as.numeric(shift_grid)))
    grid <- grid[is.finite(grid)]
    if (length(grid) < 2L) {
      stop("shift_grid must contain at least two finite numeric values.", call. = FALSE)
    }
    return(grid)
  }

  if (is.null(shift_range)) {
    shift_range <- c(
      dreg_opt("DEFAULT_SHIFT_GRID_MIN"),
      dreg_opt("DEFAULT_SHIFT_GRID_MAX")
    )
  }
  shift_range <- as.numeric(shift_range)
  if (length(shift_range) != 2L || any(!is.finite(shift_range))) {
    stop("shift_range must be a finite numeric vector of length two.", call. = FALSE)
  }
  step <- as.numeric(dreg_opt("SHIFT_GRID_STEP"))
  if (!is.finite(step) || step <= 0) {
    stop("SHIFT_GRID_STEP must be a positive finite number.", call. = FALSE)
  }
  rng <- sort(shift_range)
  seq(rng[1], rng[2], by = step)
}

#' Estimate origin shifts by distributional registration
#'
#' Estimates each training subject's origin shift (recorded minus latent
#' landmark age) by cross-fitted registration. A conditional kernel mean
#' embedding template describes the biomarker distribution at each latent
#' age; each subject's shift is the candidate that best aligns the subject's
#' biomarker history with the template. The biomarker discrepancy is the exact
#' RKHS loss of a characteristic kernel (Gaussian, Laplace, or Matern-3/2).
#'
#' @param train_subjects Data frame with one row per training subject.
#' @param train_visits Data frame with one row per biomarker visit.
#' @param shift_grid Numeric vector of candidate origin shifts (years).
#' @param shift_range Length-two numeric range used to build the candidate
#'   grid when \code{shift_grid} is omitted (step \code{SHIFT_GRID_STEP}).
#' @param seed Integer or NULL. Seed for the folds and the multistart fits.
#' @param biomarker_kernel \code{"gaussian"}, \code{"laplace"}, or
#'   \code{"matern32"}. NULL uses \code{dreg_opt("BIOMARKER_KERNEL")}.
#' @param data_spec Optional \code{\link{dreg_spec}} giving the column names.
#' @return A \code{dreg_registration} object. Its \code{train_stage} element
#'   holds the cross-fitted shift \code{e_hat} and calibrated landmark age
#'   \code{S_hat} of every training subject. Use \code{predict()} for new
#'   subjects.
#' @export
dreg_register <- function(train_subjects, train_visits,
                          shift_grid = NULL, shift_range = NULL,
                          seed = NULL, biomarker_kernel = NULL,
                          data_spec = NULL) {
  inputs <- prepare_dreg_inputs(train_subjects, train_visits, data_spec)
  check_subjects_have_visits(inputs$subjects, inputs$visits)
  grid <- resolve_dreg_shift_grid(shift_grid, shift_range)
  crossfit_registration(
    inputs$visits, inputs$subjects, grid = grid, seed = seed,
    biomarker_kernel = biomarker_kernel, input_spec = inputs$spec
  )
}

#' Choose the biomarker kernel by split-half reliability
#'
#' Fits the registration of \code{\link{dreg_register}} with several biomarker
#' kernels and keeps the one whose shifts are most repeatable. Each training
#' subject is registered twice against the template fitted without the
#' subject's fold: once from the visits of odd chronological rank and once from
#' those of even rank. The reliability of a kernel is the Spearman correlation
#' of the two shifts across training subjects with at least one usable visit in each
#' half. The rule uses neither event outcomes nor held-out subjects.
#'
#' @inheritParams dreg_register
#' @param families Kernel families: \code{"joint"} (one kernel on the full
#'   marker vector) and \code{"averaged"} (the average of kernels on every
#'   single marker, every pair and the full vector).
#' @param bandwidth_scales Bandwidths as multiples of the median distance.
#' @return The \code{dreg_registration} of the selected kernel, with an extra
#'   element \code{kernel_selection}: a data frame with the family, bandwidth
#'   scale, reliability and number of subjects used for every candidate, and a
#'   logical column \code{selected}. Pass the result to \code{\link{dreg_fit}}
#'   as \code{registration}.
#' @export
#' @examples
#' \donttest{
#' train <- dreg_simulate(80, "mean_moderate", seed = 1)
#' reg <- dreg_select_kernel(train$subjects, train$visits, shift_range = c(-6, 6),
#'                           bandwidth_scales = c(1, 0.5), seed = 1)
#' reg$kernel_selection
#' fit <- dreg_fit(train$subjects, train$visits, registration = reg)
#' }
dreg_select_kernel <- function(train_subjects, train_visits,
                               shift_grid = NULL, shift_range = NULL,
                               seed = NULL, biomarker_kernel = NULL,
                               data_spec = NULL,
                               families = c("joint", "averaged"),
                               bandwidth_scales = c(1, 0.5, 0.25)) {
  families <- match.arg(families, several.ok = TRUE)
  if (!length(bandwidth_scales) || any(!is.finite(bandwidth_scales)) || any(bandwidth_scales <= 0)) {
    stop("bandwidth_scales must be positive numbers.", call. = FALSE)
  }
  inputs <- prepare_dreg_inputs(train_subjects, train_visits, data_spec)
  check_subjects_have_visits(inputs$subjects, inputs$visits)
  grid <- resolve_dreg_shift_grid(shift_grid, shift_range)
  candidates <- expand.grid(bandwidth_scale = bandwidth_scales, family = families,
                            stringsAsFactors = FALSE)[, c("family", "bandwidth_scale")]
  fits <- dreg_parallel_lapply(seq_len(nrow(candidates)), function(index) {
    old <- options(dreg.BIOMARKER_KERNEL_FAMILY = candidates$family[index],
                   dreg.BIOMARKER_BANDWIDTH_SCALE = candidates$bandwidth_scale[index])
    on.exit(options(old), add = TRUE)
    crossfit_registration(
      inputs$visits, inputs$subjects, grid = grid, seed = seed,
      biomarker_kernel = biomarker_kernel, input_spec = inputs$spec, split_half = TRUE
    )
  })
  candidates$reliability <- vapply(fits, function(fit) {
    halves <- fit$split_half
    if (is.null(halves) || nrow(halves) < 3L) return(NA_real_)
    suppressWarnings(stats::cor(halves$e_odd, halves$e_even, method = "spearman"))
  }, numeric(1))
  candidates$n_subjects <- vapply(fits, function(fit) NROW(fit$split_half), numeric(1))
  if (!any(is.finite(candidates$reliability))) {
    stop("Split-half reliability needs subjects with at least two visits.", call. = FALSE)
  }
  best <- which.max(candidates$reliability)
  candidates$selected <- seq_len(nrow(candidates)) == best
  selected <- fits[[best]]
  selected$kernel_selection <- candidates
  selected
}

#' @noRd
check_subjects_have_visits <- function(subjects, visits) {
  missing <- setdiff(as.character(subjects$id), as.character(visits$id))
  if (length(missing)) {
    stop("No biomarker visits for subject(s): ",
         paste(utils::head(missing, 10L), collapse = ", "),
         if (length(missing) > 10L) paste0(" (and ", length(missing) - 10L, " more)"),
         ". Drop them or add their visits.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @noRd
registration_visits <- function(registration, new_visits, new_subjects = NULL,
                                data_spec = NULL) {
  data_spec <- if (is.null(data_spec)) registration$input_spec else data_spec
  if (is.null(data_spec)) return(new_visits)
  # Registration needs only the visit table. A supplied visit_lag is preferred;
  # otherwise repeated recorded_age values in new_visits let the adapter derive
  # it without a subject table.
  if (!is.null(new_subjects)) {
    return(prepare_dreg_inputs(new_subjects, new_visits, data_spec)$visits)
  }
  if (is.null(data_spec$visit_lag) || !data_spec$visit_lag %in% names(new_visits)) {
    if (!data_spec$recorded_age %in% names(new_visits)) {
      stop("Supply new_subjects, or include the visit lag or the recorded landmark ",
           "age in new_visits.", call. = FALSE)
    }
    pseudo_subjects <- unique(new_visits[, data_spec$subject_id, drop = FALSE])
    pseudo_subjects$.__recorded_age <- new_visits[[data_spec$recorded_age]][
      match(pseudo_subjects[[data_spec$subject_id]], new_visits[[data_spec$subject_id]])
    ]
    spec <- data_spec
    spec$recorded_age <- ".__recorded_age"
    new_visits$.__recorded_age <- new_visits[[data_spec$recorded_age]]
    return(prepare_dreg_inputs(pseudo_subjects, new_visits, spec)$visits)
  }
  pseudo_subjects <- data.frame(
    stats::setNames(list(unique(new_visits[[data_spec$subject_id]])), data_spec$subject_id),
    check.names = FALSE
  )
  pseudo_subjects[[data_spec$recorded_age]] <- 0
  prepare_dreg_inputs(pseudo_subjects, new_visits, data_spec)$visits
}

#' Predict origin shifts for new subjects
#'
#' @param object A \code{dreg_registration} from \code{\link{dreg_register}}.
#' @param new_visits Visit table of the new subjects.
#' @param new_subjects Optional subject table; needed when the visit lag is
#'   derived from the subject-level recorded landmark age.
#' @param shift_grid Optional candidate grid; defaults to the fitted grid.
#' @param data_spec Optional data specification; defaults to the fitted one.
#' @param ... Unused.
#' @return Data frame with one row per subject: the estimated shift
#'   \code{e_hat}, the grid minimizer \code{e_hat_grid}, the biomarker-clock
#'   centre \code{e_clock}, \code{min_loss}, \code{at_boundary}, and the
#'   alignment gaps \code{gap_q1} and \code{gap_q2} (profile-loss increase one
#'   and two years from the minimizer; small gaps flag weakly identified
#'   shifts).
#' @export
predict.dreg_registration <- function(object, new_visits, new_subjects = NULL,
                                      shift_grid = NULL, data_spec = NULL, ...) {
  if (is.null(object$final_template)) {
    stop("object must be a fitted dreg_registration.", call. = FALSE)
  }
  new_visits <- registration_visits(object, new_visits, new_subjects, data_spec)
  grid <- if (is.null(shift_grid)) object$grid else {
    value <- sort(unique(as.numeric(shift_grid)))
    value <- value[is.finite(value)]
    if (length(value) < 2L) stop("shift_grid must contain at least two values.", call. = FALSE)
    value
  }
  predict_registration_shift(object$final_template, new_visits, grid)
}

# Survival biomarker columns of the feature map g. By default the invariant
# biomarker history enters through the most recent pre-landmark values; an
# explicit character(0) requests a stage-plus-covariates layer.
#' @noRd
dreg_survival_biomarker_cols <- function(spec, visits) {
  if (!is.null(spec) && !is.null(spec$survival_biomarkers)) {
    return(unique(as.character(spec$survival_biomarkers)))
  }
  if (!is.null(spec) && !is.null(spec$biomarker_cols)) {
    return(unique(as.character(spec$biomarker_cols)))
  }
  bio_columns(visits)
}

# biomarker_cols = NULL resolves the survival biomarkers from the spec and
# this visit table; a fitted model passes its stored training resolution and
# training means (impute) so prediction never re-detects or re-centres.
#' @noRd
survival_feature_matrix <- function(subjects, visits, stage, spec = NULL,
                                    biomarker_cols = NULL, impute = NULL) {
  stage <- as.numeric(stage)
  if (length(stage) != nrow(subjects)) {
    stop("stage must contain one landmark value per subject.", call. = FALSE)
  }
  x_base <- base_covariates(
    subjects,
    covariate_cols = if (!is.null(spec)) spec$covariate_cols else NULL
  )
  out <- cbind(stage = stage, x_base)
  biomarkers <- if (is.null(biomarker_cols)) {
    dreg_survival_biomarker_cols(spec, visits)
  } else unique(as.character(biomarker_cols))
  if (length(biomarkers)) {
    current <- current_biomarker_matrix(subjects, visits, biomarkers, impute)
    out <- cbind(out, current)
    attr(out, "impute") <- attr(current, "impute")
  }
  out
}

#' Survival feature map g(stage, history)
#'
#' Builds the feature matrix of the DReg survival layer: the landmark stage
#' (calibrated or recorded age), the subject covariates, and the most recent
#' pre-landmark value of each survival biomarker. Applications use it to fit
#' feature-matched recorded-age comparators that differ from DReg only in the
#' stage coordinate.
#'
#' @param subjects Subject-level data frame.
#' @param visits Visit-level data frame.
#' @param stage Numeric vector of landmark stage values, one per subject.
#' @param data_spec Optional \code{\link{dreg_spec}}.
#' @return Numeric feature matrix with named columns.
#' @export
dreg_features <- function(subjects, visits, stage, data_spec = NULL) {
  inputs <- prepare_dreg_inputs(subjects, visits, data_spec)
  survival_feature_matrix(inputs$subjects, inputs$visits, stage, inputs$spec)
}

#' @noRd
validate_dreg_registration <- function(registration, train_subjects) {
  if (!inherits(registration, "dreg_registration") ||
      is.null(registration$train_stage) || is.null(registration$final_template)) {
    stop("registration must be a fitted dreg_registration object.", call. = FALSE)
  }
  missing_ids <- setdiff(train_subjects$id, registration$train_stage$id)
  if (length(missing_ids)) {
    stop("registration is missing training subject ids.", call. = FALSE)
  }
  registration
}

#' Fit a DReg risk model
#'
#' Registers the training subjects (\code{\link{dreg_register}}), replaces the
#' recorded landmark age by the cross-fitted calibrated age, and fits a
#' survival layer on the calibrated age, the subject covariates, and the
#' current biomarker values: a Cox model (default) or Beran's conditional
#' Kaplan--Meier estimator. No error distribution is assumed: only a range of
#' candidate shifts is needed. To fit another survival layer on the same
#' registration, pass \code{registration = fit$registration}.
#'
#' @param train_subjects Data frame with one row per training subject. With
#'   the default column names it holds \code{id}, the recorded landmark age
#'   \code{A_obs}, the follow-up time from the landmark \code{U}, the event
#'   indicator \code{delta}, and covariates.
#' @param train_visits Data frame with one row per biomarker visit: \code{id},
#'   \code{visit} (position 1, 2, ...), the recorded age at the visit
#'   \code{A_obs_il}, and biomarker columns \code{B1}, \code{B2}, ...
#' @param shift_grid Numeric vector of candidate origin shifts (years).
#' @param seed Integer or NULL, for reproducible folds and multistarts.
#' @param shift_range Length-two range used to build the grid when
#'   \code{shift_grid} is omitted. Defaults to
#'   \code{c(DEFAULT_SHIFT_GRID_MIN, DEFAULT_SHIFT_GRID_MAX)}.
#' @param method Label stored in predictions. Defaults to
#'   \code{"DReg-<kernel>"}, with \code{"-Beran"} appended for the Beran layer.
#' @param registration Optional fitted \code{dreg_registration} to reuse.
#' @param biomarker_kernel \code{"gaussian"} (default), \code{"laplace"}, or
#'   \code{"matern32"}; used when \code{registration} is not supplied.
#' @param data_spec Optional \code{\link{dreg_spec}} for other column names.
#' @param time_scale \code{"residual"} (default) fits the Cox model on time
#'   since the landmark with the calibrated age as a covariate.
#'   \code{"attained"} fits it on attained age with delayed entry at the
#'   calibrated landmark age. Used by the Cox layer only.
#' @param survival_model \code{"cox"} (default) or \code{"beran"}. The Beran
#'   layer is a product-limit estimator of residual survival with Gaussian
#'   weights on the standardized features. It uses the same features as the
#'   Cox layer, which \code{\link{dreg_spec}} can change.
#' @param beran_bandwidth Bandwidth of the Beran weights on the standardized
#'   features. Defaults to \eqn{n^{-1/(d+4)}} for \eqn{n} subjects and
#'   \eqn{d} features.
#' @return An object of class \code{dreg}. Use \code{predict()} for risks,
#'   \code{plot()} for registration diagnostics.
#' @export
#' @examples
#' \donttest{
#' train <- dreg_simulate(120, "mean_moderate", seed = 1)
#' fit <- dreg_fit(train$subjects, train$visits, shift_range = c(-6, 6), seed = 1)
#' fit
#' # Beran layer on the same registration
#' fit_beran <- dreg_fit(train$subjects, train$visits,
#'                       registration = fit$registration, survival_model = "beran")
#' }
dreg_fit <- function(train_subjects, train_visits, shift_grid = NULL, seed = NULL,
                     shift_range = NULL, method = NULL, registration = NULL,
                     biomarker_kernel = NULL, data_spec = NULL,
                     time_scale = c("residual", "attained"),
                     survival_model = c("cox", "beran"), beran_bandwidth = NULL) {
  time_scale <- match.arg(time_scale)
  survival_model <- match.arg(survival_model)
  if (survival_model == "beran" && time_scale == "attained") {
    stop("The Beran layer models time since the landmark; use time_scale = \"residual\".",
         call. = FALSE)
  }
  if (survival_model == "cox" && !is.null(beran_bandwidth)) {
    stop("beran_bandwidth applies only to survival_model = \"beran\".", call. = FALSE)
  }
  if (is.null(data_spec) && !is.null(registration) &&
      !is.null(registration$input_spec)) {
    data_spec <- registration$input_spec
  }
  inputs <- prepare_dreg_inputs(train_subjects, train_visits, data_spec)
  train_subjects <- inputs$subjects
  train_visits <- inputs$visits
  data_spec <- inputs$spec
  check_outcome_columns(train_subjects)
  check_subjects_have_visits(train_subjects, train_visits)
  if (is.null(registration)) {
    registration <- dreg_register(
      train_subjects, train_visits,
      shift_grid = shift_grid, shift_range = shift_range, seed = seed,
      biomarker_kernel = biomarker_kernel, data_spec = data_spec
    )
  } else {
    registration <- validate_dreg_registration(registration, train_subjects)
    if (!is.null(biomarker_kernel) && !identical(
      normalize_biomarker_kernel(biomarker_kernel), registration$biomarker_kernel
    )) {
      stop("The supplied registration and requested biomarker kernel differ.", call. = FALSE)
    }
    if (!is.null(shift_grid) || !is.null(shift_range)) {
      requested_grid <- resolve_dreg_shift_grid(shift_grid, shift_range)
      if (!isTRUE(all.equal(requested_grid, registration$grid))) {
        stop("The supplied registration and requested shift grid differ.", call. = FALSE)
      }
    }
  }
  grid <- registration$grid
  builder <- registration$final_template$biomarker_builder
  if (is.null(method)) {
    method <- dreg_method_label(builder$kernel)
    if (survival_model == "beran") method <- paste0(method, "-Beran")
  }
  # Cross-fitted calibrated stages: a training subject's shift comes from a
  # template fitted on the complementary folds.
  train_stage <- registration$train_stage$S_hat[
    match(train_subjects$id, registration$train_stage$id)
  ]
  survival_biomarkers <- dreg_survival_biomarker_cols(data_spec, train_visits)
  x <- survival_feature_matrix(train_subjects, train_visits, train_stage,
                               data_spec, biomarker_cols = survival_biomarkers)
  risk_fit <- if (survival_model == "beran") {
    fit_beran_risk(train_subjects$U, train_subjects$delta, x, beran_bandwidth)
  } else if (time_scale == "residual") {
    # lambda(u | v) = lambda_0(u) exp(beta'v), v = g(calibrated age, history).
    fit_residual_cox(train_subjects$U, train_subjects$delta, x)
  } else {
    # Attained-age Cox with delayed entry at the calibrated landmark age.
    fit_age_scale_cox(train_subjects, train_stage,
                      x[, setdiff(colnames(x), "stage"), drop = FALSE])
  }
  structure(
    list(
      method = method,
      grid = grid,
      shift_grid = grid,
      shift_range = range(grid),
      biomarker_kernel = list(
        name = builder$kernel,
        characteristic = TRUE,
        bandwidth = builder$bandwidth,
        bandwidth_rule = builder$bandwidth_rule
      ),
      registration = registration,
      train_stage = train_stage,
      fit = risk_fit,
      survival_features = colnames(x),
      survival_biomarkers = survival_biomarkers,
      survival_impute = attr(x, "impute"),
      input_spec = data_spec,
      survival_time_scale = time_scale,
      survival_model = survival_model,
      max_followup = max(train_subjects$U, na.rm = TRUE),
      n_train = nrow(train_subjects),
      n_events = sum(train_subjects$delta == 1, na.rm = TRUE),
      implementation = registration$implementation
    ),
    class = "dreg"
  )
}

#' @noRd
dreg_method_label <- function(kernel) {
  ids <- c(gaussian_rbf = "SILK-Gaussian", laplace_l2 = "SILK-Laplace",
           matern_3_2 = "SILK-Matern32")
  pretty_method(ids[[normalize_biomarker_kernel(kernel)]])
}

#' @noRd
check_outcome_columns <- function(subjects) {
  for (nm in c("U", "delta")) {
    if (!nm %in% names(subjects)) {
      stop("Training subjects need the follow-up time and event columns ",
           "(U and delta, or the names given in dreg_spec()).", call. = FALSE)
    }
  }
  bad <- !is.finite(as.numeric(subjects$U)) | as.numeric(subjects$U) < 0
  if (any(bad)) {
    stop(sum(bad), " training subject(s) have a missing or negative follow-up time.",
         call. = FALSE)
  }
  if (!all(subjects$delta %in% c(0, 1))) {
    stop("The event indicator must be coded 0 (censored) or 1 (event), with no missing values.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Predict absolute risk from a DReg fit
#'
#' Registers the new subjects against the fitted template, computes their
#' calibrated landmark ages, and returns the predicted probability of an event
#' within each horizon after the landmark.
#'
#' @param object A \code{dreg} fit from \code{\link{dreg_fit}}.
#' @param new_subjects Data frame of new subjects (same columns as training;
#'   follow-up and event columns are optional and, when present, are carried
#'   into the output for \code{\link{dreg_evaluate}}).
#' @param new_visits Visit table of the new subjects.
#' @param horizons Prediction horizons in years after the landmark. Defaults
#'   to \code{dreg_opt("PREDICTION_HORIZONS")}.
#' @param fold_id,replicate_id,n_train_setting,time_grid_setting Bookkeeping
#'   labels copied into the output (used by the simulation scripts).
#' @param ... Unused.
#' @return A data frame of class \code{dreg_prediction} with one row per
#'   subject and horizon: \code{subject_id}, calibrated \code{landmark},
#'   \code{horizon}, \code{method}, predicted \code{risk_pred}, and, when
#'   available, \code{time} and \code{status}.
#' @export
predict.dreg <- function(object, new_subjects, new_visits, horizons = NULL,
                         fold_id = 1L, replicate_id = 1L,
                         n_train_setting = NA, time_grid_setting = NA, ...) {
  if (is.null(horizons)) horizons <- dreg_opt("PREDICTION_HORIZONS")
  if (!is.null(object$max_followup) && max(horizons) > object$max_followup) {
    warning("Horizons beyond the longest training follow-up (",
            signif(object$max_followup, 3), " years) extrapolate the survival layer.",
            call. = FALSE)
  }
  data_spec <- object$input_spec
  prepared <- prepare_dreg_inputs(new_subjects, new_visits, data_spec)
  new_subjects <- prepared$subjects
  new_visits <- prepared$visits
  check_subjects_have_visits(new_subjects, new_visits)
  pred_shift <- predict_registration_shift(
    object$registration$final_template, new_visits, object$grid
  )
  stage <- new_subjects$A_obs - pred_shift$e_hat[match(new_subjects$id, pred_shift$id)]
  x <- survival_feature_matrix(new_subjects, new_visits, stage, data_spec,
                               biomarker_cols = object$survival_biomarkers,
                               impute = object$survival_impute)
  if (!is.null(object$survival_features) &&
      !identical(colnames(x), object$survival_features)) {
    stop("Prediction features do not match the fitted survival feature map.",
         call. = FALSE)
  }
  risk <- if (identical(object$survival_model, "beran")) {
    predict_beran_risk(object$fit, x, horizons)
  } else if (identical(object$survival_time_scale, "attained")) {
    predict_age_scale_cox_risk(object$fit, stage,
                               x[, setdiff(colnames(x), "stage"), drop = FALSE], horizons)
  } else {
    predict_residual_cox_risk(object$fit, x, horizons)
  }
  out <- prediction_frame(
    new_subjects,
    landmark = stage,
    horizons = horizons,
    risk_mat = risk,
    context = method_context(
      object$method, fold_id, replicate_id,
      n_train_setting, time_grid_setting
    )
  )
  class(out) <- c("dreg_prediction", "data.frame")
  out
}

#' @export
print.dreg <- function(x, ...) {
  reg <- x$registration
  cat("DReg risk model (", x$method, ")\n", sep = "")
  cat("  Training subjects: ", x$n_train, " (", x$n_events, " events)\n", sep = "")
  print_registration_summary(reg)
  layer <- if (identical(x$survival_model, "beran")) {
    paste0("Beran on time since landmark (bandwidth ", signif(x$fit$bandwidth, 3), ")")
  } else if (identical(x$survival_time_scale, "attained")) {
    "Cox on attained age"
  } else "Cox on time since landmark"
  cat("  Survival layer: ", layer,
      "\n  Features: ", paste(x$survival_features, collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' @export
print.dreg_registration <- function(x, ...) {
  cat("DReg registration\n")
  print_registration_summary(x)
  invisible(x)
}

#' @noRd
print_registration_summary <- function(reg) {
  st <- reg$train_stage
  grid <- reg$grid
  cat("  Biomarker kernel: ", biomarker_kernel_label(reg$biomarker_kernel),
      "; visit positions: ", length(reg$final_template$positions), "\n", sep = "")
  cat("  Candidate shifts: ", signif(min(grid), 3), " to ", signif(max(grid), 3),
      " by ", signif(diff(grid[1:2]), 3), "\n", sep = "")
  cat("  Cross-fitted shifts: mean ", format(mean(st$e_hat), digits = 3),
      ", SD ", format(stats::sd(st$e_hat), digits = 3),
      ", ", round(100 * mean(st$at_boundary %in% TRUE), 1), "% at the grid boundary\n",
      sep = "")
  invisible(NULL)
}
