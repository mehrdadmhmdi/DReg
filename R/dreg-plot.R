# =============================================================================
# dreg-plot.R
# ggplot2 displays for fitted models, profiles, predictions and evaluations
# =============================================================================

#' Plot registration diagnostics of a fitted DReg model
#'
#' @param x A \code{dreg} fit (or a \code{dreg_registration}).
#' @param type \code{"shifts"}: histogram of the cross-fitted training shifts,
#'   with grid-boundary shifts highlighted. \code{"ages"}: calibrated versus
#'   recorded landmark age. \code{"gap"}: distribution of the alignment gap
#'   (profile-loss increase one year away from the minimizer); small gaps flag
#'   weakly identified shifts.
#' @param ... Unused.
#' @return A ggplot object.
#' @export
plot.dreg <- function(x, type = c("shifts", "ages", "gap"), ...) {
  type <- match.arg(type)
  reg <- if (inherits(x, "dreg_registration")) x else x$registration
  d <- reg$train_stage
  d$recorded <- d$S_hat + d$e_hat
  d$boundary <- ifelse(d$at_boundary %in% TRUE, "at grid boundary", "interior")
  base <- theme_dreg(base_size = 12)
  switch(type,
    shifts = ggplot2::ggplot(d, ggplot2::aes(.data$e_hat, fill = .data$boundary)) +
      ggplot2::geom_histogram(bins = 30, colour = "white") +
      ggplot2::scale_fill_manual(values = c(`interior` = dreg_opt("UIUC_BLUE"),
                                            `at grid boundary` = dreg_opt("UIUC_ORANGE"))) +
      ggplot2::labs(x = "Cross-fitted origin shift (years)", y = "Subjects", fill = NULL,
                    title = "Estimated origin shifts") + base,
    ages = ggplot2::ggplot(d, ggplot2::aes(.data$recorded, .data$S_hat)) +
      ggplot2::geom_abline(linetype = 2, colour = "grey50") +
      ggplot2::geom_point(alpha = 0.5, colour = dreg_opt("UIUC_BLUE")) +
      ggplot2::labs(x = "Recorded landmark age", y = "Calibrated landmark age",
                    title = "Calibrated versus recorded age") + base,
    gap = ggplot2::ggplot(d, ggplot2::aes(.data$gap_q1)) +
      ggplot2::geom_histogram(bins = 30, fill = dreg_opt("UIUC_BLUE"), colour = "white") +
      ggplot2::labs(x = "Alignment gap at 1 year (profile-loss units)", y = "Subjects",
                    title = "Shift identifiability") + base
  )
}

#' @export
plot.dreg_registration <- function(x, ...) plot.dreg(x, ...)

#' Registration profiles of new subjects
#'
#' Evaluates each subject's profile loss \eqn{e \mapsto L(e)} over the shift
#' grid under the fitted template. Flat profiles or several near-minima mean
#' the biomarker history does not pin down the origin shift.
#'
#' @param object A \code{dreg} fit or \code{dreg_registration}.
#' @param new_visits Visit table of the subjects to profile.
#' @param new_subjects Optional subject table (needed when visit lags are
#'   derived from the recorded landmark age).
#' @param ids Optional subject ids to keep (default: first six).
#' @return Data frame of class \code{dreg_profiles} with columns \code{id},
#'   \code{shift}, \code{loss}, and \code{e_hat} (the selected shift).
#' @export
dreg_profiles <- function(object, new_visits, new_subjects = NULL, ids = NULL) {
  reg <- if (inherits(object, "dreg_registration")) object else object$registration
  visits <- registration_visits(reg, new_visits, new_subjects)
  if (is.null(ids)) ids <- utils::head(sort(unique(visits$id)), 6L)
  visits <- visits[visits$id %in% ids, , drop = FALSE]
  if (!nrow(visits)) stop("None of the requested ids have visits.", call. = FALSE)
  loss <- loss_grid_from_template(reg$final_template, visits, reg$grid)
  est <- predict_registration_shift(reg$final_template, visits, reg$grid)
  subject_ids <- sort(unique(visits$id))
  out <- data.frame(
    id = rep(subject_ids, times = length(reg$grid)),
    shift = rep(reg$grid, each = length(subject_ids)),
    loss = as.vector(loss),
    stringsAsFactors = FALSE
  )
  out$e_hat <- est$e_hat[match(out$id, est$id)]
  structure(out, class = c("dreg_profiles", "data.frame"))
}

#' @export
plot.dreg_profiles <- function(x, ...) {
  x <- as.data.frame(x)
  marks <- unique(x[, c("id", "e_hat")])
  ggplot2::ggplot(x, ggplot2::aes(.data$shift, .data$loss)) +
    ggplot2::geom_line(colour = dreg_opt("UIUC_BLUE")) +
    ggplot2::geom_vline(data = marks, ggplot2::aes(xintercept = .data$e_hat),
                        colour = dreg_opt("UIUC_ORANGE"), linetype = 2) +
    ggplot2::facet_wrap(~id, scales = "free_y",
                        labeller = ggplot2::labeller(id = function(v) paste("Subject", v))) +
    ggplot2::labs(x = "Candidate origin shift (years)", y = "Registration loss",
                  title = "Registration profiles", subtitle = "Dashed line: selected shift") +
    theme_dreg(base_size = 12)
}

#' Plot predicted risk curves
#'
#' @param x Prediction frame returned by \code{predict()} on a \code{dreg} fit.
#' @param ids Subject ids to draw (default: first eight).
#' @param ... Unused.
#' @return A ggplot object.
#' @export
plot.dreg_prediction <- function(x, ids = NULL, ...) {
  x <- as.data.frame(x)
  if (is.null(ids)) ids <- utils::head(unique(x$subject_id), 8L)
  x <- x[x$subject_id %in% ids, , drop = FALSE]
  x$subject <- factor(x$subject_id)
  ggplot2::ggplot(x, ggplot2::aes(.data$horizon, .data$risk_pred, colour = .data$subject)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(x = "Years after landmark", y = "Predicted event risk",
                  colour = "Subject", title = "Predicted risk by horizon") +
    theme_dreg(base_size = 12)
}

#' Plot an evaluation of risk predictions
#'
#' @param x Object from \code{dreg_evaluate()}.
#' @param type \code{"auc"}, \code{"brier"}, or \code{"calibration"}.
#' @param ... Unused.
#' @return A ggplot object.
#' @export
plot.dreg_evaluation <- function(x, type = c("auc", "brier", "calibration"), ...) {
  type <- match.arg(type)
  base <- theme_dreg(base_size = 12)
  if (type == "calibration") {
    if (is.null(x$calibration)) stop("No calibration groups were computed.", call. = FALSE)
    return(
      ggplot2::ggplot(x$calibration, ggplot2::aes(.data$predicted, .data$observed,
                                                  colour = .data$method)) +
        ggplot2::geom_abline(linetype = 2, colour = "grey50") +
        ggplot2::geom_line() + ggplot2::geom_point() +
        ggplot2::facet_wrap(~horizon, labeller = ggplot2::label_both) +
        ggplot2::labs(x = "Mean predicted risk", y = "Observed risk",
                      colour = "Method", title = "Calibration by risk group") + base
    )
  }
  ggplot2::ggplot(x$metrics, ggplot2::aes(.data$horizon, .data[[type]], colour = .data$method)) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
    ggplot2::labs(x = "Horizon (years after landmark)",
                  y = if (type == "auc") "Time-dependent AUC" else "Brier score",
                  colour = "Method", title = if (type == "auc") "Discrimination" else "Prediction error") +
    base
}
