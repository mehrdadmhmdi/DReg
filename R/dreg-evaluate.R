# =============================================================================
# dreg-evaluate.R
# Censoring-aware evaluation of DReg (or any) risk predictions
# =============================================================================

# Kaplan--Meier survivor function of the censoring time, G(t) or G(t-).
censoring_survival <- function(time, status) {
  fit <- survival::survfit(survival::Surv(time, 1L - status) ~ 1)
  function(t, left_limit = FALSE) {
    index <- findInterval(t, fit$time, left.open = isTRUE(left_limit))
    pmax(c(1, fit$surv)[index + 1L], 1e-6)
  }
}

# Horizon-specific IPCW outcome and weight. Events before h get 1/G(T-),
# subjects still event-free at h get 1/G(h), subjects censored before h get 0.
ipcw_outcome <- function(time, status, horizon, G) {
  y <- rep(NA_real_, length(time))
  w <- rep(0, length(time))
  case <- status == 1L & time <= horizon
  control <- time > horizon
  y[case] <- 1
  w[case] <- 1 / G(time[case], left_limit = TRUE)
  y[control] <- 0
  w[control] <- 1 / G(rep(horizon, sum(control)))
  list(y = y, w = w)
}

weighted_auc <- function(y, p, w) {
  keep <- is.finite(y) & is.finite(p) & w > 0
  y <- y[keep]; p <- p[keep]; w <- w[keep]
  if (length(unique(y)) < 2L) return(NA_real_)
  pc <- p[y == 1]; p0 <- p[y == 0]
  wc <- w[y == 1]; w0 <- w[y == 0]
  cmp <- outer(pc, p0, "-")
  sum(outer(wc, w0) * ((cmp > 0) + 0.5 * (cmp == 0))) / (sum(wc) * sum(w0))
}

weighted_calibration <- function(y, p, w) {
  keep <- is.finite(y) & is.finite(p) & w > 0
  y <- y[keep]; p <- clip_probability(p[keep]); w <- w[keep]
  out <- c(calibration_intercept = NA_real_, calibration_slope = NA_real_,
           calibration_in_large = NA_real_)
  if (!length(y)) return(out)
  out[["calibration_in_large"]] <- stats::weighted.mean(y, w) - stats::weighted.mean(p, w)
  if (length(unique(y)) < 2L) return(out)
  lp <- stats::qlogis(p)
  slope <- tryCatch(suppressWarnings(
    stats::glm(y ~ lp, family = stats::quasibinomial(), weights = w)), error = function(e) NULL)
  icpt <- tryCatch(suppressWarnings(
    stats::glm(y ~ 1, family = stats::quasibinomial(), weights = w, offset = lp)),
    error = function(e) NULL)
  if (!is.null(slope)) out[["calibration_slope"]] <- unname(stats::coef(slope)[2L])
  if (!is.null(icpt)) out[["calibration_intercept"]] <- unname(stats::coef(icpt)[1L])
  out
}

#' Evaluate risk predictions on censored data
#'
#' Computes, for every method and horizon, the inverse-probability-of-censoring
#' weighted (IPCW) time-dependent AUC, the self-normalized IPCW Brier score,
#' and the weighted calibration intercept and slope. Censoring weights come
#' from the Kaplan--Meier estimate of the censoring distribution of the
#' evaluated subjects: an event before the horizon gets weight
#' \eqn{1/\hat G(T-)}, a subject still event-free at the horizon gets
#' \eqn{1/\hat G(h)}, and a subject censored before the horizon gets 0.
#'
#' @param pred Prediction frame from \code{predict()} on a \code{dreg} fit, or
#'   several such frames bound with \code{rbind()}. Must contain
#'   \code{subject_id}, \code{method}, \code{horizon}, \code{risk_pred}, and
#'   either \code{time}/\code{status} or \code{event_within_horizon}.
#' @param n_bins Number of risk groups used for the calibration curve.
#' @param weighting \code{"auto"} uses IPCW when \code{time} and
#'   \code{status} are present and known outcome labels otherwise.
#'   \code{"known"} uses \code{event_within_horizon} (simulated data with
#'   latent event times), as in the simulation study.
#' @return An object of class \code{dreg_evaluation}: a list with
#'   \code{metrics} (one row per method and horizon), \code{summary} (one row
#'   per method: mean AUC and integrated Brier score) and \code{calibration}
#'   (observed versus predicted risk by risk group).
#' @export
dreg_evaluate <- function(pred, n_bins = 5L, weighting = c("auto", "ipcw", "known")) {
  weighting <- match.arg(weighting)
  pred <- as.data.frame(pred)
  need <- c("subject_id", "method", "horizon", "risk_pred")
  if (length(setdiff(need, names(pred)))) {
    stop("pred is missing: ", paste(setdiff(need, names(pred)), collapse = ", "), call. = FALSE)
  }
  has_followup <- all(c("time", "status") %in% names(pred)) && any(is.finite(pred$time))
  has_labels <- "event_within_horizon" %in% names(pred) &&
    !all(is.na(pred$event_within_horizon))
  censored_data <- switch(weighting, auto = has_followup, ipcw = TRUE, known = FALSE)
  if (censored_data && !has_followup) {
    stop("IPCW evaluation needs the follow-up columns time and status in pred.", call. = FALSE)
  }
  if (!censored_data && !has_labels) {
    stop("pred needs time/status (censored data) or event_within_horizon.", call. = FALSE)
  }
  G <- NULL
  if (censored_data) {
    outcome <- unique(pred[is.finite(pred$time), c("subject_id", "time", "status")])
    G <- censoring_survival(outcome$time, as.integer(outcome$status))
  }
  metrics <- list()
  calibration <- list()
  for (m in unique(pred$method)) for (h in sort(unique(pred$horizon))) {
    z <- pred[pred$method == m & pred$horizon == h, , drop = FALSE]
    if (censored_data) {
      o <- ipcw_outcome(z$time, as.integer(z$status), h, G)
    } else {
      o <- list(y = as.numeric(z$event_within_horizon),
                w = as.numeric(is.finite(z$event_within_horizon)))
    }
    ok <- o$w > 0 & is.finite(o$y)
    y <- o$y[ok]; w <- o$w[ok]; p <- z$risk_pred[ok]
    cal <- weighted_calibration(y, p, w)
    metrics[[length(metrics) + 1L]] <- data.frame(
      method = m, horizon = h, n = sum(ok), n_events = sum(y == 1),
      auc = weighted_auc(y, p, w),
      brier = if (length(y)) stats::weighted.mean((y - p)^2, w) else NA_real_,
      calibration_intercept = cal[["calibration_intercept"]],
      calibration_slope = cal[["calibration_slope"]],
      calibration_in_large = cal[["calibration_in_large"]],
      stringsAsFactors = FALSE
    )
    if (length(y) >= n_bins) {
      bin <- cut(rank(p, ties.method = "first"), n_bins, labels = FALSE)
      calibration[[length(calibration) + 1L]] <- data.frame(
        method = m, horizon = h, group = seq_len(n_bins),
        predicted = as.numeric(tapply(seq_along(p), bin, function(i) stats::weighted.mean(p[i], w[i]))),
        observed = as.numeric(tapply(seq_along(p), bin, function(i) stats::weighted.mean(y[i], w[i]))),
        stringsAsFactors = FALSE
      )
    }
  }
  metrics <- do.call(rbind, metrics)
  summary <- do.call(rbind, lapply(split(metrics, metrics$method), function(z) {
    z <- z[order(z$horizon), ]
    data.frame(
      method = z$method[1], mean_auc = mean(z$auc, na.rm = TRUE),
      mean_brier = mean(z$brier, na.rm = TRUE),
      integrated_brier = if (nrow(z) > 1L) trapz(z$horizon, z$brier) / diff(range(z$horizon)) else z$brier,
      stringsAsFactors = FALSE
    )
  }))
  rownames(summary) <- NULL
  structure(
    list(metrics = metrics, summary = summary,
         calibration = do.call(rbind, calibration),
         weighting = if (censored_data) "ipcw_km" else "known_outcome"),
    class = "dreg_evaluation"
  )
}

#' @export
print.dreg_evaluation <- function(x, ...) {
  cat("DReg evaluation (", x$weighting, ")\n\n", sep = "")
  print(x$summary, row.names = FALSE, digits = 4)
  invisible(x)
}
