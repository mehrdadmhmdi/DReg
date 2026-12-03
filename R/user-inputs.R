# user-inputs.R
# User-facing data specification and canonical input adapter.
# =============================================================================

#' Describe the columns and derived features used by DReg
#'
#' DReg operates internally on a small canonical schema, but users do not need
#' to rename their data.  This constructor records the mapping from a user's
#' subject/visit tables to that schema and, optionally, named functions for
#' engineered covariates.  Comparator-specific model formulas do not belong in
#' this object; they are application or simulation code.
#'
#' @param subject_id Subject identifier column in both tables.
#' @param recorded_age Recorded landmark-age column in the subject table.
#' @param event_time Follow-up time column in the subject table.
#' @param event Event indicator column in the subject table.
#' @param visit_number Visit-position column in the visit table.  If NULL,
#'   positions are assigned within subject after sorting by visit_age.
#' @param visit_age Recorded age at a visit.
#' @param visit_lag Time before the recorded landmark.  If NULL, it is derived
#'   from recorded_age and visit_age.
#' @param biomarker_cols Character vector of visit-table biomarker columns.
#'   NULL preserves the package convention of detecting B1, B2, ... columns.
#' @param covariate_cols Character vector of subject-level covariate columns
#'   used by the DReg survival layer.
#' @param survival_biomarkers Character vector of visit-table biomarker columns
#'   whose most recent pre-landmark values enter the survival feature map
#'   g(stage, Hbar).  NULL (default) uses \code{biomarker_cols} (or the
#'   detected biomarker columns), matching the calibrated estimand, which
#'   conditions on the invariant history.  An explicit \code{character(0)}
#'   requests a stage-plus-covariates layer with no biomarker features.
#' @param engineered_covariates Named list of functions.  Each function takes a
#'   data frame and returns one vector; the resulting named column is added to
#'   both tables (subject-level values are propagated to visits).
#' @param template_input_covariates Character vector used by the template-input
#'   kernel.  If omitted with covariate_cols supplied, covariates plus lag are
#'   used.
#' @param template_input_bandwidths Optional named positive numeric vector.
#' @param clock_covariates Character vector used by the longitudinal clock
#'   residualizer.  Defaults to covariate_cols when supplied.
#' @param anchor_covariates Subject-level covariates used by the shift anchor.
#' @param anchor_mode Either "intercept" or "rx".  A user-created
#'   specification defaults to an intercept-only anchor unless columns are
#'   explicitly supplied.
#' @return An object of class \code{dreg_spec}.
#' @export
dreg_spec <- function(
    subject_id = "id", recorded_age = "A_obs", event_time = "U",
    event = "delta", visit_number = "visit", visit_age = "A_obs_il",
    visit_lag = "lag", biomarker_cols = NULL, covariate_cols = NULL,
    survival_biomarkers = NULL, engineered_covariates = NULL,
    template_input_covariates = NULL,
    template_input_bandwidths = NULL, clock_covariates = NULL,
    anchor_covariates = NULL, anchor_mode = NULL) {
  scalar_character <- function(x, name, allow_null = FALSE) {
    if (allow_null && is.null(x)) return(NULL)
    if (!is.character(x) || length(x) != 1L || !nzchar(x)) {
      stop(name, " must be one non-empty character string or NULL.", call. = FALSE)
    }
    x
  }
  character_vector <- function(x, name, allow_null = TRUE) {
    if (is.null(x) && allow_null) return(NULL)
    if (!is.character(x) || any(!nzchar(x)) || anyDuplicated(x)) {
      stop(name, " must be a character vector with unique non-empty names.", call. = FALSE)
    }
    unique(x)
  }

  subject_id <- scalar_character(subject_id, "subject_id")
  recorded_age <- scalar_character(recorded_age, "recorded_age")
  event_time <- scalar_character(event_time, "event_time", allow_null = TRUE)
  event <- scalar_character(event, "event", allow_null = TRUE)
  visit_number <- scalar_character(visit_number, "visit_number", allow_null = TRUE)
  visit_age <- scalar_character(visit_age, "visit_age")
  visit_lag <- scalar_character(visit_lag, "visit_lag", allow_null = TRUE)
  biomarker_cols <- character_vector(biomarker_cols, "biomarker_cols")
  covariate_cols <- character_vector(covariate_cols, "covariate_cols")
  if (!is.null(survival_biomarkers) && !is.character(survival_biomarkers)) {
    stop("survival_biomarkers must be a character vector or NULL.", call. = FALSE)
  }
  if (is.character(survival_biomarkers) && length(survival_biomarkers)) {
    survival_biomarkers <- character_vector(survival_biomarkers, "survival_biomarkers")
  }
  template_input_covariates <- character_vector(
    template_input_covariates, "template_input_covariates"
  )
  clock_covariates <- character_vector(clock_covariates, "clock_covariates")
  anchor_covariates <- character_vector(anchor_covariates, "anchor_covariates")

  if (is.null(engineered_covariates)) engineered_covariates <- list()
  if (!is.list(engineered_covariates) ||
      (length(engineered_covariates) &&
       (is.null(names(engineered_covariates)) ||
        any(!nzchar(names(engineered_covariates))) ||
        anyDuplicated(names(engineered_covariates))))) {
    stop("engineered_covariates must be a named list of functions.", call. = FALSE)
  }
  if (length(engineered_covariates) &&
      !all(vapply(engineered_covariates, is.function, logical(1)))) {
    stop("Each engineered_covariates entry must be a function.", call. = FALSE)
  }

  # A user-created specification is self-contained: omitted survival
  # covariates means an age-only survival layer, not an implicit dependency on
  # the simulation's X1--X4 columns.  The visit lag remains a useful default
  # input for the template kernel.
  if (is.null(covariate_cols)) covariate_cols <- character(0)
  if (is.null(template_input_covariates)) {
    template_input_covariates <- unique(c(covariate_cols, "lag"))
  }
  if (is.null(clock_covariates)) {
    clock_covariates <- covariate_cols
  }
  if (is.null(anchor_mode)) anchor_mode <- if (length(anchor_covariates)) "rx" else "intercept"
  anchor_mode <- match.arg(anchor_mode, c("intercept", "rx"))
  if (identical(anchor_mode, "rx") && !length(anchor_covariates)) {
    stop("anchor_mode='rx' requires anchor_covariates.", call. = FALSE)
  }

  if (!is.null(template_input_bandwidths)) {
    if (is.null(names(template_input_bandwidths)) ||
        any(!nzchar(names(template_input_bandwidths))) ||
        any(!is.finite(as.numeric(template_input_bandwidths))) ||
        any(as.numeric(template_input_bandwidths) <= 0)) {
      stop("template_input_bandwidths must be a named positive numeric vector.", call. = FALSE)
    }
    bw_names <- names(template_input_bandwidths)
    template_input_bandwidths <- as.numeric(template_input_bandwidths)
    names(template_input_bandwidths) <- bw_names
  }

  structure(
    list(
      subject_id = subject_id,
      recorded_age = recorded_age,
      event_time = event_time,
      event = event,
      visit_number = visit_number,
      visit_age = visit_age,
      visit_lag = visit_lag,
      biomarker_cols = biomarker_cols,
      covariate_cols = covariate_cols,
      survival_biomarkers = survival_biomarkers,
      engineered_covariates = engineered_covariates,
      template_input_covariates = template_input_covariates,
      template_input_bandwidths = template_input_bandwidths,
      clock_covariates = clock_covariates,
      anchor_covariates = anchor_covariates,
      anchor_mode = anchor_mode
    ),
    class = "dreg_spec"
  )
}

#' @noRd
validate_dreg_spec <- function(spec) {
  if (is.null(spec)) return(NULL)
  if (inherits(spec, "dreg_spec")) return(spec)
  if (is.list(spec)) return(do.call(dreg_spec, spec))
  stop("data_spec must be created by dreg_spec().", call. = FALSE)
}

#' Adapt user data to the internal DReg schema
#'
#' @param subjects Subject-level data frame.
#' @param visits Visit-level data frame.
#' @param spec A \code{dreg_spec} object.
#' @return A list with normalized \code{subjects}, \code{visits}, and \code{spec}.
#' @keywords internal
#' @export
prepare_dreg_inputs <- function(subjects, visits, spec = NULL) {
  spec <- validate_dreg_spec(spec)
  if (!is.data.frame(subjects) || !is.data.frame(visits)) {
    stop("subjects and visits must both be data frames.", call. = FALSE)
  }
  if (is.null(spec)) {
    check_input_columns(subjects, visits, NULL)
    return(list(subjects = subjects, visits = visits, spec = NULL))
  }
  subject_value <- function(data, source, canonical, required = TRUE) {
    if (is.null(source)) {
      if (required) stop("A source column is required for ", canonical, ".", call. = FALSE)
      return(data)
    }
    if (!source %in% names(data)) {
      if (required) stop("Missing column '", source, "' required for ", canonical, ".", call. = FALSE)
      return(data)
    }
    data[[canonical]] <- data[[source]]
    data
  }
  subjects <- subject_value(subjects, spec$subject_id, "id")
  subjects <- subject_value(subjects, spec$recorded_age, "A_obs")
  subjects <- subject_value(subjects, spec$event_time, "U", required = FALSE)
  subjects <- subject_value(subjects, spec$event, "delta", required = FALSE)
  if (anyDuplicated(as.character(subjects$id))) {
    stop("subject_id must identify exactly one row per subject.", call. = FALSE)
  }

  visits <- subject_value(visits, spec$subject_id, "id")
  visits <- subject_value(visits, spec$visit_age, "A_obs_il")
  if (!is.null(spec$visit_number)) {
    visits <- subject_value(visits, spec$visit_number, "visit")
  } else {
    order_index <- order(visits$id, visits$A_obs_il, seq_len(nrow(visits)))
    sorted <- visits[order_index, , drop = FALSE]
    sorted$visit <- ave(seq_len(nrow(sorted)), sorted$id, FUN = seq_along)
    visits$visit <- sorted$visit[match(seq_len(nrow(visits)), order_index)]
  }
  if (!is.null(spec$visit_lag) && spec$visit_lag %in% names(visits)) {
    visits$lag <- visits[[spec$visit_lag]]
  } else {
    landmark <- stats::setNames(as.numeric(subjects$A_obs), as.character(subjects$id))
    visits$lag <- as.numeric(landmark[as.character(visits$id)]) - as.numeric(visits$A_obs_il)
  }
  if (any(!is.finite(as.numeric(visits$lag)))) {
    stop("visit_lag could not be computed for every visit row.", call. = FALSE)
  }

  # Registration prediction may supply a pseudo subject table holding only the
  # id and the recorded landmark; engineered covariates whose raw inputs are
  # absent there are skipped (strict = FALSE). A genuine fit table -- one that
  # carries the follow-up columns -- keeps the hard error, and the visit table
  # is always strict, so a misconfigured engineered covariate still fails
  # loudly on every fitting path.
  apply_engineered <- function(data, strict = TRUE) {
    if (!length(spec$engineered_covariates)) return(data)
    for (nm in names(spec$engineered_covariates)) {
      value <- tryCatch(
        spec$engineered_covariates[[nm]](data),
        error = function(e) {
          if (strict) {
            stop("Engineered covariate '", nm, "' failed: ", conditionMessage(e), call. = FALSE)
          }
          NULL
        }
      )
      if (is.null(value) || (!strict && length(value) == 0L)) next
      if (length(value) == 1L) value <- rep(value, nrow(data))
      if (length(value) != nrow(data)) {
        if (strict) {
          stop("Engineered covariate '", nm, "' must return one value per row.", call. = FALSE)
        }
        next
      }
      data[[nm]] <- value
    }
    data
  }
  subjects <- apply_engineered(
    subjects,
    strict = all(c("U", "delta") %in% names(subjects))
  )

  # Raw baseline covariates are propagated before evaluating engineered visit
  # features, so a function such as function(d) d$X3^2 - 1 works on both
  # tables.  The remaining derived columns are propagated after evaluation.
  propagate_columns <- function(data, columns) {
    for (nm in unique(columns)) {
      if (!nzchar(nm) || nm %in% names(data) || !nm %in% names(subjects)) next
      data[[nm]] <- subjects[[nm]][match(as.character(data$id), as.character(subjects$id))]
    }
    data
  }
  visits <- propagate_columns(visits, c(
    spec$covariate_cols, spec$clock_covariates, spec$template_input_covariates,
    spec$anchor_covariates,
    setdiff(names(subjects), c("id", "A_obs", "U", "delta"))
  ))
  visits <- apply_engineered(visits)

  # Baseline covariates and engineered subject features are available at every
  # visit.  Copy them by id only when the visit table does not already carry a
  # column with that name.
  propagate <- unique(c(spec$covariate_cols, spec$clock_covariates,
                        spec$template_input_covariates, spec$anchor_covariates,
                        names(spec$engineered_covariates)))
  for (nm in propagate) {
    if (!nzchar(nm) || nm %in% names(visits) || !nm %in% names(subjects)) next
    visits[[nm]] <- subjects[[nm]][match(as.character(visits$id), as.character(subjects$id))]
  }

  requested_biomarkers <- spec$biomarker_cols
  if (!is.null(requested_biomarkers)) {
    missing <- setdiff(requested_biomarkers, names(visits))
    if (length(missing)) stop("Missing biomarker columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (!all(c("id", "visit", "A_obs_il", "lag") %in% names(visits))) {
    stop("The normalized visit table is missing id, visit, A_obs_il, or lag.", call. = FALSE)
  }
  check_input_columns(subjects, visits, spec)
  list(subjects = subjects, visits = visits, spec = spec)
}

# Fail early, naming the column, on missing or non-numeric model inputs. The
# outcome columns are checked by dreg_fit(), since prediction does not need them.
check_input_columns <- function(subjects, visits, spec) {
  for (nm in c("id", "A_obs")) {
    if (!nm %in% names(subjects)) {
      stop("The subject table needs column '", nm,
           "' (or name your columns with dreg_spec()).", call. = FALSE)
    }
  }
  for (nm in c("id", "A_obs_il")) {
    if (!nm %in% names(visits)) {
      stop("The visit table needs column '", nm,
           "' (or name your columns with dreg_spec()).", call. = FALSE)
    }
  }
  biomarkers <- if (!is.null(spec$biomarker_cols)) spec$biomarker_cols else bio_columns(visits)
  check <- function(data, columns, table) {
    for (nm in intersect(unique(columns), names(data))) {
      value <- data[[nm]]
      if (!is.numeric(value) && !is.logical(value)) {
        stop("Column '", nm, "' in the ", table, " table must be numeric; ",
             "code categories as 0/1 indicator columns.", call. = FALSE)
      }
      bad <- sum(!is.finite(as.numeric(value)))
      if (bad) {
        stop("Column '", nm, "' in the ", table, " table has ", bad,
             " missing or non-finite value(s); drop or impute them first.", call. = FALSE)
      }
    }
  }
  check(subjects, c("A_obs", spec$covariate_cols, spec$anchor_covariates), "subject")
  check(visits, c("A_obs_il", biomarkers, spec$template_input_covariates,
                  spec$clock_covariates), "visit")
  invisible(TRUE)
}
