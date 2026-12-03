#' DReg: distributional registration for survival prediction under
#' origin-time error
#'
#' When the recorded start of a disease process (seroconversion, diagnosis,
#' exposure) is off by an unknown, subject-specific amount, risk models that
#' use the recorded age inherit that error. DReg estimates each subject's
#' origin shift by aligning the subject's biomarker history with a kernel mean
#' embedding template, then fits the survival model on the calibrated age.
#'
#' Main functions: \code{\link{dreg_fit}} (fit), \code{predict()} (absolute
#' risk or shifts), \code{\link{dreg_evaluate}} (IPCW AUC, Brier,
#' calibration), \code{plot()} and \code{\link{dreg_profiles}} (diagnostics),
#' \code{\link{dreg_spec}} (column names), \code{\link{dreg_simulate}} (toy
#' data) and \code{\link{dreg_options}} (tuning).
#'
#' @keywords internal
#' @import survival
#' @importFrom stats aggregate as.formula coef glm binomial lm optim rnorm
#'   rbinom runif rexp rt rchisq sd setNames quantile qlogis predict ave
#' @importFrom grDevices pdf dev.off
#' @importFrom graphics par plot
#' @importFrom rlang .data
#' @importFrom utils read.csv write.csv
"_PACKAGE"
