# Scenarios of the simulation study: where the timing signal sits in the biomarker
# distribution, the kind and size of the origin error, and data problems.

#' Scenario definitions of the simulation study
#'
#' Returns the parameter list of each scenario. Every scenario shares the covariate,
#' hazard and censoring model; the entries below say how latent age enters the four
#' biomarkers, how the origin error is drawn and how the visits are observed.
#'
#' @return A named list of parameter lists.
#' @examples
#' names(dreg_scenarios())
#' @md
#' @export
dreg_scenarios <- function() {
  base <- list(
    mean_type = "none", mean_amp = 0,            # "none", "monotone" or "peaked"
    mean_width = 1,                              # multiplies the age scale of the mean curves
    sigma_bio = 1,                               # innovation scale
    scale_kappa = 0, scale_width = 4, scale_markers = c(1L, 2L),
    corr_kappa = 0, corr_width = 3,              # correlation of markers 3 and 4
    skew_kappa = 0, skew_center = 28, skew_width = 3, skew_markers = integer(0),
    marker_df = Inf,                             # t innovations when finite
    eps_type = "normal", eps_sd = 3, eps_mean = 0, eps_shape = 1, eps_df = 3,
    visit_factor = 1, irregular = FALSE, missing_rate = 0,
    weak_marker = 4L)
  set <- function(...) utils::modifyList(base, list(...))
  reference <- set(mean_type = "monotone", mean_amp = 0.1, scale_kappa = 1.2, scale_markers = 1L,
                   corr_kappa = 0.95, skew_kappa = 0.9, skew_markers = 2L)
  ref <- function(...) utils::modifyList(reference, list(...))
  list(
    monotone_mean   = set(mean_type = "monotone", mean_amp = 1),
    peaked_mean     = set(mean_type = "peaked", mean_amp = 1, mean_width = 0.5, sigma_bio = 1.5),
    scale_corr      = set(scale_kappa = 0.8, scale_width = 2, corr_kappa = 0.95, corr_width = 2),
    skewness        = set(skew_kappa = 1, skew_center = 26, skew_width = 2, skew_markers = 1:4),
    mean_shape      = reference,
    no_signal       = set(),
    no_error        = ref(eps_type = "none", eps_sd = 0),
    moderate_error  = ref(eps_sd = 2),
    asymmetric_error = ref(eps_type = "asymmetric", eps_shape = 2),
    heavy_error     = ref(eps_type = "t", eps_df = 3),
    biased_shift    = ref(eps_mean = 4),
    sparse          = ref(visit_factor = 0.5),
    irregular_missing = ref(irregular = TRUE, missing_rate = 0.4),
    heavy_markers   = ref(marker_df = 2.5)
  )
}

.sim_shift <- function(n, par) {
  sd <- par$eps_sd
  e <- switch(par$eps_type,
    none = numeric(n),
    normal = stats::rnorm(n, 0, sd),
    asymmetric = (stats::rgamma(n, shape = par$eps_shape) - par$eps_shape) / sqrt(par$eps_shape) * sd,
    t = stats::rt(n, par$eps_df) * sd / (stats::qt(0.75, par$eps_df) / stats::qnorm(0.75)),
    stop("Unknown eps_type '", par$eps_type, "'.", call. = FALSE))
  e + par$eps_mean
}

.sim_marker_means <- function(a, par) {
  if (par$mean_type == "monotone") {
    w <- par$mean_width
    g <- cbind(2.2 * tanh((a - 28) / (2.5 * w)), -1.8 * tanh((a - 29) / (2 * w)),
               1.5 * tanh((a - 26) / (3 * w)), -1.2 * tanh((a - 27) / (3 * w)))
  } else if (par$mean_type == "peaked") {
    c0 <- c(2.2, -1.8, 1.5, 1.2); w <- c(2, 2.5, 1.5, 3) * par$mean_width
    g <- vapply(1:4, function(r) c0[r] * (2 * exp(-(a - 28)^2 / (2 * w[r]^2)) - 1), numeric(length(a)))
  } else {
    g <- matrix(0, length(a), 4L)
  }
  par$mean_amp * g
}

# Standardized innovations (mean zero, variance one) at true visit ages a.
.sim_innovations <- function(a, par) {
  m <- length(a)
  z <- if (is.finite(par$marker_df)) {
    matrix(stats::rt(m * 4L, par$marker_df), m, 4L) / sqrt(par$marker_df / (par$marker_df - 2))
  } else matrix(stats::rnorm(m * 4L), m, 4L)
  if (par$skew_kappa != 0 && length(par$skew_markers)) {
    u <- par$skew_kappa * tanh((a - par$skew_center) / par$skew_width)
    for (r in par$skew_markers) {
      h <- ifelse(stats::runif(m) < 0.8, 0.5, -2)
      s <- ifelse(stats::runif(m) < (1 + u) / 2, 1, -1)
      z[, r] <- 0.35 * z[, r] + sqrt(1 - 0.35^2) * s * h
    }
  }
  if (par$corr_kappa != 0) {
    rho <- par$corr_kappa * tanh((a - 28) / par$corr_width)
    z[, 4L] <- rho * z[, 3L] + sqrt(1 - rho^2) * z[, 4L]
  }
  if (par$scale_kappa != 0) {
    s <- exp(par$scale_kappa * tanh((a - 28) / par$scale_width))
    z[, par$scale_markers] <- z[, par$scale_markers, drop = FALSE] * s
  }
  z
}

#' Simulate one data set of the simulation study
#'
#' @param n Number of subjects.
#' @param scenario Scenario name (see [dreg_scenarios()]) or a parameter list.
#' @param k Regular number of visits over the `span` years before the landmark.
#' @param seed Random seed.
#' @param params Optional named list overriding scenario parameters.
#' @param span Years of history before the landmark.
#' @return A list with `subjects`, `visits` and the parameter list `params`.
#' @examples
#' dat <- dreg_simulate_scenario(100, "mean_shape", seed = 1)
#' head(dat$visits)
#' @md
#' @export
dreg_simulate_scenario <- function(n, scenario, k = 8L, seed = NULL, params = NULL, span = 6) {
  if (!is.null(seed)) set.seed(seed)
  par <- if (is.list(scenario)) scenario else {
    all <- dreg_scenarios()
    if (!scenario %in% names(all)) stop("Unknown scenario '", scenario, "'.", call. = FALSE)
    all[[scenario]]
  }
  if (length(params)) par <- utils::modifyList(par, params)
  X1 <- stats::rnorm(n); X2 <- stats::rbinom(n, 1L, 0.45); X3 <- stats::rnorm(n); X4 <- stats::rnorm(n)
  A_star <- stats::runif(n, 24, 32)
  eps <- .sim_shift(n, par)
  A_obs <- A_star + eps
  growth <- 0.65
  eta <- 0.08 * X1 + 0.08 * X2 + 0.45 * X3 + 0.40 * X4 + 0.35 * (X3^2 - 1)
  D_star <- log1p(stats::rexp(n) * growth / 0.00648 * exp(-eta - growth * (A_star - 28))) / growth
  G_star <- stats::rexp(n, rate = 0.045)
  subjects <- data.frame(id = seq_len(n), X1 = X1, X2 = X2, X3 = X3, X4 = X4, X3_sq = X3^2 - 1,
                         A_star = A_star, eps = eps, A_obs = A_obs, D_star = D_star, G_star = G_star,
                         T_obs = A_obs + D_star, C_obs = A_obs + G_star,
                         U = pmin(D_star, G_star), delta = as.integer(D_star <= G_star))

  m <- max(2L, as.integer(round(k * par$visit_factor)))
  lag <- matrix(seq(span, 0, length.out = m), n, m, byrow = TRUE)
  keep <- matrix(TRUE, n, m)
  if (isTRUE(par$irregular)) {
    lag[, -m] <- t(apply(matrix(stats::runif(n * (m - 1L), 0, span), n), 1L, sort, decreasing = TRUE))
  }
  if (par$missing_rate > 0) {
    keep[, -m] <- stats::runif(n * (m - 1L)) > par$missing_rate
    none <- which(rowSums(keep) < 2L)
    if (length(none)) keep[cbind(none, sample.int(m - 1L, length(none), replace = TRUE))] <- TRUE
  }
  sid <- rep(seq_len(n), each = m)
  lag_v <- as.vector(t(lag)); keep_v <- as.vector(t(keep))
  a <- A_star[sid] - lag_v
  B <- .sim_marker_means(a, par) + par$sigma_bio * .sim_innovations(a, par) +
    (0.10 * X1 + 0.10 * X2 + 0.70 * X3 + 0.60 * X4)[sid]
  B[, 1L] <- B[, 1L] + 0.80 * (X3^2 - 1)[sid]
  colnames(B) <- paste0("B", 1:4)
  visits <- data.frame(id = sid, visit = rep(seq_len(m), n), lag = lag_v, A_star_il = a,
                       A_obs_il = a + eps[sid], X1 = X1[sid], X2 = X2[sid], X3 = X3[sid], X4 = X4[sid],
                       X3_sq = (X3^2 - 1)[sid], B)
  visits <- visits[keep_v, , drop = FALSE]
  rownames(visits) <- NULL
  list(subjects = subjects, visits = visits, params = par)
}
