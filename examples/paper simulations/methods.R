# Prediction procedures of the simulation study. Every procedure returns a matrix of
# predicted risks (test subjects x horizons) for the horizons in HORIZONS (years after
# the landmark).
suppressPackageStartupMessages({library(survival); library(nlme)})
HORIZONS <- 1:4
BASE <- c("X1", "X2", "X3", "X4", "X3_sq")
MARKERS <- paste0("B", 1:4)
JM_CLOCK <- 10          # landmark position on the joint-model clock

step_eval <- function(t, y, x, before = 0) vapply(x, function(u) { k <- sum(t <= u); if (k == 0L) before else y[k] }, 0)

score_risk <- function(risk, D) {
  y <- outer(D, HORIZONS, "<=")
  auc <- vapply(seq_along(HORIZONS), function(j) {
    k <- sum(y[, j]); n <- nrow(y)
    if (k == 0L || k == n) return(NA_real_)
    (sum(rank(risk[, j])[y[, j]]) - k * (k + 1) / 2) / (k * (n - k))
  }, 0)
  bs <- colMeans((risk - y)^2)
  c(auc = mean(auc, na.rm = TRUE), ibs = sum(bs * c(1, 2, 2, 1)) / 6)
}

standardize <- function(xtr, xte) {
  xtr <- as.matrix(xtr); xte <- as.matrix(xte)
  keep <- apply(xtr, 2L, stats::sd) > 1e-10
  xtr <- xtr[, keep, drop = FALSE]; xte <- xte[, keep, drop = FALSE]
  ce <- colMeans(xtr); sc <- apply(xtr, 2L, stats::sd)
  list(tr = as.data.frame(sweep(sweep(xtr, 2L, ce), 2L, sc, "/")), te = as.data.frame(sweep(sweep(xte, 2L, ce), 2L, sc, "/")))
}

km_risk <- function(tr, n) {
  f <- survfit(Surv(U, delta) ~ 1, data = tr)
  matrix(1 - step_eval(f$time, f$surv, HORIZONS, before = 1), n, length(HORIZONS), byrow = TRUE)
}

# Cox model on time since the landmark (Breslow) with the columns of x.
cox_risk <- function(tr, xtr, xte) {
  x <- standardize(xtr, xte)
  if (!ncol(x$tr)) return(km_risk(tr, nrow(xte)))
  fit <- coxph(Surv(U, delta) ~ ., data = cbind(tr[, c("U", "delta")], x$tr), ties = "breslow")
  if (anyNA(stats::coef(fit))) {                           # collinear columns: refit without them
    x$tr <- x$tr[, !is.na(stats::coef(fit)), drop = FALSE]; x$te <- x$te[, names(x$tr), drop = FALSE]
    if (!ncol(x$tr)) return(km_risk(tr, nrow(xte)))
    fit <- coxph(Surv(U, delta) ~ ., data = cbind(tr[, c("U", "delta")], x$tr), ties = "breslow")
  }
  lp <- as.numeric(predict(fit, newdata = x$te, type = "lp", reference = "zero"))
  bh <- basehaz(fit, centered = FALSE)
  1 - exp(-outer(exp(lp), step_eval(bh$time, bh$hazard, HORIZONS)))
}

age_cox <- function(tr, te, age_tr, age_te) cox_risk(tr, cbind(age = age_tr, tr[, BASE]), cbind(age = age_te, te[, BASE]))

# Beran's conditional Kaplan-Meier estimator: Gaussian kernel on the standardized age,
# bandwidth n^(-1/5).
beran_risk <- function(tr, x_tr, x_te) {
  n <- nrow(tr); mu <- mean(x_tr); s <- stats::sd(x_tr)
  if (!is.finite(s) || s < 1e-10) return(km_risk(tr, length(x_te)))
  ztr <- (x_tr - mu) / s; zte <- (x_te - mu) / s
  ev <- sort(unique(tr$U[tr$delta == 1L & tr$U <= max(HORIZONS)]))
  w <- exp(-0.5 * outer(zte, ztr, "-")^2 / n^(-0.4))
  at_risk <- outer(ev, tr$U, "<=") * 1; died <- outer(ev, tr$U, "==") * rep(tr$delta, each = length(ev))
  haz <- (w %*% t(died)) / pmax(w %*% t(at_risk), 1e-300)
  surv <- t(apply(1 - haz, 1L, cumprod))
  if (length(ev) == 1L) surv <- matrix(surv, ncol = 1L)
  1 - t(apply(surv, 1L, function(sv) step_eval(ev, sv, HORIZONS, before = 1)))
}

# ---------------------------------------------------------------- history features
latest_mean_slope <- function(s, v, markers) {
  out <- lapply(markers, function(mk) {
    t(vapply(s$id, function(k) {
      sv <- v[v$id == k & is.finite(v[[mk]]), , drop = FALSE]
      tt <- sv$A_obs_il - s$A_obs[match(k, s$id)]
      slope <- if (nrow(sv) >= 2L && stats::var(tt) > 0) stats::cov(tt, sv[[mk]]) / stats::var(tt) else 0
      c(sv[[mk]][which.max(sv$A_obs_il)], mean(sv[[mk]]), slope)
    }, numeric(3)))
  })
  x <- do.call(cbind, out)
  colnames(x) <- as.vector(outer(c("last", "mean", "slope"), markers, paste, sep = "_"))
  x
}

# Mixed-model landmarking: for each marker a linear mixed model in recorded visit age with
# the baseline terms and a random intercept and slope; the landmark prediction and the
# subject-specific slope enter the Cox model.
mmlm_features <- function(tr, vtr, te, vte, markers) {
  centre <- mean(vtr$A_obs_il)
  ctrl <- lmeControl(maxIter = 100, msMaxIter = 100, niterEM = 50, returnObject = TRUE)
  feats <- function(fit, s, v, mk) {
    if (is.null(fit)) return(latest_mean_slope(s, v, mk)[, c(1L, 3L), drop = FALSE])
    beta <- fixef(fit); Dm <- as.matrix(getVarCov(fit, type = "random.effects")); s2 <- fit$sigma^2
    q <- ncol(Dm)
    t(vapply(seq_len(nrow(s)), function(i) {
      sv <- v[v$id == s$id[i] & is.finite(v[[mk]]), , drop = FALSE]
      tc <- sv$A_obs_il - centre
      Xf <- cbind(1, tc, as.matrix(sv[, BASE, drop = FALSE])); Z <- if (q == 2L) cbind(1, tc) else matrix(1, nrow(sv), 1L)
      b <- Dm %*% t(Z) %*% solve(Z %*% Dm %*% t(Z) + diag(s2, nrow(Z)), sv[[mk]] - Xf %*% beta)
      tl <- s$A_obs[i] - centre
      c(sum(c(1, tl, unlist(s[i, BASE])) * beta) + b[1L] + (if (q == 2L) b[2L] * tl else 0), beta[2L] + (if (q == 2L) b[2L] else 0))
    }, numeric(2)))
  }
  ftr <- fte <- NULL
  for (mk in markers) {
    d <- vtr[is.finite(vtr[[mk]]), , drop = FALSE]; d$tc <- d$A_obs_il - centre; d$y <- d[[mk]]
    fit <- tryCatch(suppressWarnings(lme(y ~ tc + X1 + X2 + X3 + X4 + X3_sq, random = ~ tc | id, data = d, control = ctrl)),
                    error = function(e) tryCatch(suppressWarnings(lme(y ~ tc + X1 + X2 + X3 + X4 + X3_sq, random = ~ 1 | id, data = d, control = ctrl)),
                                                 error = function(e) NULL))
    a <- feats(fit, tr, vtr, mk); b <- feats(fit, te, vte, mk)
    colnames(a) <- colnames(b) <- paste(c("value", "slope"), mk, sep = "_")
    ftr <- cbind(ftr, a); fte <- cbind(fte, b)
  }
  list(tr = ftr, te = fte)
}

mmlm_risk <- function(tr, vtr, te, vte, markers) {
  f <- mmlm_features(tr, vtr, te, vte, markers)
  cox_risk(tr, cbind(age = tr$A_obs, tr[, BASE], f$tr), cbind(age = te$A_obs, te[, BASE], f$te))
}

# Joint model (JMbayes2): one linear mixed submodel per marker, current-value association,
# recorded landmark age and the baseline terms in the survival submodel. Time is measured
# on a clock on which every landmark is at JM_CLOCK.
jm_risk <- function(tr, vtr, te, vte, markers, n_iter = 1000L, n_burnin = 500L, n_samples = 200L, chunk = 50L) {
  suppressPackageStartupMessages(library(JMbayes2))
  a0 <- mean(tr$A_obs)                                     # recorded age enters centred, for a stable sampler
  clock <- function(v, s) { v$time <- v$A_obs_il - s$A_obs[match(v$id, s$id)] + JM_CLOCK; v$A_obs <- s$A_obs[match(v$id, s$id)] - a0; v }
  vtr <- clock(vtr, tr); vte <- clock(vte, te)
  vtr$id <- factor(vtr$id)
  ev <- data.frame(id = factor(tr$id, levels = levels(vtr$id)), Y_obs = JM_CLOCK + tr$U, status = tr$delta, A_obs = tr$A_obs - a0, tr[, BASE])
  ctrl <- lmeControl(maxIter = 100, msMaxIter = 100, niterEM = 50, returnObject = TRUE)
  lmes <- lapply(markers, function(mk) {
    f <- stats::as.formula(paste(mk, "~ time + A_obs + X1 + X2 + X3 + X4 + X3_sq"))
    d <- vtr[is.finite(vtr[[mk]]), , drop = FALSE]
    # fallbacks: uncorrelated random intercept and slope, then (several markers only) a random intercept
    tryCatch(suppressWarnings(lme(f, random = ~ time | id, data = d, control = ctrl)),
             error = function(e) tryCatch(suppressWarnings(lme(f, random = list(id = pdDiag(~ time)), data = d, control = ctrl)),
                                          error = function(e) suppressWarnings(lme(f, random = ~ 1 | id, data = d, control = ctrl))))
  })
  cox <- coxph(Surv(Y_obs, status) ~ A_obs + X1 + X2 + X3 + X4 + X3_sq, data = ev, x = TRUE)
  fit <- jm(cox, lmes, time_var = "time", n_chains = 1L, n_iter = n_iter, n_burnin = n_burnin)
  target <- JM_CLOCK + HORIZONS
  vte$Y_obs <- JM_CLOCK; vte$status <- 0
  risk <- matrix(NA_real_, nrow(te), length(HORIZONS))
  groups <- split(seq_len(nrow(te)), ceiling(seq_len(nrow(te)) / chunk))
  for (g in groups) {
    nd <- vte[vte$id %in% te$id[g], , drop = FALSE]
    nd <- nd[order(nd$id, nd$time), , drop = FALSE]; nd$id <- factor(nd$id)
    pred <- predict(fit, newdata = nd, process = "event", times = target,
                    control = list(cores = 1L, n_samples = n_samples, use_Y = TRUE, return_newdata = TRUE))
    df <- if (is.data.frame(pred)) pred else pred[vapply(pred, is.data.frame, logical(1))][[1L]]
    tcol <- intersect(c("time", "times", "Time", "Y_obs"), names(df))[1L]
    for (i in g) {
      z <- df[as.character(df$id) == as.character(te$id[i]), , drop = FALSE]
      ok <- is.finite(z[[tcol]]) & is.finite(z$pred_CIF)
      risk[i, ] <- stats::approx(z[[tcol]][ok], z$pred_CIF[ok], xout = target, rule = 2, ties = mean)$y
    }
  }
  risk
}

learner_design <- function(tr, vtr, te, vte) {
  standardize(cbind(landmark_age = tr$A_obs, tr[, BASE], latest_mean_slope(tr, vtr, MARKERS)),
              cbind(landmark_age = te$A_obs, te[, BASE], latest_mean_slope(te, vte, MARKERS)))
}

forest_risk <- function(tr, x, seed) {
  fit <- ranger::ranger(Surv(time, status) ~ ., data = data.frame(time = tr$U, status = tr$delta, x$tr), num.trees = 300L,
                        min.node.size = 15L, seed = seed, num.threads = 1L, respect.unordered.factors = "order")
  pred <- predict(fit, data = x$te)
  t(apply(pred$survival, 1L, function(sv) 1 - step_eval(pred$unique.death.times, sv, HORIZONS, before = 1)))
}

deepsurv_risk <- function(tr, x, seed) {
  if ("set_seed" %in% getNamespaceExports("survivalmodels")) survivalmodels::set_seed(seed)
  fit <- survivalmodels::deepsurv(Surv(time, status) ~ ., data = data.frame(time = tr$U, status = tr$delta, x$tr), frac = 0.20,
                                  num_nodes = c(32L, 16L), dropout = 0.10, early_stopping = TRUE, best_weights = TRUE,
                                  patience = 10L, epochs = 80L, batch_size = 128L, device = "cpu", num_workers = 0L, verbose = FALSE)
  pred <- function(newx) {
    s <- as.matrix(predict(fit, newdata = newx, type = "survival"))
    if (nrow(s) != nrow(newx) && ncol(s) == nrow(newx)) s <- t(s)
    s
  }
  surv <- tryCatch(pred(x$te), error = function(e) NULL)
  # Fallback, used only when the prediction is not finite: a test subject whose features lie far outside
  # the training range (for example a slope from two nearly simultaneous visits) can overflow the network's
  # exponential. Predict again with the test features clipped to the training range.
  if (is.null(surv) || !all(is.finite(surv))) {
    lo <- vapply(x$tr, min, 0); hi <- vapply(x$tr, max, 0)
    xc <- as.data.frame(mapply(function(v, a, b) pmin(pmax(v, a), b), x$te, lo, hi, SIMPLIFY = FALSE))
    surv <- pred(xc)
  }
  tt <- suppressWarnings(as.numeric(colnames(surv)))
  t(apply(surv, 1L, function(sv) 1 - step_eval(tt, sv, HORIZONS, before = 1)))
}

ALL_METHODS <- c("DReg.Gaussian", "DReg.Laplace", "DReg.Matern", "Recorded Cox", "Oracle Cox", "MMLM full", "MMLM.mis",
                 "JM full", "JM.mis", "Forest", "DeepSurv", "Rec. Beran", "Orc. Beran")
FAST_METHODS <- c("DReg.Gaussian", "Recorded Cox", "Oracle Cox", "MMLM full", "JM full", "Forest")

# One replicate: simulate, fit every requested procedure, score on the test sample.
run_replicate <- function(scenario, rep, n_train = 400L, n_test = 1000L, k = 8L, params = NULL, methods = ALL_METHODS,
                          seed = NULL, reg = list()) {
  par0 <- dreg_scenarios()[[scenario]]
  dat <- dreg_simulate_scenario(n_train + n_test, scenario, k = k, seed = seed, params = params)
  S <- dat$subjects; V <- dat$visits; par <- dat$params
  tr <- S[seq_len(n_train), ]; te <- S[-seq_len(n_train), ]
  vtr <- V[V$id %in% tr$id, ]; vte <- V[V$id %in% te$id, ]
  rows <- list()
  add <- function(method, expr, extra = list()) {
    t0 <- proc.time()[["elapsed"]]
    res <- tryCatch({ r <- force(expr); r <- pmin(pmax(r, 1e-6), 1 - 1e-6); stopifnot(all(is.finite(r)), nrow(r) == nrow(te)); c(as.list(score_risk(r, te$D_star)), error = "") },
                    error = function(e) list(auc = NA_real_, ibs = NA_real_, error = substr(conditionMessage(e), 1L, 200L)))
    rows[[length(rows) + 1L]] <<- c(list(method = method, auc = res$auc, ibs = res$ibs, seconds = round(proc.time()[["elapsed"]] - t0, 1),
                                         error = res$error), extra)
  }
  kn <- c(gaussian = "DReg.Gaussian", laplace = "DReg.Laplace", matern32 = "DReg.Matern")
  want <- names(kn)[kn %in% methods]
  if (length(want)) {
    t0 <- proc.time()[["elapsed"]]
    args <- utils::modifyList(list(subjects = tr, visits = vtr, new_subjects = te, new_visits = vte, kernel = want,
                                   shift_range = c(-8, 8), shift_step = 0.25, seed = seed + 31L), reg)
    if (is.null(args$knots)) args$knots <- seq(floor(stats::quantile(V$A_obs_il, 0.01)), ceiling(stats::quantile(V$A_obs_il, 0.99)),
                                               by = if (is.null(args$knot_step)) 2 else args$knot_step)
    fit <- tryCatch(do.call(dreg_pooled_register, args), error = function(e) e)
    secs <- round((proc.time()[["elapsed"]] - t0) / length(want), 1)
    for (kt in want) {
      if (inherits(fit, "error")) { rows[[length(rows) + 1L]] <- list(method = kn[[kt]], auc = NA_real_, ibs = NA_real_, seconds = secs, error = substr(conditionMessage(fit), 1L, 200L)); next }
      g <- fit[[kt]]
      # The Cox model holds the calibrated and the recorded landmark age, so the fit decides how far
      # to move from the recorded age.
      add(kn[[kt]], cox_risk(tr, cbind(age = g$train$calibrated_age, recorded = tr$A_obs, tr[, BASE]),
                             cbind(age = g$new$calibrated_age, recorded = te$A_obs, te[, BASE])),
          list(corr = stats::cor(g$new$calibrated_age, te$A_star), rmse = sqrt(mean((g$new$calibrated_age - te$A_star)^2)),
               rmse_recorded = sqrt(mean((te$A_obs - te$A_star)^2)), sel_family = g$selected$family, sel_bw = g$selected$bw,
               rel_half = g$reliability_half))
      rows[[length(rows)]]$seconds <- secs
      # Optional: every candidate kernel held fixed, to show what the split-half selection changes.
      if (paste0(kn[[kt]], ".candidates") %in% methods) for (lb in colnames(g$new_candidates)) {
        ca_tr <- tr$A_obs - g$train_candidates[, lb]; ca_te <- te$A_obs - g$new_candidates[, lb]
        fb <- strsplit(lb, " ", fixed = TRUE)[[1L]]
        add(paste0(kn[[kt]], "|", lb), cox_risk(tr, cbind(age = ca_tr, recorded = tr$A_obs, tr[, BASE]),
                                                cbind(age = ca_te, recorded = te$A_obs, te[, BASE])),
            list(corr = stats::cor(ca_te, te$A_star), rmse = sqrt(mean((ca_te - te$A_star)^2)),
                 rmse_recorded = sqrt(mean((te$A_obs - te$A_star)^2)), sel_family = fb[1L], sel_bw = as.numeric(fb[2L]),
                 rel_half = g$reliability[[lb]]))
      }
    }
  }
  if ("Recorded Cox" %in% methods) add("Recorded Cox", age_cox(tr, te, tr$A_obs, te$A_obs))
  if ("Oracle Cox" %in% methods) add("Oracle Cox", age_cox(tr, te, tr$A_star, te$A_star))
  weak <- MARKERS[par$weak_marker]
  if ("MMLM full" %in% methods) add("MMLM full", mmlm_risk(tr, vtr, te, vte, MARKERS))
  if ("MMLM.mis" %in% methods) add("MMLM.mis", mmlm_risk(tr, vtr, te, vte, weak))
  if ("JM full" %in% methods) add("JM full", jm_risk(tr, vtr, te, vte, MARKERS))
  if ("JM.mis" %in% methods) add("JM.mis", jm_risk(tr, vtr, te, vte, weak))
  if (any(c("Forest", "DeepSurv") %in% methods)) x <- learner_design(tr, vtr, te, vte)
  if ("Forest" %in% methods) add("Forest", forest_risk(tr, x, seed))
  if ("DeepSurv" %in% methods) add("DeepSurv", deepsurv_risk(tr, x, seed))
  if ("Rec. Beran" %in% methods) add("Rec. Beran", beran_risk(tr, tr$A_obs, te$A_obs))
  if ("Orc. Beran" %in% methods) add("Orc. Beran", beran_risk(tr, tr$A_star, te$A_star))
  cols <- c("method", "auc", "ibs", "seconds", "error", "corr", "rmse", "rmse_recorded", "sel_family", "sel_bw", "rel_half")
  out <- do.call(rbind, lapply(rows, function(r) { r <- r[cols]; names(r) <- cols; r[vapply(r, is.null, logical(1))] <- NA; as.data.frame(r, stringsAsFactors = FALSE) }))
  cbind(scenario = scenario, rep = rep, n_train = n_train, k = k, seed = seed, events = sum(tr$delta), out)
}
