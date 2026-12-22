# Pooled distributional registration (Section 3 of the paper).
#
# One age-indexed template is pooled over all visits. It is fitted by alternating
# between a ridge fit of the template in a piecewise-linear age basis and a full-grid
# update of the subject shifts, starting from zero shifts, under the box constraint and
# the moment anchor r(X) = (1, anchor covariates). Held-out subjects receive the
# full-grid minimiser of their registration profile. Training subjects receive
# cross-fitted shifts. The biomarker kernel (full-vector kernel, or the average of
# kernels on all single markers, all pairs and the full vector; bandwidth a multiple
# of the median distance) is chosen by split-half reliability: each cross-fitted
# training subject is registered from the odd and from the even visits, and the
# candidate with the largest Spearman correlation between the two shifts is selected.
# The rule uses neither event outcomes nor latent ages.
#
# Sign convention: shift = recorded age - latent age, so calibrated age = recorded - shift.

.pr_basis <- function(a, knots) {
  step <- knots[2L] - knots[1L]
  a <- pmin(pmax(a, knots[1L]), knots[length(knots)])
  pmax(1 - abs(outer(a, knots, "-")) / step, 0)
}

.pr_project <- function(y, H, lower, upper) {
  z <- y
  for (iter in seq_len(100L)) {
    w <- pmin(pmax(z, lower), upper)
    h <- crossprod(H, w)
    if (max(abs(h)) < 1e-7) return(w)
    free <- H[z >= lower & z <= upper, , drop = FALSE]
    z <- z - as.numeric(H %*% solve(crossprod(free) + 1e-8 * diag(ncol(H)), h))
  }
  pmin(pmax(z, lower), upper)
}

.pr_bandwidth <- function(x) {
  n <- nrow(x)
  idx <- round(seq(0, n - 1, length.out = min(500L, n))) + 1
  stats::median(stats::dist(x[idx, , drop = FALSE]))
}

.pr_subsets <- function(p) {
  full <- list(seq_len(p))
  if (p == 1L) return(list(joint = full, anova = full))
  pairs <- if (p > 2L) utils::combn(p, 2L, simplify = FALSE) else list()
  list(joint = full, anova = c(as.list(seq_len(p)), pairs, full))
}

.pr_kernel <- function(d2, h, type) {
  switch(type,
    gaussian = exp(d2 * (-0.5 / h^2)),
    laplace = exp(-sqrt(d2) / h),
    matern32 = { u <- sqrt(d2) * (sqrt(3) / h); (1 + u) * exp(-u) },
    stop("Unknown kernel '", type, "'.", call. = FALSE))
}

# Squared distances between rows of zq and zt on each marker subset in `subsets`.
.pr_subset_distances <- function(zq, zt, subsets) {
  d1 <- lapply(seq_len(ncol(zt)), function(k) outer(zq[, k], zt[, k], "-")^2)
  lapply(subsets, function(s) Reduce(`+`, d1[s]))
}

.pr_gram <- function(dist2, which, h, b, type) {
  K <- 0
  for (i in which) K <- K + .pr_kernel(dist2[[i]], h[i] * b, type)
  K / length(which)
}

.pr_fit_template <- function(K, shift_obs, age, knots, ridge) {
  U <- .pr_basis(age - shift_obs, knots)
  A <- U %*% solve(crossprod(U) + (nrow(U) * ridge) * diag(ncol(U)))
  cross <- K %*% A
  list(A = A, cross = cross, Q = crossprod(A, cross), value = -sum(U * cross) / nrow(U))
}

# Registration profile of each subject on the shift grid: (subjects x grid), for all
# visits and for the odd and even visits (in chronological order) separately.
.pr_losses <- function(cross, Q, age, sid, n_subjects, parity, grid, halves = TRUE, penalty = 0) {
  full <- matrix(0, n_subjects, length(grid))
  odd <- even <- if (halves) full else NULL
  f_sid <- factor(sid, levels = seq_len(n_subjects))
  for (g in seq_along(grid)) {
    Fg <- .pr_basis(age - grid[g], knots = attr(Q, "knots"))
    l <- -2 * rowSums(Fg * cross) + rowSums((Fg %*% Q) * Fg) + penalty * grid[g]^2
    if (halves) {
      o <- as.numeric(rowsum(l * (parity == 1L), f_sid, reorder = TRUE))
      e <- as.numeric(rowsum(l * (parity == 0L), f_sid, reorder = TRUE))
      odd[, g] <- o; even[, g] <- e; full[, g] <- o + e
    } else {
      full[, g] <- as.numeric(rowsum(l, f_sid, reorder = TRUE))
    }
  }
  list(full = full, odd = odd, even = even)
}

.pr_argmin <- function(loss, grid) grid[max.col(-loss, ties.method = "first")]

.pr_alternate <- function(K, age, sid, n_subjects, anchor, knots, grid, ridge, max_updates, penalty = 0) {
  shift <- numeric(n_subjects); best <- Inf; keep <- NULL
  lower <- grid[1L]; upper <- grid[length(grid)]
  for (it in 0:max_updates) {
    fit <- .pr_fit_template(K, shift[sid], age, knots, ridge)
    if (fit$value < best) {
      best <- fit$value
      keep <- list(A = fit$A, Q = fit$Q, shift = shift, iterations = it, value = fit$value)
    }
    if (it == max_updates) break
    Q <- fit$Q; attr(Q, "knots") <- knots
    loss <- .pr_losses(fit$cross, Q, age, sid, n_subjects, NULL, grid, halves = FALSE, penalty = penalty)$full
    nxt <- .pr_project(.pr_argmin(loss, grid), anchor, lower, upper)
    if (max(abs(nxt - shift)) < 1e-7) break
    shift <- nxt
  }
  attr(keep$Q, "knots") <- knots
  keep
}

#' Pooled distributional registration with split-half kernel selection
#'
#' Estimates each subject's origin shift (recorded age minus latent age) by registering
#' the biomarker history to an age-indexed kernel mean embedding template that is pooled
#' over visits. Training subjects receive cross-fitted shifts and new subjects are
#' registered against the template fitted on all training subjects.
#'
#' @param subjects,visits Training data: one row per subject and one row per visit.
#' @param new_subjects,new_visits Optional held-out data in the same format.
#' @param kernel One or more of `"gaussian"`, `"laplace"`, `"matern32"`.
#' @param families Candidate kernel families: `"joint"` (kernel on the full marker
#'   vector) and `"anova"` (average of kernels on all single markers, all pairs and the
#'   full vector).
#' @param bw_multipliers Bandwidths, as multiples of the median pairwise distance.
#' @param shift_range,shift_step Candidate shift grid.
#' @param knots Age knots of the template basis. By default equally spaced with step
#'   `knot_step` over the range of shifted visit ages.
#' @param knot_step Spacing of the default knots, in years.
#' @param ridge Ridge penalty per observation.
#' @param max_updates Maximum number of alternating updates.
#' @param shift_penalty Candidate ridge penalties on the shift, per visit. With more than one
#'   value the penalty is chosen together with the kernel by split-half reliability.
#' @param covariates Subject-level columns on which the markers are residualized.
#' @param anchor Subject-level columns in the moment anchor (an intercept is added).
#' @param biomarkers Biomarker columns of `visits` (default: all columns named `B<k>`).
#' @param id,landmark_age,visit_age Column names.
#' @param n_folds,fold_id,seed Cross-fitting folds for the training subjects.
#' @return A list with one element per kernel. Each holds the selected candidate, the
#'   split-half reliabilities, the shifts and calibrated landmark ages of the training
#'   subjects (cross-fitted) and of the new subjects, and the shifts under every candidate.
#' @examples
#' \donttest{
#' train <- dreg_simulate(100, "dist_moderate", seed = 1)
#' test <- dreg_simulate(50, "dist_moderate", seed = 2)
#' reg <- dreg_pooled_register(train$subjects, train$visits, test$subjects, test$visits,
#'                             covariates = c("X1", "X2", "X3", "X4"), shift_range = c(-8, 8), seed = 1)
#' reg$gaussian$selected
#' head(reg$gaussian$new)
#' }
#' @md
#' @export
dreg_pooled_register <- function(subjects, visits, new_subjects = NULL, new_visits = NULL,
                                 kernel = "gaussian", families = c("joint", "anova"),
                                 bw_multipliers = c(1, 0.5, 0.25),
                                 shift_range = c(-4, 4), shift_step = 0.2,
                                 knots = NULL, knot_step = 2, ridge = 1e-3, max_updates = 25L, shift_penalty = 0,
                                 covariates = c("X1", "X2", "X3", "X4", "X3_sq"), anchor = "X1",
                                 biomarkers = NULL, id = "id", landmark_age = "A_obs",
                                 visit_age = "A_obs_il", n_folds = 5L, fold_id = NULL, seed = NULL) {
  kernel <- match.arg(kernel, c("gaussian", "laplace", "matern32"), several.ok = TRUE)
  families <- match.arg(families, c("joint", "anova"), several.ok = TRUE)
  if (is.null(biomarkers)) biomarkers <- grep("^B[0-9]+$", names(visits), value = TRUE)
  has_new <- !is.null(new_subjects)
  n_train <- nrow(subjects)
  S <- if (has_new) rbind(subjects[, c(id, landmark_age, union(covariates, anchor)), drop = FALSE],
                          new_subjects[, c(id, landmark_age, union(covariates, anchor)), drop = FALSE])
       else subjects[, c(id, landmark_age, union(covariates, anchor)), drop = FALSE]
  keep_cols <- c(id, visit_age, biomarkers)
  V <- if (has_new) rbind(cbind(visits[, keep_cols], .set = 1L), cbind(new_visits[, keep_cols], .set = 2L))
       else cbind(visits[, keep_cols], .set = 1L)
  # subject index: training subjects first; ids may repeat between the two sets
  key_s <- paste(c(rep(1L, n_train), rep(2L, nrow(S) - n_train)), S[[id]])
  V$.sid <- match(paste(V$.set, V[[id]]), key_s)
  V <- V[stats::complete.cases(V[, c(visit_age, biomarkers)]) & !is.na(V$.sid), , drop = FALSE]
  V <- V[order(V$.sid, V[[visit_age]]), , drop = FALSE]
  sid <- V$.sid; age <- V[[visit_age]]; B <- as.matrix(V[, biomarkers, drop = FALSE])
  n_all <- nrow(S); p <- ncol(B)
  rank_in <- stats::ave(seq_along(sid), sid, FUN = seq_along)
  parity <- as.integer(rank_in %% 2L)                      # 1 = first, third, ... visit
  counts <- tabulate(sid, n_all)
  if (any(counts[seq_len(n_train)] == 0L)) stop("Every training subject needs at least one complete visit.", call. = FALSE)

  grid <- seq(shift_range[1L], shift_range[2L], by = shift_step)
  grid <- round(grid, 10)
  if (is.null(knots)) knots <- seq(floor(min(age) - shift_range[2L]), ceiling(max(age) - shift_range[1L]), by = knot_step)
  if (length(knots) < 2L) stop("At least two knots are needed.", call. = FALSE)

  if (is.null(fold_id)) {
    if (!is.null(seed)) {
      old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
      on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
      set.seed(seed)
    }
    fold_id <- sample(rep_len(seq_len(n_folds), n_train))
  }
  fold <- c(as.integer(fold_id), rep(0L, n_all - n_train))
  folds <- sort(unique(fold[seq_len(n_train)]))

  Xc <- as.matrix(S[, covariates, drop = FALSE])
  Hs <- cbind(1, Xc)                                       # subject-level residualization design
  Ha <- cbind(1, as.matrix(S[, anchor, drop = FALSE]))     # subject-level anchor
  subs <- .pr_subsets(p)
  all_subsets <- subs$anova
  which_family <- list(joint = length(all_subsets), anova = seq_along(all_subsets))
  cand <- expand.grid(bw = bw_multipliers, family = families, penalty = shift_penalty, kernel = kernel, stringsAsFactors = FALSE)
  cand <- cand[, c("kernel", "family", "bw", "penalty")]
  n_cand <- nrow(cand)
  e_full <- e_odd <- e_even <- matrix(NA_real_, n_all, n_cand)
  iters <- integer(n_cand)

  run_folds <- c(folds, if (has_new) 0L)
  for (k in run_folds) {
    t_sub <- which(fold > 0L & fold != k)
    if (k == 0L) t_sub <- seq_len(n_train)
    v_sub <- which(fold == k)
    if (!length(v_sub)) next
    in_t <- sid %in% t_sub
    # residualize on the baseline terms (subject means), then standardize on training visits
    bbar <- rowsum(B[in_t, , drop = FALSE], sid[in_t]) / counts[t_sub]
    Ht <- Hs[t_sub, , drop = FALSE]
    pen <- diag(c(0, rep(1e-6 / mean(counts[t_sub]), ncol(Hs) - 1L)), ncol(Hs))
    coef <- solve(crossprod(Ht) + pen, crossprod(Ht, bbar))
    Z <- B - Hs[sid, , drop = FALSE] %*% coef
    mu <- colMeans(Z[in_t, , drop = FALSE]); sdv <- apply(Z[in_t, , drop = FALSE], 2L, stats::sd)
    Z <- sweep(sweep(Z, 2L, mu), 2L, sdv, "/")
    Zt <- Z[in_t, , drop = FALSE]
    age_t <- age[in_t]; sid_t <- match(sid[in_t], t_sub)
    h <- vapply(all_subsets, function(s) .pr_bandwidth(Zt[, s, drop = FALSE]), 0)
    dist_t <- .pr_subset_distances(Zt, Zt, all_subsets)
    fits <- vector("list", n_cand)
    for (c in seq_len(n_cand)) {
      K <- .pr_gram(dist_t, which_family[[cand$family[c]]], h, cand$bw[c], cand$kernel[c])
      fits[[c]] <- .pr_alternate(K, age_t, sid_t, length(t_sub), Ha[t_sub, , drop = FALSE], knots, grid, ridge, max_updates, cand$penalty[c])
      iters[c] <- fits[[c]]$iterations
    }
    rm(dist_t, K)
    chunks <- split(v_sub, ceiling(seq_along(v_sub) / 50))
    for (ch in chunks) {
      in_v <- sid %in% ch
      dist_v <- .pr_subset_distances(Z[in_v, , drop = FALSE], Zt, all_subsets)
      sid_v <- match(sid[in_v], ch)
      for (c in seq_len(n_cand)) {
        Kv <- .pr_gram(dist_v, which_family[[cand$family[c]]], h, cand$bw[c], cand$kernel[c])
        L <- .pr_losses(Kv %*% fits[[c]]$A, fits[[c]]$Q, age[in_v], sid_v, length(ch), parity[in_v], grid, penalty = cand$penalty[c])
        e_full[ch, c] <- .pr_argmin(L$full, grid)
        e_odd[ch, c] <- .pr_argmin(L$odd, grid)
        e_even[ch, c] <- .pr_argmin(L$even, grid)
      }
    }
  }

  tr <- seq_len(n_train)
  rel <- vapply(seq_len(n_cand), function(c) {
    r <- suppressWarnings(stats::cor(e_odd[tr, c], e_even[tr, c], method = "spearman"))
    if (is.finite(r)) r else 0
  }, 0)
  label <- if (length(shift_penalty) > 1L) paste(cand$family, cand$bw, cand$penalty) else paste(cand$family, cand$bw)
  out <- lapply(kernel, function(kt) {
    idx <- which(cand$kernel == kt)
    sel <- idx[which.max(rel[idx])]
    dflt <- idx[cand$family[idx] == "joint" & cand$bw[idx] == 1 & cand$penalty[idx] == shift_penalty[1L]][1L]
    obs <- S[[landmark_age]]
    res <- list(kernel = kt,
                selected = list(family = cand$family[sel], bw = cand$bw[sel], penalty = cand$penalty[sel]),
                reliability = stats::setNames(rel[idx], label[idx]),
                reliability_half = rel[sel],
                reliability_full = max(0, 2 * rel[sel] / (1 + rel[sel])),
                iterations = stats::setNames(iters[idx], label[idx]),
                train = data.frame(id = S[[id]][tr], shift = e_full[tr, sel], calibrated_age = obs[tr] - e_full[tr, sel],
                                   shift_default = if (is.na(dflt)) NA_real_ else e_full[tr, dflt]),
                train_candidates = structure(e_full[tr, idx, drop = FALSE], dimnames = list(NULL, label[idx])))
    if (has_new) {
      te <- (n_train + 1L):n_all
      res$new <- data.frame(id = S[[id]][te], shift = e_full[te, sel], calibrated_age = obs[te] - e_full[te, sel],
                            shift_default = if (is.na(dflt)) NA_real_ else e_full[te, dflt])
      res$new_candidates <- structure(e_full[te, idx, drop = FALSE], dimnames = list(NULL, label[idx]))
    }
    res
  })
  names(out) <- kernel
  attr(out, "grid") <- grid; attr(out, "knots") <- knots; attr(out, "fold_id") <- fold_id
  class(out) <- "dreg_pooled_registration"
  out
}
