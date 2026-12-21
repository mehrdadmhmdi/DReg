# Builds task lists for run_tasks.R.
#   Rscript make_tasks.R pilot <stage> <out.rds> [first rep] [last rep]
#   Rscript make_tasks.R table <n_train> <k> <first rep> <last rep> <out.rds> [params.rds]
#   Rscript make_tasks.R candidates <n_train> <k> <first rep> <last rep> <out.rds>   (same data as `table`; DReg.Gaussian with each candidate kernel held fixed)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "R", "simulation-scenarios.R")); source(file.path(here, "methods.R"))
args <- commandArgs(TRUE)
SCENARIOS <- names(dreg_scenarios())

grid_tasks <- function(stage, scenario, grid, reps, methods = FAST_METHODS, n_train = 400L, k = 8L, fixed = list(), reg = list()) {
  g <- if (length(grid)) expand.grid(grid, stringsAsFactors = FALSE) else data.frame(.none = 0)
  out <- list()
  for (ci in seq_len(nrow(g))) {
    par <- if (length(grid)) as.list(g[ci, , drop = FALSE]) else list()
    cfg <- if (length(par)) paste(names(par), unlist(par), sep = "=", collapse = ";") else "default"
    for (r in reps) out[[length(out) + 1L]] <- list(
      label = sprintf("%s__%s__c%03d__r%02d", stage, scenario, ci, r), scenario = scenario, rep = r, n_train = n_train, k = k,
      params = utils::modifyList(fixed, par), methods = methods, seed = 980000000L + r, reg = reg, config = cfg)
  }
  out
}

if (args[1] == "pilot") {
  stage <- args[2]; reps <- seq(if (length(args) >= 4) as.integer(args[4]) else 1L, if (length(args) >= 5) as.integer(args[5]) else 6L)
  spec <- list(); if (file.exists(file.path(here, "pilot_fixed.R"))) source(file.path(here, "pilot_fixed.R"))   # defines spec
  fx <- function(s) utils::modifyList(if (is.null(spec$common)) list() else spec$common, if (is.null(spec[[s]])) list() else spec[[s]])
  tasks <- switch(stage,
    A = c(grid_tasks("A", "mean_shape", list(eps_sd = c(3, 4, 5), mean_amp = c(0.1, 0.2, 0.3), scale_kappa = c(0.8, 1.2),
                                              corr_kappa = c(0.8, 0.95), skew_kappa = c(0.9, 1)), reps)),
    B = c(grid_tasks("B", "monotone_mean", list(mean_amp = c(0.25, 0.5, 1), sigma_bio = c(1, 1.5, 2)), reps, fixed = fx("monotone_mean")),
          grid_tasks("B", "peaked_mean", list(mean_amp = c(0.5, 1), mean_width = c(0.5, 0.75, 1), sigma_bio = c(1, 1.5)), reps, fixed = fx("peaked_mean")),
          grid_tasks("B", "scale_corr", list(scale_kappa = c(0.8, 1.2, 1.6), corr_kappa = c(0.8, 0.95), scale_width = c(2, 4), corr_width = c(2, 3)), reps, fixed = fx("scale_corr")),
          grid_tasks("B", "skewness", list(skew_kappa = c(0.7, 0.9, 1), skew_center = c(26, 28), skew_width = c(2, 3)), reps, fixed = fx("skewness")),
          grid_tasks("B", "no_signal", list(), reps, fixed = fx("no_signal")),
          grid_tasks("B", "mean_shape", list(mean_amp = c(0.05, 0.1), scale_kappa = c(1.2, 1.6), skew_kappa = c(0.9, 1), scale_width = c(2, 4)), reps, fixed = fx("mean_shape"))),
    C = c(grid_tasks("C", "no_error", list(), reps, fixed = fx("no_error")),
          grid_tasks("C", "moderate_error", list(eps_sd = c(1, 1.5, 2, 2.5)), reps, fixed = fx("moderate_error")),
          grid_tasks("C", "asymmetric_error", list(eps_shape = c(0.5, 1, 2, 4)), reps, fixed = fx("asymmetric_error")),
          grid_tasks("C", "heavy_error", list(eps_df = c(2.5, 3, 5)), reps, fixed = fx("heavy_error")),
          grid_tasks("C", "biased_shift", list(eps_mean = c(2, 4, 6)), reps, fixed = fx("biased_shift")),
          grid_tasks("C", "sparse", list(), reps, fixed = fx("sparse")),
          grid_tasks("C", "irregular_missing", list(missing_rate = c(0.1, 0.25, 0.4)), reps, fixed = fx("irregular_missing")),
          grid_tasks("C", "heavy_markers", list(marker_df = c(2.5, 3, 5)), reps, fixed = fx("heavy_markers"))),
    T = {  # template tuning: knot spacing and ridge
      tk <- list()
      for (ks in c(1, 2, 3)) for (rg in c(1e-4, 1e-3, 1e-2)) for (s in c("scale_corr", "skewness", "mean_shape")) {
        z <- grid_tasks(sprintf("T_ks%g_rg%g", ks, rg), s, list(), reps, methods = c("DReg.Gaussian", "Recorded Cox", "Oracle Cox"),
                        fixed = fx(s), reg = list(knot_step = ks, ridge = rg))
        for (i in seq_along(z)) z[[i]]$config <- sprintf("knot_step=%g;ridge=%g", ks, rg)
        tk <- c(tk, z)
      }
      tk },
    stop("unknown stage"))
  saveRDS(tasks, args[3]); cat(length(tasks), "tasks\n")
} else if (args[1] %in% c("table", "candidates")) {
  n <- as.integer(args[2]); k <- as.integer(args[3]); reps <- seq(as.integer(args[4]), as.integer(args[5]))
  pars <- if (length(args) >= 7) readRDS(args[7]) else list(.reg = list(ridge = 1e-4))   # template ridge used in the study
  tasks <- list()
  for (r in reps) for (si in seq_along(SCENARIOS)) {
    s <- SCENARIOS[si]
    tasks[[length(tasks) + 1L]] <- list(label = sprintf("%sn%d_k%d__%s__r%02d", if (args[1] == "table") "" else "cand_", n, k, s, r), scenario = s, rep = r, n_train = n, k = k,
                                        params = pars[[s]], methods = if (args[1] == "table") ALL_METHODS else c("DReg.Gaussian", "DReg.Gaussian.candidates"),
                                        seed = 20261220L + 100000L * si + r, reg = pars$.reg, config = if (args[1] == "table") "final" else "candidates")
  }
  saveRDS(tasks, args[6]); cat(length(tasks), "tasks\n")
}
