#!/usr/bin/env Rscript
# =============================================================================
# sim_benchmark.R
# Re-runs a subset of the manuscript simulation (Tables "sim-registration" and
# "sim-main": n_train = 400, n_test = 1000) with the installed DReg package and
# the manuscript's seeds and settings.
#
# Usage, from the repository root:
#   Rscript benchmark/sim_benchmark.R [n_rep] [scenario,scenario,...] [tag]
# Defaults: 5 replications of no_error, mean_moderate, mean_severe,
# dist_large, weak_stage. Results go to benchmark/results/sim_<tag>_*.csv.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args) >= 1L) as.integer(args[1]) else 5L
scenarios <- if (length(args) >= 2L) strsplit(args[2], ",")[[1]] else
  c("no_error", "mean_moderate", "mean_severe", "dist_large", "weak_stage")
tag <- if (length(args) >= 3L) args[3] else "all"

out_dir <- normalizePath(file.path("benchmark", "results"), mustWork = FALSE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Manuscript configuration (Appendix "Registration tuning" and "Comparator
# methods"): held-out search within 0.5 years of the biomarker-clock
# preliminary shift, anchor r(X) = (1, X1), and an attained-age Cox survival
# step with delayed entry and baseline terms only.
Sys.setenv(
  SILK_OUT_DIR = file.path(out_dir, paste0("sim_tmp_", tag)),
  SILK_PROFILE_SEARCH_RADIUS = "0.5",
  SILK_DREG_TIME_SCALE = "attained",
  SILK_ONLY_METHODS = "SILK-Gaussian,Recorded-Cox,Oracle-Cox"
)
setwd(file.path("example", "sim codes"))
source(file.path("R", "run_simulation_comparisons.R"))
source_silk_prediction_modules()
cat("DReg", as.character(utils::packageVersion("DReg")), "from",
    find.package("DReg"), "\n")

# Task ids come from the full default plan, so every replication reuses the
# manuscript's seed for its scenario, training size and replication number.
plan <- build_task_plan()
cells <- plan[plan$phase == "primary" & plan$n_train == 400L &
                plan$scenario %in% scenarios & plan$rep <= n_rep, , drop = FALSE]
cat("Running", nrow(cells), "replications\n")

metrics <- list()
registration <- list()
for (k in seq_len(nrow(cells))) {
  cell <- cells[k, , drop = FALSE]
  t0 <- proc.time()[3]
  res <- tryCatch(run_simulation_comparisons(cell), error = function(e) e)
  if (inherits(res, "error")) {
    cat(sprintf("[%d/%d] %s rep %d FAILED: %s\n", k, nrow(cells), cell$scenario,
                cell$rep, conditionMessage(res)))
    next
  }
  rm <- res$replicate_metrics
  rm$scenario <- cell$scenario
  rm$rep <- cell$rep
  metrics[[k]] <- rm
  rd <- res$registration_diagnostics
  if (!is.null(rd) && nrow(rd)) {
    registration[[k]] <- rd[rd$sample_role == "test_heldout", , drop = FALSE]
  }
  cat(sprintf("[%d/%d] %s rep %d  %.0fs\n", k, nrow(cells), cell$scenario, cell$rep,
              proc.time()[3] - t0))
  utils::write.csv(do.call(rbind, metrics),
                   file.path(out_dir, paste0("sim_", tag, "_replicate_metrics.csv")),
                   row.names = FALSE)
  utils::write.csv(do.call(rbind, registration),
                   file.path(out_dir, paste0("sim_", tag, "_registration.csv")),
                   row.names = FALSE)
}
