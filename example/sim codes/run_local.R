#!/usr/bin/env Rscript
# =============================================================================
# run_local.R
# Run the simulation study on this machine. Each task (one Monte Carlo
# replication of one design cell) runs in its own R process through task.R,
# then collect.R builds the summaries. Run from this directory:
#   Rscript run_local.R          # every task of the design
#   Rscript run_local.R 1:24     # a subset of task ids
# ponytail: tasks run one after another (registration already uses all cores);
# start several copies on disjoint task ids to run more at once.
# =============================================================================

suppressPackageStartupMessages(library(DReg))
source(file.path("R", "cfg.R"))

plan <- build_task_plan()
args <- commandArgs(trailingOnly = TRUE)
ids <- if (length(args)) {
  as.integer(eval(parse(text = paste0("c(", paste(args, collapse = ","), ")"))))
} else plan$task_id
bad <- setdiff(ids, plan$task_id)
if (length(bad)) {
  stop("Task ids must lie in 1..", nrow(plan), "; got ", paste(bad, collapse = ", "),
       call. = FALSE)
}

rscript <- file.path(R.home("bin"), "Rscript")
cat("Running", length(ids), "of", nrow(plan), "tasks; results go to", OUT_DIR, "\n")
for (k in seq_along(ids)) {
  task <- plan[plan$task_id == ids[k], ]
  cat(sprintf("[%d/%d] task %d: %s, %s, n_train %d, rep %d\n", k, length(ids),
              task$task_id, task$scenario, task$schedule, task$n_train, task$rep))
  Sys.setenv(SILK_TASK_ID = task$task_id)
  if (system2(rscript, "task.R") != 0) warning("task ", task$task_id, " failed", call. = FALSE)
}
invisible(system2(rscript, "collect.R"))
