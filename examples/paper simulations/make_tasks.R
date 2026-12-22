# Builds task lists for run_tasks.R.
#   Rscript make_tasks.R table <n_train> <k> <first rep> <last rep> <out.rds> [params.rds]
#   Rscript make_tasks.R candidates <n_train> <k> <first rep> <last rep> <out.rds>   (same data as `table`; DReg.Gaussian with each candidate kernel held fixed)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(here, "scenarios.R")); source(file.path(here, "methods.R"))
args <- commandArgs(TRUE)
SCENARIOS <- names(dreg_scenarios())

if (args[1] %in% c("table", "candidates")) {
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
} else stop("Use `table` or `candidates`.")
