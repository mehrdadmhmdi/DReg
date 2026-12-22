# Worker: Rscript run_tasks.R <tasks.rds> <output folder> <worker index, from 0> <number of workers>
# Each task is a list(label, scenario, rep, n_train, k, params, methods, seed, reg). A task writes
# <output folder>/<label>.csv and is skipped when that file exists.
args <- commandArgs(TRUE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "R", "pooled-registration.R")); source(file.path(here, "scenarios.R"))
source(file.path(here, "methods.R"))
tasks <- readRDS(args[1]); out <- args[2]; w <- as.integer(args[3]); W <- as.integer(args[4])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(args) >= 5) { con <- file(args[5], open = "at"); sink(con); sink(con, type = "message") }
setwd(tempdir())                       # DeepSurv writes checkpoint files to the working directory
mine <- which((seq_along(tasks) - 1L) %% W == w)
for (i in mine) {
  tk <- tasks[[i]]; f <- file.path(out, paste0(tk$label, ".csv"))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- tryCatch(run_replicate(tk$scenario, tk$rep, tk$n_train, 1000L, tk$k, tk$params, tk$methods, tk$seed, if (is.null(tk$reg)) list() else tk$reg),
                  error = function(e) data.frame(scenario = tk$scenario, rep = tk$rep, n_train = tk$n_train, k = tk$k, seed = tk$seed,
                                                 events = NA, method = "TASK", auc = NA, ibs = NA, seconds = NA, error = conditionMessage(e)))
  res$label <- tk$label; res$config <- if (is.null(tk$config)) "" else tk$config
  tmp <- paste0(f, ".part"); utils::write.csv(res, tmp, row.names = FALSE); file.rename(tmp, f)
  cat(format(Sys.time(), "%H:%M:%S"), "worker", w, "task", i, tk$label, round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
cat("WORKER-DONE", w, "\n")
