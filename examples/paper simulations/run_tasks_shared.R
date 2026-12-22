# Worker that claims tasks dynamically, so several machines and late-added workers can share one task list.
#   Rscript run_tasks_shared.R <tasks.rds> <output folder> <asc|desc> [owners W] [log file]
# A task is skipped when <label>.csv exists, when its label is listed in <output folder>/skip.txt (done or
# assigned elsewhere; re-read before every claim), or when another worker on this machine holds its lock
# (<output folder>/locks/<label>). With `owners W`, the first three unfinished tasks of each worker of an
# earlier run_tasks.R launch with W workers are also left alone, because that worker may be computing them.
args <- commandArgs(TRUE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "R", "pooled-registration.R")); source(file.path(here, "scenarios.R"))
source(file.path(here, "methods.R"))
tasks <- readRDS(args[1]); out <- normalizePath(args[2], mustWork = FALSE); ord <- args[3]
W0 <- if (length(args) >= 4 && nzchar(args[4]) && args[4] != "0") as.integer(args[4]) else 0L
dir.create(file.path(out, "locks"), recursive = TRUE, showWarnings = FALSE)
if (length(args) >= 5) { con <- file(args[5], open = "at"); sink(con); sink(con, type = "message") }
setwd(tempdir())
labels <- vapply(tasks, function(t) t$label, "")
idx <- seq_along(tasks); if (ord == "desc") idx <- rev(idx)
repeat {
  done <- sub("\\.csv$", "", list.files(out, pattern = "\\.csv$"))
  skip <- if (file.exists(file.path(out, "skip.txt"))) trimws(readLines(file.path(out, "skip.txt"), warn = FALSE)) else character(0)
  held <- list.files(file.path(out, "locks"))
  busy <- character(0)
  if (W0 > 0L) for (w in seq_len(W0) - 1L) {
    mine <- which((seq_along(tasks) - 1L) %% W0 == w); open <- mine[!labels[mine] %in% done]
    busy <- c(busy, labels[utils::head(open, 3L)])
  }
  free <- idx[!labels[idx] %in% c(done, skip, held, busy)]
  if (!length(free)) break
  claimed <- FALSE
  for (i in free) if (dir.create(file.path(out, "locks", labels[i]), showWarnings = FALSE)) { claimed <- TRUE; break }
  if (!claimed) next
  tk <- tasks[[i]]; f <- file.path(out, paste0(tk$label, ".csv")); t0 <- Sys.time()
  res <- tryCatch(run_replicate(tk$scenario, tk$rep, tk$n_train, 1000L, tk$k, tk$params, tk$methods, tk$seed, if (is.null(tk$reg)) list() else tk$reg),
                  error = function(e) data.frame(scenario = tk$scenario, rep = tk$rep, n_train = tk$n_train, k = tk$k, seed = tk$seed,
                                                 events = NA, method = "TASK", auc = NA, ibs = NA, seconds = NA, error = conditionMessage(e)))
  res$label <- tk$label; res$config <- if (is.null(tk$config)) "" else tk$config
  tmp <- paste0(f, ".part.", Sys.getpid()); utils::write.csv(res, tmp, row.names = FALSE)
  if (!file.exists(f)) file.rename(tmp, f) else unlink(tmp)
  cat(format(Sys.time(), "%H:%M:%S"), "pid", Sys.getpid(), "task", i, tk$label, round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
cat("WORKER-DONE", Sys.getpid(), "\n")
