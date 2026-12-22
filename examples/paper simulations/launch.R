# Starts workers in the background on Windows or Linux:
#   Rscript launch.R <tasks.rds> <output folder> <number of workers>
args <- commandArgs(TRUE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
out <- normalizePath(args[2], mustWork = FALSE); dir.create(file.path(out, "logs"), recursive = TRUE, showWarnings = FALSE)
tasks <- normalizePath(args[1]); W <- as.integer(args[3])
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
venv <- file.path(path.expand("~"), ".virtualenvs", "silk-pycox-cpu", if (.Platform$OS.type == "windows") "Scripts/python.exe" else "bin/python")
if (.Platform$OS.type == "windows") venv <- file.path(Sys.getenv("USERPROFILE"), ".virtualenvs", "silk-pycox-cpu", "Scripts", "python.exe")
if (!nzchar(Sys.getenv("RETICULATE_PYTHON")) && file.exists(venv)) Sys.setenv(RETICULATE_PYTHON = venv)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
logs <- file.path(out, "logs", sprintf("worker_%d.log", seq_len(W) - 1L))
if (.Platform$OS.type == "windows") {
  # each worker gets its own minimized console, so it outlives the shell that started it
  cmd <- file.path(out, "logs", "start_workers.cmd")
  writeLines(c("@echo off", sprintf('start "dreg_worker_%d" /min "%s" "%s" "%s" "%s" %d %d "%s"', seq_len(W) - 1L, normalizePath(rscript),
                                    normalizePath(file.path(here, "run_tasks.R")), tasks, out, seq_len(W) - 1L, W, normalizePath(logs, mustWork = FALSE))), cmd)
  shell(shQuote(normalizePath(cmd)), wait = TRUE)
} else {
  for (i in seq_len(W)) system2(rscript, c(shQuote(file.path(here, "run_tasks.R")), shQuote(tasks), shQuote(out), i - 1L, W, shQuote(logs[i])),
                               wait = FALSE, stdout = FALSE, stderr = FALSE)
}
cat("started", W, "workers; results in", out, "\n")
