# Quick check of one replicate: Rscript smoke.R <scenario> <methods: fast|all|comma list> [n_train] [k]
args <- commandArgs(TRUE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "R", "pooled-registration.R")); source(file.path(here, "scenarios.R")); source(file.path(here, "methods.R"))
m <- if (args[2] == "fast") FAST_METHODS else if (args[2] == "all") ALL_METHODS else strsplit(args[2], ",")[[1]]
n <- if (length(args) >= 3) as.integer(args[3]) else 400L; k <- if (length(args) >= 4) as.integer(args[4]) else 8L
print(extSoftVersion()[c("BLAS")]); print(La_library())
res <- run_replicate(args[1], 1L, n, 1000L, k, NULL, m, seed = 990000001L)
print(res[, c("scenario", "method", "auc", "ibs", "seconds", "corr", "rmse", "rmse_recorded", "sel_family", "sel_bw", "rel_half", "error")], digits = 3)
