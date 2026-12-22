# Reruns the procedures that failed in a results folder and replaces their rows:
#   Rscript repair.R <results folder>
args <- commandArgs(TRUE)
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))); root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "R", "pooled-registration.R")); source(file.path(here, "scenarios.R")); source(file.path(here, "methods.R"))
files <- normalizePath(list.files(args[1], pattern = "\\.csv$", full.names = TRUE)); setwd(tempdir())
for (f in files) {
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  bad <- which(!is.na(d$error) & nzchar(d$error))
  if (!length(bad)) next
  new <- run_replicate(d$scenario[1], d$rep[1], d$n_train[1], 1000L, d$k[1], NULL, d$method[bad], d$seed[1], list(ridge = 1e-4))
  for (i in bad) { j <- match(d$method[i], new$method); for (cn in intersect(names(new), names(d))) d[i, cn] <- new[j, cn] }
  utils::write.csv(d, f, row.names = FALSE)
  cat(basename(f), ":", paste(d$method[bad], collapse = ", "), "->", paste(ifelse(nzchar(new$error) & !is.na(new$error), "still failing", "ok"), collapse = ", "), "\n")
}
cat("REPAIR-DONE\n")
