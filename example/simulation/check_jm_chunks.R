# Checks that predicting test subjects in chunks gives the same joint-model risks as one at a time.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))); root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "R", "simulation-scenarios.R")); source(file.path(here, "methods.R"))
dat <- dreg_simulate_scenario(430L, "monotone_mean", k = 8L, seed = 11L); S <- dat$subjects; V <- dat$visits
tr <- S[1:400, ]; te <- S[401:430, ]; vtr <- V[V$id %in% tr$id, ]; vte <- V[V$id %in% te$id, ]
set.seed(1); a <- jm_risk(tr, vtr, te, vte, c("B1", "B2"), chunk = 30L)
set.seed(1); b <- jm_risk(tr, vtr, te, vte, c("B1", "B2"), chunk = 1L)
cat("chunked vs single: max abs diff", round(max(abs(a - b)), 4), " corr", round(cor(as.vector(a), as.vector(b)), 5), " mean risk", round(mean(a), 3), round(mean(b), 3), "\n")
