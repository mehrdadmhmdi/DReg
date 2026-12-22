# Rscript summarize.R <results folder> [stage prefix]: mean AUC by scenario, configuration and method.
args <- commandArgs(TRUE)
f <- list.files(args[1], pattern = "\\.csv$", full.names = TRUE)
if (length(args) >= 2) f <- f[startsWith(basename(f), args[2])]
d <- do.call(rbind, lapply(f, function(x) { z <- utils::read.csv(x, stringsAsFactors = FALSE); z[, c("scenario", "rep", "n_train", "k", "method", "auc", "ibs", "seconds", "error", "corr", "rel_half", "label", "config")] }))
cat(length(f), "task files;", sum(nzchar(d$error) & !is.na(d$error)), "method errors\n")
if (any(nzchar(d$error) & !is.na(d$error))) print(utils::head(unique(d[nzchar(d$error) & !is.na(d$error), c("method", "error")]), 8))
d$cfg <- sub("__r[0-9]+$", "", d$label)
m <- stats::aggregate(auc ~ scenario + cfg + config + method, d, mean)
w <- stats::reshape(m, idvar = c("scenario", "cfg", "config"), timevar = "method", direction = "wide"); names(w) <- sub("^auc\\.", "", names(w))
comp <- intersect(c("MMLM full", "MMLM.mis", "JM full", "JM.mis", "Forest", "DeepSurv", "Recorded Cox", "Rec. Beran"), names(w))
w$best <- apply(w[, comp, drop = FALSE], 1L, max, na.rm = TRUE); w$best_name <- comp[apply(w[, comp, drop = FALSE], 1L, which.max)]
w$gain <- w[["DReg.Gaussian"]] - w$best
n <- stats::aggregate(rep ~ cfg, d[d$method == "DReg.Gaussian", ], length); w$reps <- n$rep[match(w$cfg, n$cfg)]
cr <- stats::aggregate(corr ~ cfg, d[d$method == "DReg.Gaussian", ], mean); w$corr <- cr$corr[match(w$cfg, cr$cfg)]
w <- w[order(w$scenario, -w$gain), ]
num <- vapply(w, is.numeric, logical(1)); w[num] <- lapply(w[num], round, 3)
top <- if (length(args) >= 3) as.integer(args[3]) else 6L
for (s in unique(w$scenario)) { cat("\n==", s, "\n"); z <- w[w$scenario == s, setdiff(names(w), c("scenario", "cfg"))]; print(utils::head(z, top), row.names = FALSE) }
saveRDS(w, file.path(args[1], paste0("summary_", if (length(args) >= 2) args[2] else "all", ".rds")))
