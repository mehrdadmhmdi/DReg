#!/usr/bin/env Rscript
# =============================================================================
# compare.R
# Compares the benchmark reruns with the published tables and writes
# benchmark/results/benchmark_summary.md plus two figures.
# Run from the repository root after sim_benchmark.R and the MACS scripts.
# =============================================================================

suppressPackageStartupMessages({
  library(DReg)
  library(ggplot2)
})
res_dir <- file.path("benchmark", "results")

# ---------------------------------------------------------------- simulation
# Published values: Tables sim-registration and sim-main (panel A), means of
# 50 replications at n_train = 400, n_test = 1000, Gaussian kernel.
paper_reg <- data.frame(
  scenario = c("no_error", "mean_moderate", "mean_severe", "dist_large", "weak_stage"),
  recorded_rmse = c(0.00, 6.02, 12.03, 12.04, 12.13),
  calibrated_rmse = c(0.55, 0.87, 2.36, 2.74, 12.13),
  rho = c(NA, 0.991, 0.982, 0.975, 0.001),
  bias = c(0.01, 0.08, -0.02, -0.03, 0.08),
  boundary = c(0.000, 0.001, 0.012, 0.011, 0.000)
)
paper_perf <- rbind(
  data.frame(method = "SILK-Gaussian",
             scenario = paper_reg$scenario,
             ibs = c(0.0723, 0.0757, 0.0838, 0.0903, 0.1300),
             auc = c(0.865, 0.854, 0.827, 0.770, 0.645)),
  data.frame(method = "Recorded-Cox",
             scenario = paper_reg$scenario,
             ibs = c(0.0840, 0.1255, 0.1337, 0.1337, 0.1334),
             auc = c(0.815, 0.599, 0.559, 0.551, 0.554)),
  data.frame(method = "Oracle-Cox",
             scenario = paper_reg$scenario,
             ibs = c(0.0840, 0.0837, 0.0835, 0.0843, 0.0834),
             auc = c(0.815, 0.815, 0.819, 0.814, 0.811))
)

read_all <- function(pattern) {
  files <- list.files(res_dir, pattern = pattern, full.names = TRUE)
  do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
}
metrics <- read_all("^sim_.*_replicate_metrics\\.csv$")
registration <- read_all("^sim_.*_registration\\.csv$")

se <- function(x) stats::sd(x) / sqrt(length(x))
fmt <- function(x, d) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d))
label <- c(no_error = "No error", mean_moderate = "Mean, moderate",
           mean_severe = "Mean, severe", dist_large = "Distribution, severe",
           weak_stage = "Weak signal")

reg_rows <- lapply(paper_reg$scenario, function(s) {
  r <- registration[registration$scenario == s, , drop = FALSE]
  p <- paper_reg[paper_reg$scenario == s, ]
  data.frame(
    Scenario = label[[s]], Reps = nrow(r),
    `Recorded RMSE` = fmt(mean(r$recorded_stage_rmse), 2),
    `Calibrated RMSE (paper)` = paste0(fmt(mean(r$stage_rmse), 2), " (", fmt(p$calibrated_rmse, 2), ")"),
    `rho (paper)` = paste0(fmt(mean(r$shift_correlation), 3), " (", fmt(p$rho, 3), ")"),
    `Bias (paper)` = paste0(fmt(mean(r$shift_bias), 2), " (", fmt(p$bias, 2), ")"),
    `Boundary (paper)` = paste0(fmt(100 * mean(r$boundary_fraction), 1), "% (",
                                fmt(100 * p$boundary, 1), "%)"),
    check.names = FALSE
  )
})
reg_table <- do.call(rbind, reg_rows)

perf <- do.call(rbind, lapply(split(metrics, list(metrics$scenario, metrics$method), drop = TRUE),
  function(z) data.frame(method = z$method[1], scenario = z$scenario[1], reps = nrow(z),
                         ibs = mean(z$integrated_brier_score), ibs_se = se(z$integrated_brier_score),
                         auc = mean(z$mean_auc), auc_se = se(z$mean_auc))))
perf <- merge(perf, paper_perf, by = c("method", "scenario"), suffixes = c("", "_paper"))

# Same-seed check: the published per-replicate files of the confirmatory run
# share task ids and seeds with the rerun. Skipped when they are absent.
pub_raw <- file.path("example", "results", "outputs-confirmatory-50rep", "raw")
same_seed <- NULL
if (dir.exists(pub_raw)) {
  pub_file <- function(kind, task) file.path(pub_raw, sprintf("%s_task_%04d.csv", kind, task))
  diffs <- do.call(rbind, lapply(seq_len(nrow(registration)), function(i) {
    r <- registration[i, ]
    p <- utils::read.csv(pub_file("registration_diagnostics", r$task_id))
    p <- p[p$sample_role == "test_heldout" & p$biomarker_kernel == r$biomarker_kernel, ]
    pm <- utils::read.csv(pub_file("prediction_metrics", r$task_id))
    m <- metrics[metrics$scenario == r$scenario & metrics$rep == r$rep, ]
    m <- merge(m, pm, by = "method", suffixes = c("", "_pub"))
    data.frame(scenario = r$scenario, rep = r$rep,
               rmse = abs(r$stage_rmse - p$stage_rmse),
               auc = max(abs(m$mean_auc - m$mean_auc_pub)),
               ibs = max(abs(m$integrated_brier_score - m$integrated_brier_score_pub)))
  }))
  first_n <- sapply(paper_reg$scenario, function(s) {
    tasks <- registration$task_id[registration$scenario == s]
    mean(sapply(tasks, function(t) {
      pm <- utils::read.csv(pub_file("prediction_metrics", t))
      pm$mean_auc[pm$method == "SILK-Gaussian"]
    }))
  })
  same_seed <- c(
    sprintf(paste("Same-seed check against `%s`: over %d scenario-replicates, the largest",
                  "absolute difference is %.1e in test calibrated RMSE, %.1e in mean AUC and",
                  "%.1e in IBS (all three methods)."),
            pub_raw, nrow(diffs), max(diffs$rmse), max(diffs$auc), max(diffs$ibs)),
    "Differences from the paper columns therefore reflect which replicates were rerun.",
    paste0("Published DReg (Gaussian) AUC over the same replicates: ",
           paste(sprintf("%s %.3f", label[names(first_n)], first_n), collapse = ", "), ".")
  )
}
method_name <- c("SILK-Gaussian" = "DReg (Gaussian)", "Recorded-Cox" = "Recorded-age Cox",
                 "Oracle-Cox" = "Oracle (latent-age) Cox")
perf$Method <- method_name[perf$method]
perf <- perf[order(match(perf$scenario, paper_reg$scenario), match(perf$method, names(method_name))), ]
perf_table <- data.frame(
  Scenario = label[perf$scenario], Method = perf$Method, Reps = perf$reps,
  `IBS rerun (SE)` = paste0(fmt(perf$ibs, 4), " (", fmt(perf$ibs_se, 4), ")"),
  `IBS paper` = fmt(perf$ibs_paper, 4),
  `AUC rerun (SE)` = paste0(fmt(perf$auc, 3), " (", fmt(perf$auc_se, 3), ")"),
  `AUC paper` = fmt(perf$auc_paper, 3),
  check.names = FALSE
)

plot_sim <- rbind(
  data.frame(perf[, c("Method", "scenario")], source = "Rerun (5 reps, ±2 SE)",
             metric = "Mean AUC", value = perf$auc, lo = perf$auc - 2 * perf$auc_se,
             hi = perf$auc + 2 * perf$auc_se),
  data.frame(perf[, c("Method", "scenario")], source = "Paper (50 reps)",
             metric = "Mean AUC", value = perf$auc_paper, lo = NA, hi = NA),
  data.frame(perf[, c("Method", "scenario")], source = "Rerun (5 reps, ±2 SE)",
             metric = "Integrated Brier score", value = perf$ibs,
             lo = perf$ibs - 2 * perf$ibs_se, hi = perf$ibs + 2 * perf$ibs_se),
  data.frame(perf[, c("Method", "scenario")], source = "Paper (50 reps)",
             metric = "Integrated Brier score", value = perf$ibs_paper, lo = NA, hi = NA)
)
plot_sim$Scenario <- factor(label[plot_sim$scenario], levels = rev(label))
g_sim <- ggplot(plot_sim, aes(.data$value, .data$Scenario, colour = .data$Method,
                              shape = .data$source)) +
  geom_errorbar(aes(xmin = .data$lo, xmax = .data$hi), width = 0.2, orientation = "y", na.rm = TRUE,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_shape_manual(values = c(`Paper (50 reps)` = 4, `Rerun (5 reps, ±2 SE)` = 16)) +
  scale_colour_manual(values = c(`DReg (Gaussian)` = "#FF5F05",
                                 `Recorded-age Cox` = "#7F7F7F",
                                 `Oracle (latent-age) Cox` = "#13294B")) +
  facet_wrap(~metric, scales = "free_x") +
  labs(x = NULL, y = NULL, colour = NULL, shape = NULL,
       title = "Simulation: DReg 0.2.0 rerun versus the published table",
       subtitle = "n_train = 400, n_test = 1000, manuscript seeds") +
  theme_dreg(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(res_dir, "benchmark_simulation.png"), g_sim, width = 11, height = 6, dpi = 200)

# ---------------------------------------------------------------------- MACS
macs_paper_file <- file.path("example", "real_datasets", "MACS", "analysis", "results",
                             "macs_metrics_per_horizon.csv")
macs_new_file <- file.path(res_dir, "macs", "macs_metrics_per_horizon.csv")
macs_table <- NULL
if (file.exists(macs_new_file)) {
  landmark_auc <- function(file, source) {
    m <- utils::read.csv(file, stringsAsFactors = FALSE)
    out <- stats::aggregate(cbind(auc = auc_pooled, brier = brier_pooled) ~ method + landmark_time,
                            data = m, FUN = mean)
    out$source <- source
    out
  }
  macs <- rbind(landmark_auc(macs_paper_file, "Published run"),
                landmark_auc(macs_new_file, "Rerun"))
  # Published Table macs-landmark (IPCW AUC averaged over h = 1, 2, 3, 5).
  paper_tab <- data.frame(
    method = rep(c("SILK-Cox", "Cox-Recorded", "MMLM-Recorded"), each = 4),
    landmark_time = rep(c(1, 2, 3, 5), 3),
    auc_table = c(0.606, 0.741, 0.768, 0.768, 0.439, 0.472, 0.496, 0.545,
                  0.671, 0.756, 0.775, 0.797)
  )
  wide <- stats::reshape(macs[, c("method", "landmark_time", "source", "auc")],
                         idvar = c("method", "landmark_time"), timevar = "source",
                         direction = "wide")
  wide <- merge(wide, paper_tab, all.x = TRUE)
  wide <- wide[order(wide$method, wide$landmark_time), ]
  macs_table <- data.frame(
    Method = wide$method, Landmark = wide$landmark_time,
    `AUC paper table` = fmt(wide$auc_table, 3),
    `AUC published run` = fmt(wide$`auc.Published run`, 3),
    `AUC rerun` = fmt(wide$auc.Rerun, 3),
    Difference = fmt(wide$auc.Rerun - wide$`auc.Published run`, 3),
    check.names = FALSE
  )
  means <- stats::aggregate(auc ~ method + source, data = macs, FUN = mean)
  macs$Landmark <- factor(paste0(macs$landmark_time, " y"))
  g_macs <- ggplot(macs, aes(.data$Landmark, .data$auc, colour = .data$method,
                             shape = .data$source, group = interaction(.data$method, .data$source))) +
    geom_line(aes(linetype = .data$source)) + geom_point(size = 2.6) +
    scale_shape_manual(values = c(`Published run` = 4, Rerun = 16)) +
    labs(x = "Disease-duration landmark", y = "IPCW AUC (mean over horizons)",
         colour = NULL, shape = NULL, linetype = NULL,
         title = "MACS: DReg 0.2.0 rerun versus the published analysis") +
    theme_dreg(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical")
  ggsave(file.path(res_dir, "benchmark_macs.png"), g_macs, width = 9, height = 6, dpi = 200)
}

# ------------------------------------------------------------------- report
md_table <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
lines <- c(
  "# Benchmark: DReg 0.2.0 against the published results", "",
  paste("Generated", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Simulation, registration accuracy (held-out test subjects)", "",
  md_table(reg_table), "",
  "## Simulation, prediction (IBS lower is better, mean AUC higher is better)", "",
  md_table(perf_table), "",
  if (!is.null(same_seed)) c(same_seed, ""),
  "![simulation](benchmark_simulation.png)", ""
)
if (!is.null(macs_table)) {
  lines <- c(lines, "## MACS, IPCW AUC by landmark (mean over horizons 1, 2, 3, 5 years)", "",
             md_table(macs_table), "", "![macs](benchmark_macs.png)", "")
}
writeLines(lines, file.path(res_dir, "benchmark_summary.md"))
cat(lines, sep = "\n")
