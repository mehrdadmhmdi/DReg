# Benchmark

Re-runs part of the paper with the installed DReg package and compares the
results with the published tables.

```sh
# from the repository root, with DReg installed
Rscript benchmark/sim_benchmark.R 5 no_error,mean_moderate,mean_severe,dist_large,weak_stage
cd example/real_datasets/MACS/analysis
MACS_RESULTS_DIR=../../../../benchmark/results/macs Rscript 01_analysis.R
MACS_RESULTS_DIR=../../../../benchmark/results/macs Rscript 02_results.R
cd -
Rscript benchmark/compare.R
```

`results/benchmark_summary.md` holds the comparison tables;
`results/benchmark_simulation.png` and `results/benchmark_macs.png` the figures.
The simulation uses the manuscript's seeds, a 0.5-year held-out search window
around the biomarker-clock initializer, the (1, X1) anchor, and the attained-age
Cox survival step. The MACS run uses the settings in `00_setup.R`.
