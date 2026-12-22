# Simulation study

Code for the simulation study of the paper: 14 scenarios and 13 procedures, 50 replications each.
The main table uses 400 training subjects and 8 visits. The supplementary tables use 4 and 12 visits
at 400 subjects, and 100 and 1,000 subjects at 8 visits. Every replication has 1,000 test subjects.

The scenarios are defined in `dreg_scenarios()` and simulated by `dreg_simulate_scenario()`
in `scenarios.R`. They vary the feature of the biomarker distribution that carries the
timing signal, the origin error, and the visit process and marker tails.

## Requirements

R with `survival`, `nlme`, `JMbayes2`, `ranger`, `survivalmodels` and `reticulate`. DeepSurv also needs Python with `torch` and `pycox`; point `RETICULATE_PYTHON` to that
Python. The scripts read the DReg source from this repository.

## Running a table

```sh
# one replicate of one scenario, without the slow comparators
Rscript smoke.R skewness fast
# task list: training size, visits, first and last replication, output file
Rscript make_tasks.R table 400 8 1 50 main_n400_k8.rds
# start 8 workers; each task writes one CSV file, and finished tasks are skipped
Rscript launch.R main_n400_k8.rds results/main_n400_k8 8
# rerun procedures that failed, then summarize
Rscript repair.R results/main_n400_k8
Rscript summarize.R results/main_n400_k8
```

Joint models take most of the time. A table takes many hours on one machine. Seeds depend only on
the scenario and the replication, so tables with the same training size share their subjects.

## Files

| File | Content |
|---|---|
| `scenarios.R` | The 14 scenarios and the data generator; not part of the package |
| `methods.R` | The 13 procedures and the metrics (mean AUC and integrated Brier score against the known event times) |
| `make_tasks.R` | Task lists; `candidates` instead of `table` holds each candidate kernel fixed |
| `launch.R`, `run_workers.sh`, `run_tasks.R` | Workers with a fixed split of the tasks |
| `run_shared_workers.sh`, `run_tasks_shared.R` | Workers that claim tasks as they go, for adding workers during a run |
| `repair.R` | Reruns failed procedures on their original seeds |
| `summarize.R` | Mean AUC by scenario and procedure |
| `smoke.R` | Quick check of one replicate |

## Procedures

DReg with Gaussian, Laplace and Matern-3/2 kernels; Cox regression on recorded age and on latent age
(oracle); mixed-model landmarking and joint models with all four markers (`full`) and with the weakest
marker only (`.mis`); random survival forest; DeepSurv; and Beran's estimator on recorded and latent age.
