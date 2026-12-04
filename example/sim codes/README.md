# Simulation study

This directory reproduces the simulation study of the paper on a local machine with the DReg
package. Method IDs keep the paper's `SILK-*` names; the package displays them as `DReg-*`.

## Scientific target

- Event times follow a Gompertz baseline hazard on attained latent age.
- The primary age comparison contrasts the age-only recorded and oracle Cox bases with
  SILK-Gaussian, whose calibrated age is learned from longitudinal biomarkers.
- `weak_stage` is a prespecified stage-null negative control: biomarkers contain neither latent-age
  nor frailty information. Its expected result is no systematic registration gain.
- Gaussian RBF is the primary exact characteristic kernel. Exact Laplace and Matern-3/2 kernels are
  paired robustness analyses using the same data, folds and Monte Carlo seeds.
- RSF and DeepSurv receive recorded age, baseline covariates and the current observed biomarker.
  DeepSurv uses a fixed CPU network, a training-only validation split and early stopping.

The simulation writes registration diagnostics for cross-fitted training subjects and held-out test
subjects. Inspect stage RMSE and stage R-squared, not shift correlation alone, before interpreting
prediction gains: when origin error is much more variable than latent age, even a nearly constant
stage estimate can correlate highly with the true shifts.

### Variables used by SILK

- The biomarker kernel uses all generated biomarker channels, `B1`–`B4`, jointly.
- Its biology-clock initializer uses one kernel on the complete longitudinal history, after a
  training-only ridge residualization on `X1`–`X4` and centered `X3^2`. The neighbourhood size is
  selected without survival outcomes by leave-one-out prediction of recorded landmark age.
- The conditional RKHS template takes candidate latent age, `X1`–`X4` and visit lag as inputs.
- In the published run the survival layer used calibrated attained age with `X1`–`X4` and centered
  `X3^2`, so SILK was not given a misspecified event model.

## One analysis in R

```r
library(DReg)
train <- dreg_simulate(n = 400, scenario_name = "mean_moderate", schedule_name = "m4", seed = 1)
test  <- dreg_simulate(n = 1000, scenario_name = "mean_moderate", schedule_name = "m4", seed = 2)
registration <- dreg_register(train$subjects, train$visits, shift_grid = make_shift_grid("mean_moderate"),
                              seed = 1, biomarker_kernel = "gaussian")
fit <- dreg_fit(train$subjects, train$visits, registration = registration, method = "SILK-Gaussian")
pred <- predict(fit, test$subjects, test$visits, horizons = 1:4)
evaluate_prediction_frame(pred)$summary
```

## Running the study

Install DReg (see the main README), then run from this directory:

```sh
Rscript run_local.R          # every task of the design
Rscript run_local.R 1:24     # a subset of task ids
Rscript fig.R                # figures from the collected summaries
```

Each task is one Monte Carlo replication of one design cell. `run_local.R` runs the tasks one
after another through `task.R`, then `collect.R` writes the summaries. Results go to `outputs/`
(or `SILK_OUT_DIR`). The full design (12 scenarios, three training sizes, a visit-number extension,
50 replications and 14 methods) takes days on one machine, so start small. These environment
variables shrink it:

| Variable | Effect |
|---|---|
| `SILK_N_REP` | Replications per design cell (default 50) |
| `SILK_N_TRAIN_GRID` | Training sizes, comma-separated (default `200,400,1000`) |
| `SILK_DESIGN_PHASES` | `primary`, `timepoint_extension`, or both (default) |
| `SILK_ONLY_METHODS` | Comma-separated subset of the method IDs below |
| `SILK_METHOD_CORES` | Methods fitted in parallel within a task (default 1) |
| `SILK_ALLOW_INCOMPLETE` | `true` lets `collect.R` summarize a partial run |

The published 50-replication run used the defaults except `SILK_PROFILE_SEARCH_RADIUS=0.5` (profile
search within half a year of the biomarker clock) and `SILK_DREG_TIME_SCALE=attained` (attained-age
Cox layer). Set both to reproduce it.

### Scenarios

| Scenario | Description |
|---|---|
| `no_error` | No origin error (calibration baseline) |
| `mean_moderate` | Mean-stage biomarkers, moderate error |
| `mean_severe` | Mean-stage biomarkers, severe error |
| `mean_strong_dense` | Strong mean signal, dense visits, severe error |
| `dist_moderate` | Distributional biomarkers, moderate error |
| `dist_large` | Distributional biomarkers, severe error |
| `dist_strong_dense` | Strong distributional signal, dense visits |
| `weak_stage` | Stage-null biomarker negative control |
| `biased_shift` | Biased origin shift (anchor misspecification) |
| `heavy_tail` | Heavy-tailed origin error |
| `asymmetric_shift` | Asymmetric origin error |
| `irregular_missing` | Irregular visits with missing data |

The scenario names are data-generating mechanisms only. A real-data fit uses a plausible
`shift_range` or explicit `shift_grid`.

### Methods

| Role | Methods | Longitudinal biomarkers in survival prediction? |
|---|---|---|
| Recorded-age bases | `Recorded-Cox`, `Recorded-Beran` | No |
| SILK registration kernels | `SILK-Gaussian`, `SILK-Laplace`, `SILK-Matern32` | Yes, for registration |
| Biomarker comparators | `MMLM-Correct`, `MMLM-Misspecified`, `JM-Correct`, `JM-Misspecified`, `RSF`, `DeepSurv`, `TimeError-Integrated-Landmark` | Yes |
| Latent-age oracle bases | `Oracle-Cox`, `Oracle-Beran` | No |

The four biomarker-free methods use only their stated age coordinate. The three SILK methods share
the survival layer, folds, seeds and tuning, so the registration kernel is the only difference.
`MMLM-Correct` and `JM-Correct` include `X1`–`X4` and centered `X3^2` in both submodels; their
misspecified partners keep only `X1` and `X2`. The comparators use `B1` as their longitudinal or
current biomarker, while SILK uses the joint `B1`–`B4` history.

## Outputs

- `raw/prediction_*`: predictions, metrics, paired contrasts and method status per task.
- `raw/registration_diagnostics_*`: shift and stage recovery by kernel and task.
- `summary/prediction_method_summary.csv`: Monte Carlo means by method and design cell.
- `summary/prediction_method_failure_summary.csv`: comparator failure audit.
- `summary/registration_diagnostics_summary.csv`: Monte Carlo means and MCSEs for registration.

`report_two_questions.R` reports the paper's two empirical questions (does registration correct the
clock, and how does SILK compare with the comparators). `dgm_biomarker_information.R` measures how
much latent-stage information the biomarkers carry in each scenario, and
`pilot_two_visit_resolution.R` is a pilot diagnostic for sparse visit schedules.
