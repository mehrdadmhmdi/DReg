# DReg: distributional registration for survival prediction

When the recorded start of a disease process (seroconversion, diagnosis, exposure) is off by an
unknown amount that differs between people, a risk model built on the recorded age inherits that
error. **DReg** estimates each person's origin shift from their biomarker history and predicts risk
on the corrected (calibrated) age. No error distribution is needed, only a range of plausible shifts.

1. A kernel mean embedding template learns the biomarker distribution at each latent age.
2. Each subject's visits are slid along the age axis, and the best-matching shift is that subject's
   origin shift. Shifts are cross-fitted, so a subject's template never saw that subject.
3. A survival model on the calibrated landmark age, covariates and current biomarker values gives
   absolute risks at chosen horizons: a Cox model by default, or Beran's conditional Kaplan–Meier
   estimator with `survival_model = "beran"`.

## Installation

```r
# install.packages("remotes")
remotes::install_git("https://github.com/mehrdadmhmdi/DReg")
```

DReg needs R 3.5.0 or later and installs any missing `ggplot2` (3.4.0 or later), `rlang` and
`survival`. It also uses `stats`, `utils`, `graphics`, `grDevices`, `grid` and `parallel`, which come
with R.

## Toy example

```r
library(DReg)
# Simulated cohorts with a known origin error (sd 6 years)
train <- dreg_simulate(150, "mean_moderate", seed = 1)
test  <- dreg_simulate(100, "mean_moderate", seed = 2)
head(train$subjects)  # id, A_obs (recorded landmark age), U (follow-up), delta (event), X1..X4
head(train$visits)    # id, visit, A_obs_il (recorded age at the visit), B1..B4 (biomarkers)
# Registration + Cox survival layer (about 10 seconds)
fit <- dreg_fit(train$subjects, train$visits, shift_range = c(-8, 8), seed = 1)
# Estimated origin shifts of new subjects versus the simulated truth (correlation about 0.7)
shifts <- predict(fit$registration, test$visits)
cor(shifts$e_hat, test$subjects$eps[match(shifts$id, test$subjects$id)])
# Absolute risk 1 to 4 years after the landmark, and censoring-aware evaluation
pred <- predict(fit, test$subjects, test$visits, horizons = 1:4)
ev <- dreg_evaluate(pred)
# Beran's estimator instead of Cox, reusing the same registration
fit_beran <- dreg_fit(train$subjects, train$visits,
                      registration = fit$registration, survival_model = "beran")
dreg_evaluate(predict(fit_beran, test$subjects, test$visits, horizons = 1:4))
# Plots
plot(fit)                                         # cross-fitted shifts
plot(ev)                                          # AUC by horizon
plot(pred)                                        # risk curves of a few subjects
plot(dreg_profiles(fit, test$visits, ids = 1:4))  # registration loss over candidate shifts
```

## The estimator in the paper

`dreg_pooled_register()` is the registration used in the paper's simulation study. It pools one
age-indexed template over all visits and chooses the biomarker kernel from the data. The candidates
are a kernel on the full marker vector and the average of kernels on every single marker, every pair
and the full vector, each at three bandwidths. The chosen kernel is the one whose shifts from a
subject's odd and even visits agree best across training subjects (split-half reliability). Event
outcomes are not used.

```r
library(DReg)
library(survival)
# The timing signal is in the skewness of the biomarkers, not in their means
train <- dreg_simulate_scenario(150, "skewness", seed = 1)
test  <- dreg_simulate_scenario(100, "skewness", seed = 2)
# Registration with kernel selection (about a minute)
reg <- dreg_pooled_register(train$subjects, train$visits, test$subjects, test$visits,
                            kernel = "gaussian", shift_range = c(-8, 8), shift_step = 0.25,
                            ridge = 1e-4, seed = 1)$gaussian
reg$selected      # chosen kernel family and bandwidth multiplier
reg$reliability   # split-half reliability of every candidate
# Cox model on the calibrated age, the recorded age and the baseline covariates
train$subjects$calibrated <- reg$train$calibrated_age   # cross-fitted
test$subjects$calibrated  <- reg$new$calibrated_age
cox <- coxph(Surv(U, delta) ~ calibrated + A_obs + X1 + X2 + X3 + X4 + X3_sq, train$subjects)
risk4 <- 1 - summary(survfit(cox, newdata = test$subjects), times = 4)$surv[1, ]
```

`dreg_scenarios()` lists the 14 scenarios of the simulation study. By default the markers are
residualized on `X1`, `X2`, `X3`, `X4` and `X3_sq`, the simulated baseline terms. For your own data,
set `covariates`, `anchor` and `biomarkers` to your column names. `dreg_fit()` uses one fixed kernel
and handles the survival model, prediction and plots for you.

## Your own data

You need a subject table (one row per person: recorded landmark age, follow-up after the landmark,
event indicator, covariates) and a visit table (one row per biomarker measurement with the recorded
age at the visit). Map your column names with `dreg_spec()`:

```r
spec <- dreg_spec(subject_id = "pid", recorded_age = "age_landmark",
                  event_time = "followup", event = "aids",
                  visit_number = NULL, visit_age = "age_visit", visit_lag = NULL,
                  biomarker_cols = c("cd4", "cd8"), covariate_cols = c("age_entry", "nonwhite"))
fit <- dreg_fit(subjects, visits, shift_range = c(-10, 10), seed = 1, data_spec = spec)
```

Covariates must be numeric (code categories as 0/1 columns) and complete. A small registration gap
(`plot(fit, type = "gap")`) means several shifts fit a subject's history almost equally well, so
that shift is weakly identified. Registration uses all cores; `dreg_options(N_CORES = 1)` runs it
serially.

## Reference

### Fitting and prediction

| Function | Description |
|---|---|
| `dreg_fit()` | Fit a DReg risk model: registration plus a Cox or Beran survival layer |
| `predict()` on a `dreg` fit | Predicted absolute risk of new subjects at chosen horizons |
| `dreg_register()` | Estimate origin shifts by registration alone, with one fixed kernel |
| `dreg_pooled_register()` | Registration of the paper's simulation study: pooled template, kernel chosen by split-half reliability |
| `predict()` on a `dreg_registration` | Origin shifts of new subjects, with registration-gap diagnostics |

### Evaluation

| Function | Description |
|---|---|
| `dreg_evaluate()` | AUC, Brier score and calibration by horizon, weighted for censoring (IPCW) |
| `evaluate_prediction_frame()` | Simulation metrics when every outcome is known: per horizon, per replicate and paired across methods |

### Plots and diagnostics

| Function | Description |
|---|---|
| `plot()` on a `dreg` fit | Cross-fitted shifts, calibrated against recorded ages, or registration gaps (`type`) |
| `plot()` on predictions | Predicted risk curves of a few subjects |
| `plot()` on an evaluation | AUC, Brier score or calibration by horizon (`type`) |
| `dreg_profiles()` | Registration loss over candidate shifts for chosen subjects; `plot()` draws it |
| `theme_dreg()`, `method_palette()` | ggplot2 theme and method colours used by the plots |

### Data and settings

| Function | Description |
|---|---|
| `dreg_spec()` | Map your column names and choose covariates and survival biomarkers |
| `dreg_features()` | Feature matrix of the survival layer (stage, covariates, current biomarkers) |
| `dreg_simulate()` | Simulated cohort with a known origin error, for examples |
| `dreg_simulate_scenario()`, `dreg_scenarios()` | Data sets and scenario definitions of the paper's simulation study |
| `dreg_options()`, `dreg_opt()`, `dreg_default_options()` | Set, read and list tuning options |
| `dreg_detect_cores()` | Number of usable CPU cores |
| `fit_residual_cox()`, `predict_residual_cox_risk()` | Residual-time Cox layer on a feature matrix you supply |

## Reproducing the paper

- [`example/simulation/`](example/simulation/README.md): the simulation study.
- [`example/real_datasets/MACS/`](example/real_datasets/MACS/README.md): the MACS data and analysis.
