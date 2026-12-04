# DReg: distributional registration for survival prediction

When the recorded start of a disease process (seroconversion, diagnosis,
exposure) is off by an unknown amount that differs between people, a risk
model built on the recorded age inherits that error. **DReg** estimates each
person's origin shift from their biomarker history and predicts risk on the
corrected (calibrated) age.

How it works:

1. A kernel mean embedding template learns what the biomarker distribution
   looks like at each latent age.
2. Each subject's biomarker visits are slid along the age axis. The shift
   whose aligned history best matches the template is that subject's
   estimated origin shift. Shifts are cross-fitted so that a subject's
   template never saw that subject.
3. A survival model on the calibrated landmark age, covariates and current
   biomarker values gives absolute risks at chosen horizons. It is a Cox
   model by default, or Beran's conditional Kaplan–Meier estimator with
   `survival_model = "beran"`.

No error distribution has to be specified, only a range of plausible shifts.

## Installation

```r
# install.packages("remotes")
remotes::install_git("https://github.com/mehrdadmhmdi/DReg")
```

DReg needs R 3.5.0 or later. The install also brings in any of these
packages that are missing:

- `ggplot2` (3.4.0 or later), for the plots, along with its own dependencies
- `rlang`
- `survival`, for the Cox models (normally already included with R)

It also uses `stats`, `utils`, `graphics`, `grDevices`, `grid` and `parallel`,
which come with every R installation. `testthat`, `withr` and `pkgload` are
needed only to run the package tests.

## Toy example

```r
library(DReg)

# Simulated cohort with a known origin error (sd 6 years)
train <- dreg_simulate(150, "mean_moderate", seed = 1)
test  <- dreg_simulate(100, "mean_moderate", seed = 2)
head(train$subjects)  # id, A_obs (recorded landmark age), U (follow-up), delta (event), X1..X4
head(train$visits)    # id, visit, A_obs_il (recorded age at the visit), B1..B4 (biomarkers)

# Fit: registration + survival layer (about 10 seconds)
fit <- dreg_fit(train$subjects, train$visits, shift_range = c(-8, 8), seed = 1)
fit

# Estimated origin shifts of new subjects versus the simulated truth
shifts <- predict(fit$registration, test$visits)
cor(shifts$e_hat, test$subjects$eps[match(shifts$id, test$subjects$id)])  # about 0.7

# Absolute risk 1 to 4 years after the landmark
pred <- predict(fit, test$subjects, test$visits, horizons = 1:4)

# Censoring-aware evaluation: IPCW AUC, Brier score, calibration
ev <- dreg_evaluate(pred)
ev

# Beran's estimator instead of Cox, reusing the same registration
fit_beran <- dreg_fit(train$subjects, train$visits,
                      registration = fit$registration, survival_model = "beran")
dreg_evaluate(predict(fit_beran, test$subjects, test$visits, horizons = 1:4))

# Plots
plot(fit)                     # cross-fitted shifts ("ages" and "gap" also available)
plot(ev)                      # AUC by horizon ("brier", "calibration")
plot(pred)                    # risk curves of a few subjects
plot(dreg_profiles(fit, test$visits, ids = 1:4))  # registration loss over candidate shifts
```

## Your own data

You need two tables. The subject table has one row per person with the
recorded landmark age, the follow-up time after the landmark, the event
indicator and covariates. The visit table has one row per biomarker
measurement with the recorded age at the visit. Map your column names with
`dreg_spec()`:

```r
spec <- dreg_spec(
  subject_id = "pid", recorded_age = "age_landmark",
  event_time = "followup", event = "aids",
  visit_number = NULL,                  # number visits by age within person
  visit_age = "age_visit", visit_lag = NULL,
  biomarker_cols = c("cd4", "cd8"),
  covariate_cols = c("age_entry", "nonwhite")
)
fit <- dreg_fit(subjects, visits, shift_range = c(-10, 10), seed = 1, data_spec = spec)
```

Covariates must be numeric (code categories as 0/1 columns) and complete.
Check the gap diagnostics (`fit$registration$train_stage$gap_q1`,
`plot(fit, type = "gap")`). A small gap means that different shifts fit the
biomarker history almost equally well, so that subject's shift is weakly
identified. Tuning options are listed in `names(dreg_default_options())` and
set with `dreg_options()`. Registration uses all available cores; set
`dreg_options(N_CORES = 1)` to run serially.

## Reproducing the paper

`example/sim codes/` holds the simulation study and
`example/real_datasets/MACS/` the MACS analysis. `benchmark/` re-runs a subset
of both with this package version and compares the results with the published
tables.
