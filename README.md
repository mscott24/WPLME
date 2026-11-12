# WPLME

<<<<<<< HEAD
R code for Wiener process linear mixed-effects models (WPLME). Random intercepts and slopes capture differences between patients, and the Wiener process captures within-patient fluctuations. Covariates can enter the mean trajectory and the diffusion variance rate.

The repository includes code for simulation studies and an application to ALS Functional Rating Scale–Revised (ALSFRS-R) scores from PRO-ACT. Random seeds are listed in the code. ALS analyses require the user to already have PRO-ACT data downloaded. 
=======
R code for a linear mixed-effects model with a Wiener process for longitudinal outcomes. Random intercepts and slopes capture differences between patients, and the Wiener process captures within-patient fluctuations. Covariates can enter the mean trajectory and the diffusion variance rate.

The repository includes simulation studies and an application to ALS Functional Rating Scale–Revised (ALSFRS-R) scores from PRO-ACT.
>>>>>>> 9b3fa8ed678e9f1867080b7a9d73290ba6702251

## Setup

Open `WPLME.Rproj` in RStudio. Run `renv::restore()` in the R console to install the package versions recorded in `renv.lock`.

<<<<<<< HEAD
## Running Your Own Model

Use `WPLME()` from `functions.R` to fit your own longitudinal data. The example .RData has one row per visit, with `Patient` as the patient ID, `t` as nonnegative numeric time, `Y` as the numeric outcome, and `covar` as a baseline predictor.

```r
source("functions/functions.R")
dat <- load("data/example_data.RData")

fit <- WPLME(
  fixed = Y ~ t * covar,
  data = dat,
  random = ~ t | Patient,
  diffusion = ~ covar,
  time = ~ t
)

summary(fit)
```

=======
>>>>>>> 9b3fa8ed678e9f1867080b7a9d73290ba6702251
## Scripts

| File | Purpose |
| --- | --- |
| `functions/functions.R` | Fit the model |
| `functions/run_simulations.R` | Run the simulations |
| `functions/proact_data_creation.R` | Prepare the PRO-ACT data |
| `functions/proact_analysis.R` | Analyze ALSFRS-R trajectories |
<<<<<<< HEAD
| `functions/make_figures.R` | Generate simulation figures |
| `functions/generate_example_data.R` | Generate synthetic data |

=======
| `functions/make_figures.R` | Generate figures |

Keep your local copy of the PRO-ACT data in `data/`, which Git ignores.
>>>>>>> 9b3fa8ed678e9f1867080b7a9d73290ba6702251
