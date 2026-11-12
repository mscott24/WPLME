# WPLME

R code for a linear mixed-effects model with a Wiener process for longitudinal outcomes. Random intercepts and slopes capture differences between patients, and the Wiener process captures within-patient fluctuations. Covariates can enter the mean trajectory and the diffusion variance rate.

The repository includes simulation studies and an application to ALS Functional Rating Scale–Revised (ALSFRS-R) scores from PRO-ACT.

## Setup

Open `WPLME.Rproj` in RStudio. Run `renv::restore()` in the R console to install the package versions recorded in `renv.lock`.

## Scripts

| File | Purpose |
| --- | --- |
| `functions/functions.R` | Fit the model |
| `functions/run_simulations.R` | Run the simulations |
| `functions/proact_data_creation.R` | Prepare the PRO-ACT data |
| `functions/proact_analysis.R` | Analyze ALSFRS-R trajectories |
| `functions/make_figures.R` | Generate figures |

Keep your local copy of the PRO-ACT data in `data/`, which Git ignores.
