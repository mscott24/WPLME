# generate_example_data.R 
# Author: Matthew R. Scott
# 
# Data-generating model for WPLME()
#
# Covar: binary 1:1
# Fixed effects: E[Y_ij | t_ij, covar_i] = 40 - 1 * t_ij + 0.5 * covar_i + 0.3 * t_ij * covar_i
# Diffusion: log(sigma_i^2) = log(0.75) + log(0.7) * covar_i
# Random effects: u_i0 + t * u_i1, where [u_0i; u_1i] are normally distributed with 
#   mean [0; 0] and covariance matrix [0.5, 0.1; 0.1, 0.05].
# Measurement error: epsilon_ij ~ N(0, 0.5). 

set.seed(2026)

n_patients <- 200
visit_times <- 0:10
n_visits <- length(visit_times)
dt <- diff(c(0, visit_times))
patient_covar <- rep(0:1, length.out = n_patients)
Psi <- matrix(c(0.50, 0.1, 0.1, 0.05), nrow = 2)
random_effects <- matrix(rnorm(2 * n_patients), ncol = 2) %*% chol(Psi)
dat <- do.call(rbind, lapply(seq_len(n_patients), function(i) {
  covar <- patient_covar[i]
  mean_trajectory <- 40 - 1 * visit_times + 0.50 * covar + 0.30 * visit_times * covar
  random_trajectory <- random_effects[i, 1] + random_effects[i, 2] * visit_times
  diffusion_rate <- 0.75 * 0.70^covar
  wiener <- cumsum(rnorm(n_visits, sd = sqrt(diffusion_rate * dt)))
  error <- rnorm(n_visits, sd = sqrt(0.50))
  data.frame(
    Patient = i,
    t = visit_times,
    Y = mean_trajectory + random_trajectory + wiener + error,
    covar = covar
  )
}))

dir.create("data", showWarnings = FALSE)
save(dat, file = "data/example_data.RData")

source("functions/functions.R")
fit <- WPLME(
  fixed = Y ~ t * covar,
  data = dat,
  random = ~ t | Patient,
  diffusion = ~ covar,
  time = ~ t
)
summary(fit)
