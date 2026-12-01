# proact_analysis.R
# Author: Matthew R. Scott
#
# Load and run Wiener process mixed-effect models on the proact sample

library(dplyr)
source("functions.R")
input_file <- "/Users/mattscott/Desktop/Dissertation/proact_2026/dat_frs_joint.RData"
load(input_file)

frs <- dat$frs %>%
  filter(t > 0)

patients <- frs %>%
  distinct(Patient, Age, Onset_Duration, frs_bl) %>%
  mutate(across(c(Age, Onset_Duration, frs_bl), ~ .x - mean(.x)))

frs <- frs %>%
  dplyr::select(-Age, -Onset_Duration, -frs_bl) %>%
  left_join(patients, by = "Patient")

fixed <- Y ~ t * (Sex + Subject_used_Riluzole + Age + Onset_Duration + frs_bl + Bulbar)

# Conventional LME and constant diffusion Wiener model comparison
l0 <- nlme::lme(fixed, random = ~ t | Patient, data = frs, method = "ML", na.action = na.omit)
summary(l0)

l1 <- WPLME(fixed, diffusion = ~ 1, random = ~ 0 | Patient, time = ~ t, data = frs, na.action = na.omit)
summary(l1)

AIC(l0, l1)

# Full mixed-effects Wiener process model
l2 <- WPLME(fixed, diffusion = ~ Onset_Duration + Bulbar, random = ~ t | Patient, time = ~ t, data = frs, na.action = na.omit)
summary(l2)
confint(l2)
confint(l2, component = "variance")
diffusion_effects <- exp(cbind(estimate = coef(l2, component = "diffusion"), confint(l2, component = "diffusion")))
print(diffusion_effects)

AIC(l0, l2)

# Quadratic sensitivity analysis
fixed_quad <- update(fixed, . ~ . + I(t^2) + I(t^2):Bulbar + I(t^2):Onset_Duration)
l3 <- WPLME(fixed_quad, diffusion = ~ Onset_Duration + Bulbar, random = ~ t | Patient, time = ~ t, data = frs, na.action = na.omit)
summary(l3)
confint(l3)
confint(l3, component = "variance")
diffusion_effects <- exp(cbind(estimate = coef(l3, component = "diffusion"), confint(l3, component = "diffusion")))
print(diffusion_effects)