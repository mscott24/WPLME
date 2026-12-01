# proact_data_creation.R
# Author: Matthew R. Scott
#
# Creates a dataset for WPLME PRO-ACT analyses. 
# 
# Notes:
# -Only placebo-arm patients age < 80 years, onset duration < 3 years, 
# two post-baseline follow-up ALSFRS-R assessments, and complete covariate data
# were included.
# -The dataset retains baseline in Y. This is removed and adjusted for in the 
# analysis code.
# -Time zero is each participant's first valid ALSFRS-R assessments. 
# -Patients are administratively censored at 24 months.

# Survival information is also included for future joint models. Patients with 
# unknown death records are censored at their last ALSFRS-R assessment. 57 
# patients were recorded dead but did not have death dates. They are censored 
# at their last ALSFRS-R visit.

library(dplyr)
data_dir <- "/Users/mattscott/Desktop/Dissertation/proact_2026"
output_file <- file.path(data_dir, "dat_frs_joint.RData")

# Required covariates across both analyses.
model_covariates <- c("Age", "Sex", "Subject_used_Riluzole",
                      "Onset_Duration", "Bulbar", "frs_bl")

read_proact <- function(name) read.csv(
  file.path(data_dir, paste0("F_PROACT_", name, ".csv")),
  stringsAsFactors = FALSE, colClasses = c(subject_id = "character"))

# One record per participant for the baseline covariates.
demog <- read_proact("DEMOGRAPHICS") %>%
  transmute(Patient = subject_id, Age = as.numeric(Age),
            Sex = match(Sex, c("Female", "Male")) - 1L) %>%
  distinct(Patient, .keep_all = TRUE)
trt <- read_proact("TREATMENT") %>%
  transmute(Patient = subject_id, Study_Arm) %>%
  distinct(Patient, .keep_all = TRUE)
hist <- read_proact("ALSHISTORY") %>%
  transmute(Patient = subject_id, Onset_Months = as.numeric(Onset_Delta) / 30.44,
            Site_of_Onset, Bulbar = case_when(
              grepl("non.?bulbar", Site_of_Onset, ignore.case = TRUE) ~ 0L,
              grepl("bulbar", Site_of_Onset, ignore.case = TRUE) ~ 1L,
              grepl("limb|spinal|other", Site_of_Onset, ignore.case = TRUE) ~ 0L,
              TRUE ~ NA_integer_)) %>%
  distinct(Patient, .keep_all = TRUE)
dth <- read_proact("DEATHDATA") %>%
  transmute(Patient = subject_id, Subject_Died,
            Death_Months = as.numeric(Death_Days) / 30.44) %>%
  arrange(Patient, is.na(Death_Months)) %>%
  distinct(Patient, .keep_all = TRUE)

# Keep the original study-entry clock until the analysis baseline is selected.
scores <- read_proact("ALSFRS") %>%
  transmute(Patient = subject_id, visit_months = as.numeric(ALSFRS_Delta) / 30.44,
            Y = as.numeric(ALSFRS_R_Total)) %>%
  filter(!is.na(Patient), Patient != "7019270", is.finite(visit_months), is.finite(Y),
         Y >= 0, Y <= 48) %>%
  distinct(Patient, visit_months, .keep_all = TRUE) %>%
  arrange(Patient, visit_months)
baseline <- scores %>%
  distinct(Patient, .keep_all = TRUE) %>%
  transmute(Patient, frs_bl = Y, baseline_month = visit_months)

# Nearest recorded riluzole status, as in the original code, now relative to
# the chosen baseline. Prefer the earlier record when equally close.
rilu <- read_proact("RILUZOLE") %>%
  transmute(Patient = subject_id,
            riluzole_month = as.numeric(Riluzole_use_Delta) / 30.44,
            Subject_used_Riluzole = match(Subject_used_Riluzole, c("No", "Yes")) - 1L) %>%
  filter(!is.na(Subject_used_Riluzole), is.finite(riluzole_month)) %>%
  inner_join(dplyr::select(baseline, Patient, baseline_month), by = "Patient") %>%
  arrange(Patient, abs(riluzole_month - baseline_month), riluzole_month) %>%
  distinct(Patient, .keep_all = TRUE) %>%
  dplyr::select(Patient, Subject_used_Riluzole)

# Shift visits, death dates, and symptom-onset dates to the same baseline.
frs <- scores %>%
  left_join(demog, by = "Patient") %>%
  left_join(trt, by = "Patient") %>%
  left_join(hist, by = "Patient") %>%
  left_join(rilu, by = "Patient") %>%
  left_join(dth, by = "Patient") %>%
  left_join(baseline, by = "Patient") %>%
  mutate(t = visit_months - baseline_month,
         Death_Months = Death_Months - baseline_month,
         Onset_Months = Onset_Months - baseline_month) %>%
  filter(!(coalesce(Subject_Died == "Yes", FALSE) &
             is.finite(Death_Months) & t > Death_Months))

# Known deaths use their date. Otherwise censor at the last observed visit.
# Apply the 24-month limit after shifting to the first-assessment baseline.
surv <- frs %>%
  group_by(Patient) %>%
  summarise(time_last = max(t), across(c(Age, Sex, Study_Arm, Onset_Months,
                                         Site_of_Onset, Bulbar, Subject_used_Riluzole, 
                                         Subject_Died, Death_Months,
                                         frs_bl, baseline_month), dplyr::first), 
            .groups = "drop") %>%
  mutate(death_reported = coalesce(Subject_Died == "Yes", FALSE),
         death_date_missing = death_reported & !is.finite(Death_Months),
         dated_death = death_reported & is.finite(Death_Months) & Death_Months > 0,
         surv_time = pmin(if_else(dated_death, Death_Months, time_last), 24),
         death_ind = as.integer(dated_death & Death_Months <= 24),
         Onset_Duration = -Onset_Months, subject_id = Patient) %>%
  filter(Study_Arm == "Placebo", Age < 80, Onset_Duration >= 0, Onset_Duration < 36,
         !near(Onset_Duration, 36, tol = 1e-10),
         surv_time > 0, if_all(all_of(model_covariates), ~ is.finite(.x)))

# Keep baseline as an outcome and require at least two post-baseline outcomes.
frs <- frs %>%
  dplyr::select(Patient, t, Y) %>%
  inner_join(surv, by = "Patient") %>%
  filter(t >= 0, t <= surv_time) %>%
  group_by(Patient) %>%
  filter(sum(t > 0) >= 2) %>%
  ungroup()

# Keep covariates on their original scales for centering during analysis.
surv <- surv %>%
  semi_join(frs, by = "Patient") %>%
  arrange(Patient) %>%
  mutate(Patient = factor(Patient))

frs <- frs %>%
  mutate(Patient = factor(Patient, levels = levels(surv$Patient))) %>%
  arrange(Patient, t)

dat <- list(frs = frs, surv = surv, covariate_scale = "raw",
            time_origin = "first_valid_alsfrs")
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(dat, file = output_file)

cat("Saved", nrow(dat$surv), "participants and", nrow(dat$frs),
    "ALSFRS-R observations (including baseline).\n")

