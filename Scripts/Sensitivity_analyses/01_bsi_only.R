# Sensitivity analysis 1: Bloodstream infections only
# Apply after 01_patient_days.R and before 02_microbiology.R.
# Omit infection_group from both censoring models in this single-infection cohort.

patient_day <- patient_day %>%
  filter(infection_types != "VAP")
