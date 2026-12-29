# Sensitivity analysis 4: Narrower-spectrum de-escalation
# Apply each section at the indicated step of the main analysis.

# 1. Replace 04_treatment_strategies.R.
# Separate a change in regimen from discontinuation of all therapy.

df_clean <- df_clean %>%
  arrange(recordid, day_relative_to_onset) %>%
  group_by(recordid) %>%
  mutate(

    high_spectrum = str_detect(
      ab_combo,
      "Cefiderocol|Colistin|Polymyxin B|Meropenem/vaborbactam|Imipenem/relebactam|Ceftazidime/avibactam|Ceftolozane/tazobactam|Tigecycline"
    ),

    carba_stopped_today = (
      has_carbapenem == TRUE &
        lead(has_carbapenem, default = FALSE) == FALSE
    ),

    deescalated_today = if_else(
      carba_stopped_today &
        lead(ab_combo, default = NA_character_) != "No therapy" &
        !lead(high_spectrum, default = FALSE),
      1L,
      0L,
      missing = 0L
    ),

    full_stop_today = if_else(
      carba_stopped_today &
        lead(ab_combo, default = NA_character_) == "No therapy" &
        lead(alive_that_day, default = FALSE) == TRUE,
      1L,
      0L,
      missing = 0L
    )
  ) %>%
  ungroup()

# Identify the first day of each event relative to AST availability.
df_master <- df_clean

narrow_events <- df_master %>%
  group_by(recordid) %>%
  summarise(
    deescalation_day_ast = if (
      any(deescalated_today == 1L, na.rm = TRUE)
    ) {
      min(
        day_relative_to_ast[deescalated_today == 1L],
        na.rm = TRUE
      )
    } else {
      NA_real_
    },
    full_stop_day_ast = if (
      any(full_stop_today == 1L, na.rm = TRUE)
    ) {
      min(
        day_relative_to_ast[full_stop_today == 1L],
        na.rm = TRUE
      )
    } else {
      NA_real_
    },
    .groups = "drop"
  )

df_master <- df_master %>%
  left_join(
    narrow_events,
    by = "recordid"
  )

df_master <- df_master %>%
  filter(
    mock_time_to_ast > 0,
    mock_time_to_ast < 8
  )

df_master <- df_master %>%
  mutate(
    simplify = if_else(
      !is.na(deescalation_day_ast) &
        deescalation_day_ast >= 0 &
        deescalation_day_ast <= 3,
      1L,
      0L
    )
  )

df_master <- df_master %>%
  mutate(
    died_on_day_ast =
      died_on_day - mock_time_to_ast,

    discharged_on_day_ast =
      discharged_on_day - mock_time_to_ast
  )

# 2. In 05_cloning_and_censoring.R, keep the covariates and cloning steps.
# Replace the select() after bind_rows() through the definition of censored_today.
# Resume with the definition of uncensored.

ccw_long <- ccw_long %>%
  select(
    recordid,
    strategy,
    simplify,
    deescalation_day_ast,
    full_stop_day_ast,
    day_relative_to_onset,
    everything()
  )

ccw <- ccw_long %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  mutate(
    censored_today = case_when(
      strategy == "control" &
        !is.na(deescalation_day_ast) &
        deescalation_day_ast <= day_relative_to_ast &
        deescalation_day_ast <= 3 &
        (is.na(died_on_day_ast) |
           died_on_day_ast > deescalation_day_ast) ~ 1L,
      !is.na(full_stop_day_ast) &
        full_stop_day_ast >= 0 &
        full_stop_day_ast <= 3 &
        full_stop_day_ast <= day_relative_to_ast &
        (is.na(died_on_day_ast) |
           died_on_day_ast > full_stop_day_ast) ~ 1L,
      !is.na(discharged_on_day_ast) &
        discharged_on_day_ast >= 0 &
        discharged_on_day_ast <= 3 &
        discharged_on_day_ast <= day_relative_to_ast &
        (is.na(deescalation_day_ast) |
           deescalation_day_ast >= discharged_on_day_ast) &
        (is.na(died_on_day_ast) |
           died_on_day_ast > discharged_on_day_ast) ~ 1L,
      strategy == "switch" &
        day_relative_to_ast == 3 &
        (is.na(deescalation_day_ast) |
           deescalation_day_ast > 3) &
        (is.na(died_on_day_ast) |
           died_on_day_ast > 3) ~ 1L,
      TRUE ~ 0L
    )
  ) %>%
  ungroup()

# 3. In 09_analysis_population_and_outcomes.R, replace the reescalation summary.
# Keep the subsequent left_join() with ccw_complete.

reescalation <- df_master %>%
  filter(simplify == 1) %>%
  group_by(recordid) %>%
  summarise(
    carbapenem_reescalation = any(
      day_relative_to_ast > deescalation_day_ast &
        has_carbapenem,
      na.rm = TRUE
    ),
    .groups = "drop"
  )
