# Determine vital and hospital status on each follow-up day
third_gcs <- third_gcs %>%
  left_join(ast %>% select(ast_date, recordid, inf_onset), by = c("recordid", "inf_onset"))

third_gcs <- third_gcs %>%
  mutate(
    discharged_on_day =
      as.integer(ho_discharge_date - inf_onset),

    alive_that_day = case_when(
      is.na(died_on_day) ~ TRUE,
      day_relative_to_onset < died_on_day ~ TRUE,
      TRUE ~ FALSE
    ),

    hospitalized_that_day = case_when(
      is.na(discharged_on_day) ~ TRUE,
      day_relative_to_onset <= discharged_on_day ~ TRUE,
      TRUE ~ FALSE
    ),

    in_followup =
      alive_that_day &
      hospitalized_that_day
  )

third_gcs <- third_gcs %>%
  mutate(
    alive_that_day = case_when(
      is.na(died_on_day) ~ TRUE,
      day_relative_to_onset < died_on_day ~ TRUE,
      TRUE ~ FALSE
    ),

    hospitalized_that_day = case_when(
      is.na(discharged_on_day) ~ TRUE,
      day_relative_to_onset <= discharged_on_day ~ TRUE,
      TRUE ~ FALSE
    ),

    in_followup = alive_that_day & hospitalized_that_day
  )

invisible(
third_gcs %>%
  summarise(
    na_alive = sum(is.na(alive_that_day)),
    na_hosp = sum(is.na(hospitalized_that_day)),
    na_follow = sum(is.na(in_followup))
  ))

# Use day 3 when the AST interval is missing and align follow-up to AST
third_gcs <- third_gcs %>%
  mutate(time_to_ast = as.integer(ast_date - inf_onset))

third_gcs <- third_gcs %>%
  mutate(
    mock_time_to_ast = coalesce(time_to_ast, 3)
  )

third_gcs <- third_gcs %>%
  group_by(recordid) %>%
  mutate(
    in_followup_ast =
      any(
        day_relative_to_onset == mock_time_to_ast &
        in_followup
      )
  ) %>%
  ungroup()

third_gcs <- third_gcs %>%
  select(recordid, day_relative_to_onset, died_on_day, mock_time_to_ast, in_followup, in_followup_ast, everything())

third_gcs <- third_gcs %>%
  mutate(day_relative_to_ast = as.integer(day_relative_to_onset - mock_time_to_ast))

# Count days of active treatment and carbapenem use
third_gcs <- third_gcs %>%
  group_by(recordid) %>%
  mutate(
    active_days_before_carba_window = sum(
      active_therapy == 1 &
        day_relative_to_onset >= 0 &
        day_relative_to_ast <= -2,
      na.rm = TRUE
    )
  ) %>%
  ungroup()

third_gcs <- third_gcs %>%
  group_by(recordid) %>%
  mutate(
    carba_days_before= sum(
      has_carbapenem &
        day_relative_to_onset >= 0 &
        day_relative_to_ast <= 0,
      na.rm = TRUE
    )
  ) %>%
  ungroup()

third_gcs <- third_gcs %>%
  group_by(recordid) %>%
  mutate(
    active_days_week_before_onset = sum(
      active_therapy == 1 &
        day_relative_to_ast >= -7 &
        day_relative_to_ast <= -2,
      na.rm = TRUE
    )
  ) %>%
  ungroup()

# Require follow-up at AST and carbapenem use on both days -1 and 0
landmark <- third_gcs %>%
  group_by(recordid) %>%
  filter(
    in_followup_ast,
    all(c(-1, 0) %in% day_relative_to_ast[has_carbapenem == TRUE])
  ) %>%
  ungroup() %>%
  distinct(recordid)

df_clean <- third_gcs %>%
  semi_join(
    landmark,
    by = "recordid"
  )

n_distinct(df_clean$recordid)
