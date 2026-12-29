# Identify the last carbapenem day before a qualifying treatment change
df_clean <- df_clean %>%
  arrange(recordid, day_relative_to_onset) %>%
  group_by(recordid) %>%
  mutate(

    high_spectrum = str_detect(
      ab_combo,
      "Cefiderocol|Colistin|Polymyxin B|Meropenem/vaborbactam|Imipenem/relebactam|Ceftazidime/avibactam|Ceftolozane/tazobactam|Tigecycline"
    ),

    deescalated_today = if_else(
      has_carbapenem == TRUE &
        lead(has_carbapenem) == FALSE &
        !lead(high_spectrum, default = FALSE),
      1L,
      0L
    )

  ) %>%
  ungroup()

df_clean_desc <- df_clean %>%
  filter(deescalated_today == 1)

df_clean_stop <- df_clean_desc %>%
  select(recordid, day_relative_to_ast) %>%
  dplyr::rename(carba_stop_day_ast = day_relative_to_ast) %>%
  group_by(recordid) %>%
  slice_min(carba_stop_day_ast, n = 1, with_ties = FALSE) %>%
  ungroup()

df_master <- df_clean %>%
  left_join(
    df_clean_stop %>% select(recordid, carba_stop_day_ast),
    by = "recordid"
  )

df_master <- df_master %>%
  select(recordid, day_relative_to_ast, day_relative_to_onset, carba_stop_day_ast, ab_combo, everything())

# Restrict the AST interval to days 1 through 7
df_master <- df_master %>%
  filter(mock_time_to_ast > 0)

df_master <- df_master %>%
  filter(mock_time_to_ast < 8)

# Classify discontinuation during the grace period
df_master <- df_master %>%
  mutate(
    simplify = if_else(
      carba_stop_day_ast >= 0 & carba_stop_day_ast <= 3,
      1, 0,
      missing = 0
    )
  )

df_master %>%
  filter(simplify == 1) %>%
  summarise(n_pz = n_distinct(recordid))

# Identify switches to broader-spectrum agents
high_spectrum_switch <- df_clean %>%
  arrange(recordid, day_relative_to_onset) %>%
  group_by(recordid) %>%
  mutate(
    stopped_carba_today =
      has_carbapenem == TRUE &
      lead(has_carbapenem) == FALSE,

    high_spectrum_after_stop =
      lead(high_spectrum, default = FALSE),

    antibiotic_after_stop =
      lead(ab_combo)
  ) %>%
  filter(
    day_relative_to_ast %in% 0:3,
    stopped_carba_today,
    high_spectrum_after_stop
  ) %>%
  slice_min(
    day_relative_to_ast,
    n = 1,
    with_ties = FALSE
  ) %>%
  transmute(
    recordid,
    high_spectrum_switch_day_ast = day_relative_to_ast,
    antibiotic_after_stop
  ) %>%
  ungroup()

# Summarise discontinuation at the patient level
df_patient <- df_master %>%
  distinct(recordid, simplify, carba_stop_day_ast)

df_master <- df_master %>%
  mutate(
    died_on_day_ast = died_on_day - mock_time_to_ast,
    discharged_on_day_ast = discharged_on_day - mock_time_to_ast
  )
