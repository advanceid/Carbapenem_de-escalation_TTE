# Retain the last observation for each eligible uncensored clone
ccw_complete <- ccw_complete %>%
  filter(!is.na(ipcw))

ccw_analysis <- ccw_complete %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  filter(uncensored == 1)

# Define mortality, antibiotic exposure and clinical outcomes
ccw_complete <- ccw_complete %>%
  mutate(
    death21_after_ast = case_when(
      !is.na(died_on_day_ast) & died_on_day_ast <= 21 ~ 1L,
      TRUE ~ 0L
    )
  )

ccw_complete <- ccw_complete %>%
  left_join(baseline %>% select(recordid, first28_death), by = "recordid")

ccw_complete <- ccw_complete %>%
  left_join(baseline %>% select(recordid, first_los), by =  "recordid")

ccw_complete <- ccw_complete %>%
  left_join(baseline %>% select(recordid, ho_dischargestatus), by = "recordid")

ccw_complete <- ccw_complete %>%
  mutate(
    in_hospital_death = case_when(
      ho_dischargestatus %in% c("DEAD", "MORIBUND") ~ 1L,
      TRUE ~ 0L
    )
  )

ab_duration <- df_master %>%
  filter(day_relative_to_ast >= 0) %>%
  group_by(recordid) %>%
  summarise(
    ab_days = sum(ab_combo != "No therapy"),
    .groups = "drop"
  )

ccw_complete <- ccw_complete %>%
  left_join(ab_duration, by = "recordid")

antifungals <- paste(
  c(
    "Amphotericin B",
    "Anidulafungin",
    "Caspofungin",
    "Fluconazole",
    "Ketoconazole",
    "Posaconazole",
    "Voriconazole"
  ),
  collapse = "|"
)

df_master <- df_master %>%
  mutate(
    clean_ab = str_remove_all(ab_combo, antifungals),
    clean_ab = str_replace_all(clean_ab, "^\\+|\\+$", ""),
    clean_ab = str_replace_all(clean_ab, "\\++", "+"),
    clean_ab = str_trim(clean_ab),
    any_antibiotic = case_when(
      is.na(ab_combo) ~ NA,
      ab_combo == "No therapy" ~ FALSE,
      clean_ab == "" ~ FALSE,
      TRUE ~ TRUE
    )
  )

ab_duration_pure <- df_master %>%
  filter(day_relative_to_ast >= 0) %>%
  group_by(recordid) %>%
  summarise(
    ab_days_pure = sum(any_antibiotic, na.rm = TRUE),
    .groups = "drop"
  )

ccw_complete <- ccw_complete %>%
  left_join(ab_duration_pure, by = "recordid")

icu_after_ast <- df_master %>%
  filter(ICU_baseline == 0, day_relative_to_ast > 0) %>%
  group_by(recordid) %>%
  summarise(
    icu_after_ast = as.integer(any(ICU_status == 1)),
    .groups = "drop"
  )

ccw_complete <- ccw_complete %>%
  left_join(icu_after_ast, by = "recordid")

carba_days <- df_master %>%
  filter(day_relative_to_ast >= 0) %>%
  group_by(recordid) %>%
  summarise(
    carbapenem_days = sum(has_carbapenem, na.rm = TRUE),

    died_on_day_ast = first(died_on_day_ast),

    .groups = "drop"
  )

carba_free_days <- carba_days %>%
  mutate(
    carbapenem_free_days = case_when(
      !is.na(died_on_day_ast) & died_on_day_ast <= 21 ~ -1,
      TRUE ~ 21 - carbapenem_days
    )
  )

ccw_complete <- ccw_complete %>%
  left_join(
    carba_free_days %>%
      select(recordid, carbapenem_days, carbapenem_free_days),
    by = "recordid"
  )

reescalation <- df_master %>%
  filter(simplify == 1) %>%
  group_by(recordid) %>%
  summarise(
    carbapenem_reescalation = any(
      day_relative_to_ast > carba_stop_day_ast &
        has_carbapenem,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

ccw_complete <- ccw_complete %>%
  left_join(reescalation, by = "recordid")

ccw_complete <- ccw_complete %>%
  mutate(
    clinical_failure = case_when(
      death21_after_ast == 1 |
        icu_after_ast == 1 |
        carbapenem_reescalation == TRUE ~ 1L,
      TRUE ~ 0L
    )
  )

ccw_complete <- ccw_complete %>%
  mutate(
    first14_death = case_when(
      !is.na(died_on_day_ast) & died_on_day_ast <= 14 ~ 1L,
      TRUE ~ 0L
    )
  )
