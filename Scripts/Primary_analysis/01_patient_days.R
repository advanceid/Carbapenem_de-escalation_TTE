# Combine daily antibiotics and flag carbapenem exposure
create_ab_flag <- function(data,
                           combo_col = "ab_combo",
                           new_col = "has_carbapenem",
                           pattern = "Meropenem|Imipenem|Ertapenem|Doripenem") {

  data %>%
    mutate(
      !!new_col := stringr::str_detect(
        string = .data[[combo_col]],
        pattern = regex(pattern, ignore_case = TRUE)
      )
    )
}

combo_by_day <- day_by_day_vap %>%
  group_by(recordid, day_relative_to_onset) %>%
  summarise(
    ab_combo = paste(sort(unique(anti_names)), collapse = "+"),
    .groups = "drop"
  )

meta_per_day <- day_by_day_vap %>%
  select(
    recordid,
    day_relative_to_onset,
    infection_types,
    inf_onset,
    org_combined,
    bsi_source_clean,
    bsi_pri_sec_label
  ) %>%
  distinct()

combo_by_day <- combo_by_day %>%
  left_join(
    meta_per_day,
    by = c("recordid", "day_relative_to_onset")
  ) %>%
  mutate(
    ab_combo = na_if(ab_combo, ""),
    bsi_source = case_when(
      bsi_pri_sec_label == "Primary (unknown origin / central line)" ~
        "Primary (unknown origin / central line)",
      bsi_pri_sec_label == "Secondary (defined infection focus)" ~
        paste("Secondary -", bsi_source_clean),
      TRUE ~ NA_character_
    )
  ) %>%
  select(
    recordid,
    day_relative_to_onset,
    ab_combo,
    inf_onset,
    org_combined,
    bsi_source,
    infection_types
  )

combo_by_day <- bind_rows(
  combo_by_day,
  poly_to_add
)

combo_by_day <- create_ab_flag(combo_by_day)

# Apply record corrections before expanding the follow-up calendar
patient_info <- combo_by_day %>%
  select(
    recordid,
    inf_onset,
    org_combined,
    infection_types,
    bsi_source
  ) %>%
  distinct()

invisible(
  patient_info %>%
    count(recordid) %>%
    filter(n > 1)
)

therapy_day <- combo_by_day %>%
  select(
    recordid,
    day_relative_to_onset,
    ab_combo,
    has_carbapenem
  )

patient_info <- patient_info %>%
  left_join(
    baseline %>%
      select(
        recordid,
        mortality_date,
        ho_discharge_date
      ),
    by = "recordid"
  )

patient_info <- patient_info %>%
  mutate(
    ho_discharge_date = case_when(
      recordid == record_rules$ids[[1]] ~ as.Date(record_rules$dates[[1]]),
      recordid == record_rules$ids[[2]] ~ as.Date(record_rules$dates[[2]]),
      TRUE ~ ho_discharge_date
    )
  )
bad_ids <- record_rules$omit

patient_info <- patient_info %>%
  filter(!recordid %in% bad_ids)

patient_info <- patient_info %>%
  mutate(
    died_on_day =
      as.integer(mortality_date - inf_onset),

    discharged_on_day =
      as.integer(ho_discharge_date - inf_onset)
  )

patient_day <- tidyr::expand_grid(
  recordid = unique(combo_by_day$recordid),
  day_relative_to_onset = -1:28
)

patient_day <- patient_day %>%
  left_join(
    therapy_day,
    by = c(
      "recordid",
      "day_relative_to_onset"
    )
  )

patient_day <- patient_day %>%
  left_join(
    patient_info,
    by = "recordid"
  )

patient_day <- patient_day %>%
  filter(
    day_relative_to_onset <= pmin(
      28,
      coalesce(died_on_day, 28),
      coalesce(discharged_on_day, 28)
    )
  )

patient_day <- patient_day %>%
  mutate(
    has_carbapenem = replace_na(
      has_carbapenem,
      FALSE
    ),

    ab_combo = replace_na(
      ab_combo,
      "No therapy"
    )
  )
