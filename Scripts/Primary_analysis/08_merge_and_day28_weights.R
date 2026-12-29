# Join strategy-specific weights by patient and strategy
ipcw_final <- bind_rows(
  ccw_last_switch,
  ccw_last_control
) %>%
  select(recordid, strategy, ipcw, ipcw_trunc)

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final,
    by = c("recordid", "strategy")
  )

# Attach weights for the interaction analyses
ipcw_final_qsofa <- bind_rows(
  ccw_last_switch_qsofa,
  ccw_last_control_qsofa
) %>%
  select(
    recordid,
    strategy,
    ipcw_qsofa,
    ipcw_qsofa_trunc
  )

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final_qsofa,
    by = c("recordid", "strategy")
  )

ipcw_final_icu <- bind_rows(
  ccw_last_switch_icu,
  ccw_last_control_icu
) %>%
  select(
    recordid,
    strategy,
    ipcw_icu,
    ipcw_icu_trunc
  )

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final_icu,
    by = c("recordid", "strategy")
  )

ipcw_final_age <- bind_rows(
  ccw_last_switch_age,
  ccw_last_control_age
) %>%
  select(
    recordid,
    strategy,
    ipcw_age,
    ipcw_age_trunc
  )

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final_age,
    by = c("recordid", "strategy")
  )

ipcw_final_pathogen <- bind_rows(
  ccw_last_switch_pathogen,
  ccw_last_control_pathogen
) %>%
  select(
    recordid,
    strategy,
    ipcw_pathogen,
    ipcw_pathogen_trunc
  )

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final_pathogen,
    by = c("recordid", "strategy")
  )

ipcw_final_lmic <- bind_rows(
  ccw_last_switch_lmic,
  ccw_last_control_lmic
) %>%
  select(
    recordid,
    strategy,
    ipcw_lmic,
    ipcw_lmic_trunc
  )

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final_lmic,
    by = c("recordid", "strategy")
  )

# Recalculate control weights for the day 28 analysis
ccw_complete <- ccw_complete %>%
  mutate(day_relative_to_onset = as.factor(day_relative_to_onset))

ccw_control_28 <- ccw_complete %>%
  filter(strategy == "control")

ccw_control_28 <- ccw_control_28 %>%
  filter(
    complete.cases(
      age_new,
      sex,
      country_income,
      length_before_onset,
      comorbidities_CCI,
      adm_ward_types_new,
      severity_score
    )
  )

cens_model_control_28 <- glm(
  uncensored ~
    day_relative_to_ast +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery + org_group + infection_group + mock_time_to_ast +
    adm_ward_types_new +

    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control_28,
  family = binomial()
)

numer_model_28 <- glm(
  uncensored ~ day_relative_to_onset,
  data = ccw_control_28,
  family = binomial()
)

ccw_control_28$p_denom <- predict(
  cens_model_control_28,
  newdata = ccw_control_28,
  type = "response"
)

ccw_control_28$p_numer <- predict(
  numer_model_28,
  newdata = ccw_control_28,
  type = "response"
)

ccw_control_28 <- ccw_control_28 %>%
  mutate(
    p_denom_t = if_else(
      uncensored == 1,
      p_denom,
      1 - p_denom
    ),
    p_numer_t = if_else(
      uncensored == 1,
      p_numer,
      1 - p_numer
    )
  )

ccw_control_28 <- ccw_control_28 %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom = cumprod(p_denom_t),
    S_numer = cumprod(p_numer_t),
    ipcw = S_numer / S_denom
  ) %>%
  ungroup()

ccw_control_28 <- ccw_control_28 %>%
  filter(!is.na(ipcw))

ccw_last_control_28 <- ccw_control_28 %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_control_28 <- ccw_last_control_28 %>%
  mutate(
    ipcw_trunc_28 = pmin(
      pmax(ipcw, quantile(ipcw, 0.01, na.rm = TRUE)),
      quantile(ipcw, 0.99, na.rm = TRUE)
    )
  )

# Recalculate switch weights and attach both sets of day 28 weights
ccw_complete <- ccw_complete %>%
  mutate(day_relative_to_onset = as.factor(day_relative_to_onset))

ccw_switch_28 <- ccw_complete %>%
  filter(strategy == "switch")

ccw_switch_28 <- ccw_switch_28 %>%
  filter(
    complete.cases(
      age_new,
      sex,
      country_income,
      length_before_onset,
      comorbidities_CCI,
      adm_ward_types_new,
      severity_score
    )
  )

cens_model_switch_28 <- glm(
  uncensored ~
    day_relative_to_onset +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery + org_group + infection_group +
    adm_ward_types_new +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_switch_28,
  family = binomial()
)

numer_model_28 <- glm(
  uncensored ~ day_relative_to_onset,
  data = ccw_switch_28,
  family = binomial()
)

ccw_switch_28$p_denom <- predict(
  cens_model_switch_28,
  newdata = ccw_switch_28,
  type = "response"
)

ccw_switch_28$p_numer <- predict(
  numer_model_28,
  newdata = ccw_switch_28,
  type = "response"
)

ccw_switch_28 <- ccw_switch_28 %>%
  mutate(
    p_denom_t = if_else(
      uncensored == 1,
      p_denom,
      1 - p_denom
    ),
    p_numer_t = if_else(
      uncensored == 1,
      p_numer,
      1 - p_numer
    )
  )

ccw_switch_28 <- ccw_switch_28 %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom = cumprod(p_denom_t),
    S_numer = cumprod(p_numer_t),
    ipcw = S_numer / S_denom
  ) %>%
  ungroup()

ccw_switch_28 <- ccw_switch_28 %>%
  filter(!is.na(ipcw))

ccw_last_switch_28 <- ccw_switch_28 %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_switch_28 <- ccw_last_switch_28 %>%
  mutate(
    ipcw_trunc_28 = pmin(
      pmax(ipcw, quantile(ipcw, 0.01, na.rm = TRUE)),
      quantile(ipcw, 0.99, na.rm = TRUE)
    )
  )

ipcw_final_28 <- bind_rows(
  ccw_last_switch_28,
  ccw_last_control_28
) %>%
  select(recordid, strategy, ipcw_trunc_28)

ccw_complete <- ccw_complete %>%
  left_join(
    ipcw_final_28,
    by = c("recordid", "strategy")
  )
