# Estimate stabilised censoring weights for no de-escalation
ccw_control <- ccw_complete %>%
  filter(strategy == "control")

ccw_control <- ccw_control %>%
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

cens_model_control <- glm(
  uncensored ~
    day_relative_to_ast +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery + org_group + infection_group + mock_time_to_ast +
    adm_ward_types_new +

    carba_days_before +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control,
  family = binomial()
)

numer_model <- glm(
  uncensored ~ day_relative_to_ast,
  data = ccw_control,
  family = binomial()
)

ccw_control$p_denom <- predict(
  cens_model_control,
  newdata = ccw_control,
  type = "response"
)

ccw_control$p_numer <- predict(
  numer_model,
  newdata = ccw_control,
  type = "response"
)

ccw_control <- ccw_control %>%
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

ccw_control <- ccw_control %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom = cumprod(p_denom_t),
    S_numer = cumprod(p_numer_t),
    ipcw = S_numer / S_denom
  ) %>%
  ungroup()

ccw_control <- ccw_control %>%
  filter(!is.na(ipcw))

ccw_last_control <- ccw_control %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

# Refit control models for each effect modifier (for interaction analyses)
# qSOFA score
ccw_control_qsofa <- ccw_complete %>%
  filter(strategy == "control")

cens_model_control_qsofa <- glm(
  uncensored ~
    day_relative_to_ast +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery +
    org_group +
    infection_group +
    mock_time_to_ast +
    adm_ward_types_new +
    carba_days_before +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control_qsofa,
  family = binomial()
)

numer_model_control_qsofa <- glm(
  uncensored ~
    day_relative_to_ast +
    highsofa,
  data = ccw_control_qsofa,
  family = binomial()
)

ccw_control_qsofa$p_denom_qsofa <- predict(
  cens_model_control_qsofa,
  newdata = ccw_control_qsofa,
  type = "response"
)

ccw_control_qsofa$p_numer_qsofa <- predict(
  numer_model_control_qsofa,
  newdata = ccw_control_qsofa,
  type = "response"
)

# qSOFA score
ccw_control_qsofa <- ccw_control_qsofa %>%
  mutate(
    p_denom_t_qsofa = if_else(
      uncensored == 1,
      p_denom_qsofa,
      1 - p_denom_qsofa
    ),
    p_numer_t_qsofa = if_else(
      uncensored == 1,
      p_numer_qsofa,
      1 - p_numer_qsofa
    )
  )

# qSOFA score
ccw_control_qsofa <- ccw_control_qsofa %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom_qsofa = cumprod(p_denom_t_qsofa),
    S_numer_qsofa = cumprod(p_numer_t_qsofa),
    ipcw_qsofa = S_numer_qsofa / S_denom_qsofa
  ) %>%
  ungroup()

# qSOFA score
ccw_control_qsofa <- ccw_control_qsofa %>%
  filter(!is.na(ipcw_qsofa))

ccw_last_control_qsofa <- ccw_control_qsofa %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_control_qsofa <- ccw_last_control_qsofa %>%
  mutate(
    ipcw_qsofa_trunc = pmin(
      pmax(
        ipcw_qsofa,
        quantile(ipcw_qsofa, 0.01, na.rm = TRUE)
      ),
      quantile(ipcw_qsofa, 0.99, na.rm = TRUE)
    )
  )

# ICU status
ccw_control_icu <- ccw_complete %>%
  filter(strategy == "control")

cens_model_control_icu <- glm(
  uncensored ~
    day_relative_to_ast +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery +
    org_group +
    infection_group +
    mock_time_to_ast +
    adm_ward_types_new +
    carba_days_before +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control_icu,
  family = binomial()
)

numer_model_control_icu <- glm(
  uncensored ~
    day_relative_to_ast +
    ICU_baseline,
  data = ccw_control_icu,
  family = binomial()
)

ccw_control_icu$p_denom_icu <- predict(
  cens_model_control_icu,
  newdata = ccw_control_icu,
  type = "response"
)

ccw_control_icu$p_numer_icu <- predict(
  numer_model_control_icu,
  newdata = ccw_control_icu,
  type = "response"
)

# ICU status
ccw_control_icu <- ccw_control_icu %>%
  mutate(
    p_denom_t_icu = if_else(
      uncensored == 1,
      p_denom_icu,
      1 - p_denom_icu
    ),
    p_numer_t_icu = if_else(
      uncensored == 1,
      p_numer_icu,
      1 - p_numer_icu
    )
  )

# ICU status
ccw_control_icu <- ccw_control_icu %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom_icu = cumprod(p_denom_t_icu),
    S_numer_icu = cumprod(p_numer_t_icu),
    ipcw_icu = S_numer_icu / S_denom_icu
  ) %>%
  ungroup()

# ICU status
ccw_control_icu <- ccw_control_icu %>%
  filter(!is.na(ipcw_icu))

ccw_last_control_icu <- ccw_control_icu %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_control_icu <- ccw_last_control_icu %>%
  mutate(
    ipcw_icu_trunc = pmin(
      pmax(
        ipcw_icu,
        quantile(ipcw_icu, 0.01, na.rm = TRUE)
      ),
      quantile(ipcw_icu, 0.99, na.rm = TRUE)
    )
  )

ccw_complete <- ccw_complete %>%
  mutate(
    age_group = if_else(age_new < 61, 1, 0)
  )

# Age group
ccw_control_age <- ccw_complete %>%
  filter(strategy == "control")

cens_model_control_age <- glm(
  uncensored ~
    day_relative_to_ast +
    age_group +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery +
    org_group +
    infection_group +
    mock_time_to_ast +
    adm_ward_types_new +
    carba_days_before +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control_age,
  family = binomial()
)

numer_model_control_age <- glm(
  uncensored ~
    day_relative_to_ast +
    age_group,
  data = ccw_control_age,
  family = binomial()
)

ccw_control_age$p_denom_age <- predict(
  cens_model_control_age,
  newdata = ccw_control_age,
  type = "response"
)

ccw_control_age$p_numer_age <- predict(
  numer_model_control_age,
  newdata = ccw_control_age,
  type = "response"
)

# Age group
ccw_control_age <- ccw_control_age %>%
  mutate(
    p_denom_t_age = if_else(
      uncensored == 1,
      p_denom_age,
      1 - p_denom_age
    ),
    p_numer_t_age = if_else(
      uncensored == 1,
      p_numer_age,
      1 - p_numer_age
    )
  )

# Age group
ccw_control_age <- ccw_control_age %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom_age = cumprod(p_denom_t_age),
    S_numer_age = cumprod(p_numer_t_age),
    ipcw_age = S_numer_age / S_denom_age
  ) %>%
  ungroup()

# Age group
ccw_control_age <- ccw_control_age %>%
  filter(!is.na(ipcw_age))

ccw_last_control_age <- ccw_control_age %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_control_age <- ccw_last_control_age %>%
  mutate(
    ipcw_age_trunc = pmin(
      pmax(
        ipcw_age,
        quantile(ipcw_age, 0.01, na.rm = TRUE)
      ),
      quantile(ipcw_age, 0.99, na.rm = TRUE)
    )
  )

ccw_complete <- ccw_complete %>%
  mutate(
    pathogen_group = case_when(
      str_detect(
        org_combined,
        "E\\. coli|K\\. pneumoniae|Klebsiella|Enterobacter|Citrobacter|Serratia|Proteus|Morganella|Providencia|Raoultella|Kluyvera|Leclercia|Edwardsiella|Cronobacter|Pantoea"
      ) ~ 1,

      TRUE ~ 0
    )
  )

# Pathogen group
ccw_control_pathogen <- ccw_complete %>%
  filter(strategy == "control")

cens_model_control_pathogen <- glm(
  uncensored ~
    day_relative_to_ast +
    pathogen_group +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery +
    infection_group +
    mock_time_to_ast +
    adm_ward_types_new +
    carba_days_before +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control_pathogen,
  family = binomial()
)

numer_model_control_pathogen <- glm(
  uncensored ~
    day_relative_to_ast +
    pathogen_group,
  data = ccw_control_pathogen,
  family = binomial()
)

ccw_control_pathogen$p_denom_pathogen <- predict(
  cens_model_control_pathogen,
  newdata = ccw_control_pathogen,
  type = "response"
)

ccw_control_pathogen$p_numer_pathogen <- predict(
  numer_model_control_pathogen,
  newdata = ccw_control_pathogen,
  type = "response"
)

# Pathogen group
ccw_control_pathogen <- ccw_control_pathogen %>%
  mutate(
    p_denom_t_pathogen = if_else(
      uncensored == 1,
      p_denom_pathogen,
      1 - p_denom_pathogen
    ),
    p_numer_t_pathogen = if_else(
      uncensored == 1,
      p_numer_pathogen,
      1 - p_numer_pathogen
    )
  )

# Pathogen group
ccw_control_pathogen <- ccw_control_pathogen %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom_pathogen = cumprod(p_denom_t_pathogen),
    S_numer_pathogen = cumprod(p_numer_t_pathogen),
    ipcw_pathogen = S_numer_pathogen / S_denom_pathogen
  ) %>%
  ungroup()

# Pathogen group
ccw_control_pathogen <- ccw_control_pathogen %>%
  filter(!is.na(ipcw_pathogen))

ccw_last_control_pathogen <- ccw_control_pathogen %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_control_pathogen <- ccw_last_control_pathogen %>%
  mutate(
    ipcw_pathogen_trunc = pmin(
      pmax(
        ipcw_pathogen,
        quantile(ipcw_pathogen, 0.01, na.rm = TRUE)
      ),
      quantile(ipcw_pathogen, 0.99, na.rm = TRUE)
    )
  )

ccw_complete <- ccw_complete %>%
  mutate(
    LMIC = if_else(
      country_income == "Lower middle income",
      1,
      0
    )
  )

# Country income group
ccw_control_lmic <- ccw_complete %>%
  filter(strategy == "control")

cens_model_control_lmic <- glm(
  uncensored ~
    day_relative_to_ast +
    LMIC +
    age_new +
    sex +
    country_income +
    long_length +
    comorbidities_CCI +
    cmb_overnight_rhc_surgery +
    org_group +
    infection_group +
    mock_time_to_ast +
    adm_ward_types_new +
    carba_days_before +
    highsofa +
    diabetes +
    cancer +
    cmb_comorbidities___renal +
    ICU_status +
    MV_status,
  data = ccw_control_lmic,
  family = binomial()
)

numer_model_control_lmic <- glm(
  uncensored ~
    day_relative_to_ast +
    LMIC,
  data = ccw_control_lmic,
  family = binomial()
)

ccw_control_lmic$p_denom_lmic <- predict(
  cens_model_control_lmic,
  newdata = ccw_control_lmic,
  type = "response"
)

ccw_control_lmic$p_numer_lmic <- predict(
  numer_model_control_lmic,
  newdata = ccw_control_lmic,
  type = "response"
)

# Country income group
ccw_control_lmic <- ccw_control_lmic %>%
  mutate(
    p_denom_t_lmic = if_else(
      uncensored == 1,
      p_denom_lmic,
      1 - p_denom_lmic
    ),
    p_numer_t_lmic = if_else(
      uncensored == 1,
      p_numer_lmic,
      1 - p_numer_lmic
    )
  )

# Country income group
ccw_control_lmic <- ccw_control_lmic %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    S_denom_lmic = cumprod(p_denom_t_lmic),
    S_numer_lmic = cumprod(p_numer_t_lmic),
    ipcw_lmic = S_numer_lmic / S_denom_lmic
  ) %>%
  ungroup()

# Country income group
ccw_control_lmic <- ccw_control_lmic %>%
  filter(!is.na(ipcw_lmic))

ccw_last_control_lmic <- ccw_control_lmic %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  slice_tail(n = 1) %>%
  ungroup()

ccw_last_control_lmic <- ccw_last_control_lmic %>%
  mutate(
    ipcw_lmic_trunc = pmin(
      pmax(
        ipcw_lmic,
        quantile(ipcw_lmic, 0.01, na.rm = TRUE)
      ),
      quantile(ipcw_lmic, 0.99, na.rm = TRUE)
    )
  )

# Truncate control weights at the 1st and 99th percentiles
summary(ccw_last_control$ipcw)
quantile(
  ccw_last_control$ipcw,
  probs = c(0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1),
  na.rm = TRUE
)
hist(ccw_last_control$ipcw, breaks = 50)

ccw_last_control <- ccw_last_control %>%
  mutate(
    ipcw_trunc = pmin(
      pmax(ipcw, quantile(ipcw, 0.01, na.rm = TRUE)),
      quantile(ipcw, 0.99, na.rm = TRUE)
    )
  )
