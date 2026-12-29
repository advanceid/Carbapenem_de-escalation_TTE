# Describe baseline characteristics before weighting
library(gtsummary)
table1_data <- ccw_complete %>%
  arrange(recordid, strategy) %>%
  distinct(recordid, .keep_all = TRUE)

table1_data <- table1_data %>%
  mutate(
    male = if_else(sex == "M", 1, 0)
  )

table1_data <- table1_data %>%
  mutate(
    simplify = factor(
      simplify,
      levels = c(0, 1),
      labels = c("No de-escalation", "De-escalation")
    ),

    comorbidities_CCI = as.numeric(comorbidities_CCI),
    org_group = case_when(
      str_detect(
        org_combined,
        "E\\. coli|K\\. pneumoniae|Klebsiella|Enterobacter|Citrobacter|Serratia|Proteus|Morganella|Providencia|Raoultella|Kluyvera|Leclercia|Edwardsiella|Cronobacter|Pantoea"
      ) ~ "Enterobacterales",

      TRUE ~ "Other Gram-negative bacteria"
    )
  )

freq <- table(table1_data$org_group)

table1_data <- table1_data %>%
  mutate(
    org_group = factor(
      org_group,
      levels = names(sort(freq, decreasing = TRUE))
    )
  )
tbl1 <-
  table1_data %>%
  select(
    simplify,
    age_new,
    sex,
    country_income,
    comorbidities_CCI,
    long_length,
    cmb_overnight_rhc_surgery,
    adm_ward_types_new,
    ICU_baseline,
    MV_baseline,
    active_days_week_before_onset,

    highsofa,
    diabetes,
    cancer,
    cmb_comorbidities___renal,
    carba_days_before,
    pathogen_combined_types_ori,
    mock_time_to_ast,
    infection_group,
    org_group
  ) %>%
  tbl_summary(
    by = simplify,
    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    value = list(
    sex ~ "M",
    cmb_overnight_rhc_surgery ~ "Y"),
    type = list(
      comorbidities_CCI ~ "continuous",
      mock_time_to_ast ~ "continuous",
      carba_days_before ~ "continuous"

    ),
    missing = "no",
    label = list(
      age_new ~ "Age (years), median (IQR)",
      sex ~ "Male sex, n (%)",
      country_income ~ "Country income level, n (%)",
      comorbidities_CCI ~ "Charlson Comorbidity Index, median (IQR)",
      long_length ~ "Length of stay before infection onset ≥7 days, n(%)",
      cmb_overnight_rhc_surgery ~ "Healthcare exposure in the 3 months before admission, n (%)",
      adm_ward_types_new ~ "Admission ward type, n(%)",
      ICU_baseline ~ "ICU at AST availability, n(%)",
      MV_baseline ~ "Mechanical ventilation at at AST availability, n(%)",
      active_days_week_before_onset ~ "Days of active therapy in the week before time zero",

      carba_days_before ~ "Days of carbapenems between infection onset and time zero",
      highsofa ~ "qSOFA ≥ 2, n(%)",
      diabetes ~ "Diabetes mellitus (with or without organ damage), n(%)",
      cancer ~ "Solid cancer (localized or metastastic), n(%)",
      cmb_comorbidities___renal ~ "Chronic kidney disease, n(%)",
      mock_time_to_ast ~ "Time to AST results (days), median (IQR)",
      infection_group ~ "Type of infection, n(%)",
      pathogen_combined_types_ori ~ "Microbiological composition, n (%)",
      org_group ~ "Causative organism, n(%)"
    )
  ) %>%
  add_overall() %>%
  add_difference(test = everything() ~ "smd") %>%
  modify_table_body(
  ~ .x %>%
    dplyr::mutate(
      estimate = abs(estimate)
    )
) %>%
  modify_header(
  label ~ "**Characteristic**",
  all_stat_cols() ~ "**{level}**  \nN = {n}",
  estimate ~ "**Absolute unweighted SMD**"
) %>%
  bold_labels()

tbl1 <- tbl1 %>%
  modify_column_hide(columns = c(conf.low, conf.high))
tbl1

# Describe baseline characteristics after weighting
library(survey)
library(gtsummary)

weighted_table_data <- ccw_analysis %>%
  mutate(
    comorbidities_CCI = as.numeric(comorbidities_CCI),

    org_group = case_when(
      str_detect(
        org_combined,
        "E\\. coli|K\\. pneumoniae|Klebsiella|Enterobacter|Citrobacter|Serratia|Proteus|Morganella|Providencia|Raoultella|Kluyvera|Leclercia|Edwardsiella|Cronobacter|Pantoea"
      ) ~ "Enterobacterales",
      TRUE ~ "Other Gram-negative bacteria"
    ),

    strategy = factor(
      strategy,
      levels = c("control", "switch"),
      labels = c("No de-escalation", "De-escalation")
    )
  )

freq <- table(weighted_table_data$org_group)

weighted_table_data <- weighted_table_data %>%
  mutate(
    org_group = factor(
      org_group,
      levels = names(sort(freq, decreasing = TRUE))
    )
  )

weighteddata <- svydesign(
  ids = ~1,
  data = weighted_table_data,
  weights = ~ipcw_trunc
)

tbl1_weighted <-
  weighteddata %>%
  tbl_svysummary(
    by = strategy,

    include = c(
      age_new,
      sex,
      country_income,
      comorbidities_CCI,
      long_length,
      cmb_overnight_rhc_surgery,
      adm_ward_types_new,
      ICU_baseline,
      MV_baseline,
      highsofa,
      diabetes,
      cancer,
      cmb_comorbidities___renal,
      carba_days_before,
      pathogen_combined_types_ori,
      mock_time_to_ast,
      infection_group,
      comorbidities_CCI,
      org_group
    ),

    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),

    value = list(
      sex ~ "M",
      cmb_overnight_rhc_surgery ~ "Y"
    ),

    type = list(

      mock_time_to_ast ~ "continuous",
      carba_days_before ~ "continuous"
    ),

    missing = "no",

    label = list(
      age_new ~ "Age (years), median (IQR)",
      sex ~ "Male sex, n (%)",
      country_income ~ "Country income level, n (%)",
      comorbidities_CCI ~ "Charlson Comorbidity Index, median (IQR)",
      long_length ~ "Length of stay before infection onset ≥7 days, n (%)",
      cmb_overnight_rhc_surgery ~ "Healthcare exposure in the 3 months before admission, n (%)",
      adm_ward_types_new ~ "Admission ward type, n (%)",
      ICU_baseline ~ "ICU at AST availability, n (%)",
      MV_baseline ~ "Mechanical ventilation at AST availability, n (%)",
      highsofa ~ "qSOFA ≥ 2, n (%)",
      diabetes ~ "Diabetes mellitus (with or without organ damage), n (%)",
      cancer ~ "Solid cancer (localized or metastatic), n (%)",
      cmb_comorbidities___renal ~ "Chronic kidney disease, n (%)",
      carba_days_before ~ "Days of carbapenems between infection onset and time zero",
      pathogen_combined_types_ori ~ "Microbiological composition, n (%)",
      mock_time_to_ast ~ "Time to AST results (days), median (IQR)",
      comorbidities_CCI ~ "CCI",
      infection_group ~ "Type of infection, n (%)",
      org_group ~ "Causative organism, n (%)"
    )
  ) %>%

  add_difference(
    test = everything() ~ "smd"
  ) %>%

  modify_table_body(
    ~ .x %>%
      mutate(
        estimate = abs(estimate)
      )
  ) %>%

  modify_header(
    label ~ "**Characteristic**",
    all_stat_cols() ~ "**{level}**  \nN = {n}",
    estimate ~ "**Absolute weighted SMD**"
  ) %>%

  modify_column_hide(
    columns = c(conf.low, conf.high)
  ) %>%

  bold_labels()

tbl1_weighted
