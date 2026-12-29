# Construct time-varying covariates
df_master <- df_master %>%
  left_join(
    baseline %>%
      select(
        recordid,
        starts_with("icu_hd_ap_"),
        starts_with("mv_ap_")
      ),
    by = "recordid"
  )

icu_start_cols <- paste0("icu_hd_ap_", 1:5, "_2")
icu_end_cols   <- paste0("icu_hd_ap_", 1:5, "_3")

mv_start_cols  <- paste0("mv_ap_", 1:5, "_2")
mv_end_cols    <- paste0("mv_ap_", 1:5, "_3")

df_master <- df_master %>%
  mutate(
    inf_onset = lubridate::ymd(inf_onset),
    current_date = inf_onset + lubridate::days(day_relative_to_onset)
  ) %>%
  mutate(
    across(
      all_of(c(icu_start_cols, icu_end_cols,
               mv_start_cols, mv_end_cols)),
      lubridate::ymd
    )
  )

in_interval_flag <- function(date, starts, ends){

  ok <- !is.na(starts)

  if(!any(ok)) return(FALSE)

  starts <- starts[ok]
  ends   <- ends[ok]

  ends[is.na(ends)] <- as.Date("9999-12-31")

  any(date >= starts & date <= ends)
}

df_master <- df_master %>%
  rowwise() %>%
  mutate(

    ICU_status = as.integer(
      in_interval_flag(
        current_date,
        c_across(all_of(icu_start_cols)),
        c_across(all_of(icu_end_cols))
      )
    ),

    MV_status = as.integer(
      in_interval_flag(
        current_date,
        c_across(all_of(mv_start_cols)),
        c_across(all_of(mv_end_cols))
      )
    )

  ) %>%
  ungroup()

df_master <- df_master %>%
  select(
    -starts_with("icu"),
    -starts_with("mv"),
    -`Ceftazidime/clavulanic acid`,
    -`Cefotaxime/clavulanic acid`,
    -Cefuroxime,
    -Cefoxitin,
    -Cefpirome,
    -Cefepime,
    -`Amoxicillin-clavulanate`,
    -Amoxicillin,
    -Cefixime,
    -Cefotaxime,
    -Ceftazidime,
    -Ceftriaxone,
    -Cefazolin,
    -Aztreonam,
    -Meropenem,
    -Imipenem,
    -Cephalexin,
    -`Ampicillin/sulbactam`,
    -Ampicillin,
    ICU_status,
    MV_status
  )

baseline_ccw <- df_master %>%
  filter(day_relative_to_ast == 0) %>%
  distinct(recordid, .keep_all = TRUE)

baseline_ccw <- baseline_ccw %>%
  mutate(
    ICU_baseline = ICU_status,
    MV_baseline  = MV_status
  )

df_master <- df_master %>%
  left_join(baseline_ccw %>% select(recordid, ICU_baseline, MV_baseline), by = "recordid")

# Restrict the observation window
ccw_long <- df_master %>%
  filter(

    day_relative_to_ast >= 0,
    day_relative_to_ast <= 3
  )

# Create one copy of each patient for each strategy
ccw_long <- bind_rows(
  ccw_long %>%
    mutate(strategy = "switch"),

  ccw_long %>%
    mutate(strategy = "control")
) %>%
  arrange(recordid, strategy, day_relative_to_onset)

ccw_long <- ccw_long %>%
  select(recordid, strategy, simplify, carba_stop_day_ast,
         day_relative_to_onset, everything())

# Classify stopping events and apply strategy-specific censoring
ccw_long <- ccw_long %>%
  mutate(
    day_relative_to_ast = as.numeric(as.character(day_relative_to_ast)),
    carba_stop_day_ast = as.numeric(as.character(carba_stop_day_ast)),
    died_on_day_ast = as.numeric(as.character(died_on_day_ast)),
    discharged_on_day_ast = as.numeric(as.character(discharged_on_day_ast))
  )

ccw_long <- ccw_long %>%
  left_join(
    high_spectrum_switch %>%
      select(recordid, high_spectrum_switch_day_ast),
    by = "recordid"
  ) %>%
  mutate(
    day_relative_to_ast = as.numeric(as.character(day_relative_to_ast)),
    carba_stop_day_ast = as.numeric(as.character(carba_stop_day_ast)),
    high_spectrum_switch_day_ast =
      as.numeric(as.character(high_spectrum_switch_day_ast)),
    died_on_day_ast = as.numeric(as.character(died_on_day_ast)),
    discharged_on_day_ast =
      as.numeric(as.character(discharged_on_day_ast))
  ) %>%
  mutate(
    stop_reason = case_when(

      !is.na(died_on_day_ast) &
        died_on_day_ast <= 3 &
        (is.na(carba_stop_day_ast) |
           died_on_day_ast <= carba_stop_day_ast) &
        (is.na(high_spectrum_switch_day_ast) |
           died_on_day_ast <= high_spectrum_switch_day_ast) ~
        "death",

      simplify == 1 &
      !is.na(carba_stop_day_ast) &
        carba_stop_day_ast >= 0 &
        carba_stop_day_ast <= 3 &
        (is.na(died_on_day_ast) |
           carba_stop_day_ast < died_on_day_ast) &
        (is.na(discharged_on_day_ast) |
           carba_stop_day_ast < discharged_on_day_ast) ~
        "true_switch",

      !is.na(high_spectrum_switch_day_ast) &
        high_spectrum_switch_day_ast >= 0 &
        high_spectrum_switch_day_ast <= 3 &
        (is.na(died_on_day_ast) |
           high_spectrum_switch_day_ast < died_on_day_ast) &
        (is.na(discharged_on_day_ast) |
           high_spectrum_switch_day_ast < discharged_on_day_ast) ~
        "high_spectrum_escalation",

      !is.na(discharged_on_day_ast) &
        discharged_on_day_ast <= 3 &
        (is.na(died_on_day_ast) |
           discharged_on_day_ast < died_on_day_ast) &
        (is.na(carba_stop_day_ast) |
           discharged_on_day_ast <= carba_stop_day_ast) &
        (is.na(high_spectrum_switch_day_ast) |
           discharged_on_day_ast <= high_spectrum_switch_day_ast) ~
        "ambiguous_discharge",

      TRUE ~ "no_stop"
    )
  )

ccw <- ccw_long %>%
  arrange(recordid, strategy, day_relative_to_onset) %>%

  mutate(censored_today = case_when(

    strategy == "control" &
      stop_reason == "true_switch" &
      carba_stop_day_ast <= day_relative_to_ast ~ 1L,

    strategy == "switch" &
      stop_reason =="no_stop" &
      day_relative_to_ast == 3 &
      (is.na(died_on_day_ast) | died_on_day_ast > 3) ~ 1L,

    strategy == "switch" &
      stop_reason == "high_spectrum_escalation" &
      high_spectrum_switch_day_ast <= day_relative_to_ast ~ 1L,

    stop_reason %in% c("no_stop", "ambiguous_discharge") &
      discharged_on_day_ast <= day_relative_to_ast &
      discharged_on_day_ast <= 3 &
      (is.na(died_on_day_ast) | died_on_day_ast > 3) ~ 1L,

    TRUE ~ 0L
  )) %>%
  ungroup()

# Flag uncensored observations
ccw <- ccw %>%
  mutate(
    uncensored = if_else(
      censored_today == 1,
      0L,
      1L
    )
  )

# Retain follow-up through the first censoring event
ccw <- ccw %>%
  arrange(recordid, strategy, day_relative_to_ast) %>%
  group_by(recordid, strategy) %>%
  mutate(
    at_risk = if_else(
      lag(cumsum(censored_today), default = 0) == 0,
      1L,
      0L
    )
  ) %>%
  ungroup()

ccw <- ccw %>%
  arrange(recordid, strategy, day_relative_to_onset) %>%
  group_by(recordid, strategy) %>%
  mutate(
    at_risk = case_when(
      lag(alive_that_day, default = TRUE) == FALSE ~ 0,
      TRUE ~ at_risk
    )
  ) %>%
  ungroup()

ccw <- ccw %>%
  select(recordid, day_relative_to_ast, died_on_day_ast, alive_that_day, censored_today, at_risk, everything())

ccw <- ccw %>%
  select(recordid, day_relative_to_onset, at_risk, censored_today, uncensored, strategy, everything())

ccw <- ccw %>%
  mutate(day_relative_to_ast = as.factor(day_relative_to_ast))

ccw <- ccw %>%
  filter(at_risk == 1)

# Attach baseline covariates and define subgroup indicators
ccw_complete <- ccw %>%
  left_join(baseline %>% select(recordid, age_new, sex, country_income, country, age_new,
                                cmb_overnight_rhc_surgery,

                                comorbidities_CCI,
                                cmb_comorbidities___onc,
                                cmb_comorbidities___mst,
                                cmb_comorbidities___diad,
                                cmb_comorbidities___diab,
                                cmb_comorbidities___renal,

                                adm_ward_types_ori,
                                adm_ward_types_new,
                                severity_score, pitt_score, cpis_score, adm_ward_types_new,
                                length_before_onset, hpd_admtype), by = "recordid")

ccw_complete <- ccw_complete %>%
  mutate(cancer = case_when(cmb_comorbidities___onc == "1" | cmb_comorbidities___mst == "1" ~ 1, TRUE ~ 0))

ccw_complete <- ccw_complete %>%
  mutate(diabetes = case_when(cmb_comorbidities___diad == "1" | cmb_comorbidities___diab == "1" ~ 1, TRUE ~ 0))

ccw_complete <- ccw_complete %>%
  mutate(long_length =
           case_when(length_before_onset >= 7 ~ 1, TRUE ~ 0))

ccw_complete <- ccw_complete %>%
  mutate(highsofa =
           case_when(severity_score >= 2  ~ 1, TRUE ~ 0))

ccw_complete <- ccw_complete %>%
  mutate(age_new = as.numeric(as.character(age_new)))

ccw_complete <- ccw_complete %>%
  mutate(
    comorbidities_CCI = as.numeric(comorbidities_CCI)
  )

library(stringr)

ccw_complete <- ccw_complete %>%
  mutate(
    org_group = case_when(
      str_detect(
        org_combined,
        "E\\. coli|K\\. pneumoniae|Klebsiella|Enterobacter|Citrobacter|Serratia|Proteus|Morganella|Providencia|Raoultella|Kluyvera|Leclercia|Edwardsiella|Cronobacter|Pantoea"
      ) ~ "Enterobacterales",

      TRUE ~ "Other Gram-negative bacteria"
    )
  )

ccw_complete <- ccw_complete %>%
  mutate(infection_group = case_when(infection_types %in% c("Healthcare-associated BSI", "Hospital-acquired BSI") ~ "BSI", TRUE ~ "VAP"))

ccw_complete <- ccw_complete %>%
  mutate(
    cmb_overnight_rhc_surgery = ifelse(cmb_overnight_rhc_surgery == "UNK", "N",
                                       cmb_overnight_rhc_surgery)
  )
