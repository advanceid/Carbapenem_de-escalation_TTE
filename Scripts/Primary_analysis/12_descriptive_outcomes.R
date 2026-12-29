# Summarise observed clinical outcomes
table2_data <- ccw_complete %>%
  arrange(recordid, simplify) %>%
  distinct(recordid, .keep_all = TRUE)

table2_data <- table2_data %>%
  mutate(
    simplify = factor(
      simplify,
      levels = c(0, 1),
      labels = c("No de-escalation", "De-escalation")
    )
  )

tbl2 <-
  table2_data %>%
  select(
    simplify,
    death21_after_ast,
        first28_death,
    first14_death,
    in_hospital_death,
    icu_after_ast,
    first_los,
    ab_days_pure,
    carbapenem_days,
    carbapenem_free_days,
    carbapenem_reescalation,
    clinical_failure
  ) %>%
  tbl_summary(
    by = simplify,
    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    type = list(
      first_los ~ "continuous",
      ab_days_pure ~ "continuous",
      carbapenem_days ~ "continuous",
      carbapenem_free_days ~ "continuous"
    ),
    missing = "no",
    label = list(
      death21_after_ast ~ "21-day mortality after AST results",
      first14_death ~ "14-day mortality after AST results",
      in_hospital_death ~ "In-hospital mortality",
      icu_after_ast ~ "ICU admission after AST results",
      first_los ~ "Length of hospital stay (days)",
      ab_days_pure ~ "Overall antibiotic duration (days)",
      first28_death ~ "28-day mortality after infection onset",
      carbapenem_days ~ "Carbapenem duration (days)",
      carbapenem_free_days ~ "Carbapenem-free days",
      carbapenem_reescalation ~ "Need for carbapenem re-escalation",
      clinical_failure ~ "Composite clinical failure"
    )
  ) %>%
  add_overall() %>%
  modify_header(
    label ~ "**Outcome**",
    all_stat_cols() ~ "**{level}**  \nN = {n}"
  ) %>%
  add_p() %>%
  modify_table_body(
    ~ bind_rows(
      tibble(
        row_type = "label",
        label = "Primary outcome"
      ),
      .x[1, ],
      tibble(
        row_type = "label",
        label = "Secondary outcomes"
      ),
      .x[2:nrow(.x), ]
    ))

tbl2 <- tbl2 %>%
  modify_table_body(
    ~ .x %>%
      mutate(
        p.value = if_else(
          variable == "carbapenem_reescalation",
          NA_real_,
          p.value
        )
      )
  )

tbl2 %>%
  as_gt() %>%
  gt::tab_style(
    style = gt::cell_text(weight = "bold"),
    locations = gt::cells_body(
      rows = label %in% c("Primary outcome", "Secondary outcomes")
    )
  )
