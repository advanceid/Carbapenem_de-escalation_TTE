# Plot absolute differences in baseline covariates
library(cobalt)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(forcats)
library(stringr)

xvars <- c(
  "age_new",
  "sex",
  "country_income",
  "long_length",
  "comorbidities_CCI",
  "cmb_overnight_rhc_surgery",
  "org_group",
  "infection_group",
  "mock_time_to_ast",
  "adm_ward_types_new",
  "carba_days_before",
  "highsofa",
  "diabetes",
  "cancer",
  "cmb_comorbidities___renal",
  "ICU_baseline",
  "MV_baseline"
)

balance_formula <- reformulate(
  termlabels = xvars,
  response = "strategy"
)

bal_unweighted <- bal.tab(
  balance_formula,
  data = ccw_analysis,
  s.d.denom = "pooled",
  binary = "std"
)

unweighted_smd <- bal_unweighted$Balance %>%
  rownames_to_column("variable") %>%
  transmute(
    variable,
    Unweighted = abs(Diff.Un)
  )

bal_weighted <- bal.tab(
  balance_formula,
  data = ccw_analysis,
  weights = ccw_analysis$ipcw_trunc,
  method = "weighting",
  s.d.denom = "pooled",
  binary = "std"
)

weighted_smd <- bal_weighted$Balance %>%
  rownames_to_column("variable") %>%
  transmute(
    variable,
    Weighted = abs(Diff.Adj)
  )

love_data <- full_join(
  unweighted_smd,
  weighted_smd,
  by = "variable"
) %>%
  pivot_longer(
    cols = c(Unweighted, Weighted),
    names_to = "Balance",
    values_to = "SMD"
  ) %>%
  filter(!is.na(SMD)) %>%
  mutate(
    Balance = factor(
      Balance,
      levels = c("Unweighted", "Weighted")
    )
  )

love_data <- love_data %>%
  mutate(
    variable_label = case_when(

      variable == "age_new" ~
        "Age",

      str_detect(variable, "^sex") ~
        "Sex",

      str_detect(variable, "^country_income") ~
        str_replace(variable, "^country_income_", "Country income: "),

      variable == "long_length" ~
        "LOS before infection ≥7 days",

      variable == "comorbidities_CCI" ~
        "Charlson Comorbidity Index",

      variable == "cmb_overnight_rhc_surgery_Y" ~
        "Recent healthcare exposure / surgery",

      str_detect(variable, "^org_group") ~
        str_replace(
          variable,
          "^org_group_?",
          "Causative organism: "
        ),

      str_detect(variable, "^infection_group") ~
        str_replace(
          variable,
          "^infection_group_?",
          "Infection type: "
        ),

      variable == "mock_time_to_ast" ~
        "Time to AST availability",

      str_detect(variable, "^adm_ward_types_new") ~
        str_replace(
          variable,
          "^adm_ward_types_new_?",
          "Admission ward: "
        ),

      variable == "carba_days_before" ~
        "Carbapenem days before AST",

      variable == "highsofa" ~
        "qSOFA ≥2",

      variable == "diabetes" ~
        "Diabetes",

      variable == "cancer" ~
        "Cancer",

      variable == "cmb_comorbidities___renal" ~
        "Chronic kidney disease",

      variable == "ICU_baseline" ~
        "ICU at AST availability",

      variable == "MV_baseline" ~
        "Mechanical ventilation at AST availability",

      TRUE ~ variable
    )
  )

variable_order <- love_data %>%
  filter(Balance == "Unweighted") %>%
  arrange(SMD) %>%
  pull(variable_label)

love_data <- love_data %>%
  mutate(
    variable_label = factor(
      variable_label,
      levels = unique(variable_order)
    )
  )

love_plot <-
  ggplot(
    love_data,
    aes(
      x = SMD,
      y = variable_label,
      shape = Balance,
      colour = Balance
    )
  ) +

  geom_vline(
    xintercept = 0.10,
    linetype = "dashed",
    linewidth = 0.6,
    colour = "grey55"
  ) +

  geom_point(
    size = 3.4,
    stroke = 1
  ) +

  scale_shape_manual(
    values = c(
      "Unweighted" = 16,
      "Weighted"   = 17
    )
  ) +

  scale_colour_manual(
    values = c(
      "Unweighted" = "grey55",
      "Weighted"   = "#2E8B57"
    )
  ) +

  labs(
    x = "Absolute standardized mean difference",
    y = NULL,
    shape = NULL,
    colour = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "bottom",
    legend.justification = "left",

    axis.text.y = element_text(
      size = 9.5,
      colour = "black"
    ),

    axis.text.x = element_text(
      size = 10,
      colour = "black"
    ),

    axis.title.x = element_text(
      size = 11,
      margin = margin(t = 10)
    ),

    legend.text = element_text(
      size = 10
    ),

    plot.margin = margin(
      10, 20, 10, 10
    )
  )

love_plot

# Plot daily carbapenem use
ids_analysis <- unique(ccw_complete$recordid)

plot_df <- df_master %>%
  filter(recordid %in% ids_analysis)

plot_summary <- plot_df %>%
  filter(
    in_followup_ast,
    between(day_relative_to_ast, -1, 7)
  ) %>%
  group_by(day_relative_to_ast) %>%
  summarise(
    at_risk = n_distinct(recordid),
    on_carbapenem = n_distinct(recordid[has_carbapenem]),
    off_carbapenem = at_risk - on_carbapenem,
    .groups = "drop"
  )

plot_long <- plot_summary %>%
  pivot_longer(
    cols = c(on_carbapenem, off_carbapenem),
    names_to = "status",
    values_to = "n"
  ) %>%
  mutate(
    status = factor(
      status,
      levels = c("on_carbapenem", "off_carbapenem"),
      labels = c(
        "Receiving carbapenem",
        "No carbapenem"
      )
    ),
    pct = 100 * n / at_risk,
    label = if_else(
      pct >= 5,
      sprintf("%d\n(%.1f%%)", n, pct),
      ""
    )
  )

library(ggplot2)

daily_plot <- ggplot(
  plot_long,
  aes(
    x = day_relative_to_ast,
    y = n,
    fill = status
  )
) +

  geom_col(
    width = 0.82,
    colour = "grey35",
    linewidth = 0.35
  ) +

  geom_text(
    aes(label = label),
    position = position_stack(vjust = 0.5),
    size = 3.2,
    lineheight = 0.9
  ) +

  annotate(
    "text",
    x = -1.45,
    y = max(plot_summary$at_risk) * 1.08,
    label = "N at risk",
    fontface = "bold",
    hjust = -6,
    size = 5
  ) +

  geom_text(
    data = plot_summary,
    aes(
      x = day_relative_to_ast,
      y = at_risk,
      label = at_risk
    ),
    inherit.aes = FALSE,
    vjust = -0.45,
    fontface = "bold",
    size = 4.3
  ) +

  geom_vline(
    xintercept = 0,
    linetype = "22",
    colour = "grey45",
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 0,
    y = max(plot_summary$at_risk) * 1.145,
    label = "AST available",
    colour = "grey35",
    fontface = "italic",
    size = 4
  ) +

 scale_fill_manual(
  values = c(
    "#4C78A8",
    "#D9D9D9"
  )
) +
  scale_x_continuous(
    breaks = -1:7
  ) +
  expand_limits(
    y = max(plot_summary$at_risk) * 1.18
  ) +
  labs(
    x = "Day relative to AST availability",
    y = "Patients in follow-up"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 12),
    axis.title = element_text(
      face = "bold",
      size = 16
    ),
    axis.text = element_text(size = 13),
    plot.subtitle = element_text(
      size = 12,
      colour = "grey30",
      margin = margin(b = 15)
    ),
    plot.margin = margin(
      t = 20,
      r = 20,
      b = 10,
      l = 15
    )
  )

daily_plot
