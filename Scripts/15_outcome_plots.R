# Plot risk differences and export the binary outcome figure
library(forestploter)
forest_binary <- secondary_results %>%
  filter(Measure == "RD")

primary <- tibble(
  Outcome = "21-day mortality",
  Measure = "RD",
  Estimate = coef(final_model)["strategyswitch"],
  `95% CI lower` = confint(final_model)["strategyswitch",1],
  `95% CI upper` = confint(final_model)["strategyswitch",2]
)

secondary28 <- tibble(
  Outcome = "28-day mortality",
  Measure = "RD",
  Estimate = coef(final_model_28)["strategyswitch"],
  `95% CI lower` = confint(final_model_28)["strategyswitch",1],
  `95% CI upper` = confint(final_model_28)["strategyswitch",2]
)

forest_binary <- bind_rows(primary,  secondary28, forest_binary)

forest_binary <- forest_binary %>%
  filter(Outcome != "Composite clinical failure")

forest_binary <- forest_binary %>%
  mutate(
    Estimate = Estimate * 100,
    `95% CI lower` = `95% CI lower` * 100,
    `95% CI upper` = `95% CI upper` * 100
  )

plot_df <- forest_binary %>%
  mutate(
    `RD (95% CI)` = sprintf(
      "%.1f (%.1f to %.1f)",
      Estimate,
      `95% CI lower`,
      `95% CI upper`
    ),
    Forest = strrep(" ", 20)
  ) %>%
  select(
    Outcome,
    `RD (95% CI)`,
    Forest,
    Estimate,
    `95% CI lower`,
    `95% CI upper`
  )

plot_df <- bind_rows(
  plot_df[1,] %>%
    mutate(
      Outcome = "Primary outcome",
      `RD (95% CI)` = "",
      Estimate = NA,
      `95% CI lower` = NA,
      `95% CI upper` = NA
    ),
  plot_df[1,],
  plot_df[1,] %>%
    mutate(
      Outcome = "Secondary mortality and ICU outcomes",
      `RD (95% CI)` = "",
      Estimate = NA,
      `95% CI lower` = NA,
      `95% CI upper` = NA
    ),
  plot_df[-1,]
)

plot_df$Forest <- paste(rep(" ", 55), collapse = "")

names(plot_df)[names(plot_df) == "Forest"] <- "Risk difference (%)"

plot_df$Outcome <- dplyr::recode(
  plot_df$Outcome,
  "ICU admission after AST results" =
    "ICU admission\nafter AST results"
)

plot_df$Outcome <- dplyr::recode(
  plot_df$Outcome,
  "Composite clinical failure" =
    "Composite outcome"
)

tm <- forest_theme(
  base_size = 12,
  refline_col = "grey60",
  refline_lty = "dashed",
  ci_col = "black",
  ci_fill = "black",
  ci_pch = 15,
  ci_lwd = 1.2,
  core = list(
    bg_params = list(
      fill = "white",
      col = NA
    ),
    padding = grid::unit(c(0.5,0.5), "mm")

  ),
  colhead = list(
    fg_params = list(
      fontface = "bold",
      fontsize = 12
    )
  )
)

p <- forest(

  plot_df[,1:3],
  est = plot_df$Estimate,
  lower = plot_df$`95% CI lower`,
  upper = plot_df$`95% CI upper`,
  ci_column = 3,
  ref_line = 0,
  xlim = c(-15,15),

  ticks_at = c(-15,0,15),

  xlab = "Risk difference (%)",

  theme = tm
)

p <- edit_plot(
  p,
  row = c(1,3),
  col = 1,
  gp = grid::gpar(fontface = "bold")
)

p <- edit_plot(
  p,
  row = c(1,3),
  col = 2,
  gp = grid::gpar(fontface = "bold")
)

p <- add_border(
  p,
  part = "header",
  where = "bottom"
)

p <- add_border(
  p,
  row = 2,
  where = "bottom",
  gp = grid::gpar(
    col = "grey70",
    lwd = 1
  )
)

p <- edit_plot(
  p,
  part = "header",
  gp = grid::gpar(
    fontface = "bold",
    fontsize = 13
  )
)

p <- edit_plot(
  p,
  row = c(1,3),
  col = 1:3,
  gp = grid::gpar(
    fontface = "bold",
    fontsize = 12
  )
)

plot(
  p,
  autofit = TRUE
)

pdf(
  "outputs/RD.pdf",
  width = 11.7,
  height = 8.3
)
plot(p)
dev.off()

png(
  "outputs/RD.png",
  width = 11.7,
  height = 20,
  units = "in",
  res = 600
)
plot(p)
dev.off()

# Plot mean differences in days
forest_continuous <- secondary_results %>%
  filter(Measure == "MD")

plot_df_cont <- forest_continuous %>%
  mutate(

    `MD (95% CI)` = sprintf(
      "%.1f (%.1f to %.1f)",
      Estimate,
      `95% CI lower`,
      `95% CI upper`
    ),

    Forest = paste(rep(" ",55), collapse="")
  ) %>%
  select(
    Outcome,
    `MD (95% CI)`,
    Forest,
    Estimate,
    `95% CI lower`,
    `95% CI upper`
  )

plot_df_cont <- bind_rows(

  plot_df_cont[1,] %>%
    mutate(
      Outcome = "Secondary continuous outcomes",
      `MD (95% CI)` = "",
      Estimate = NA_real_,
      `95% CI lower` = NA_real_,
      `95% CI upper` = NA_real_
    ),

  plot_df_cont
)

plot_df_cont <- plot_df_cont %>%
  mutate(

    Outcome = case_when(

      Outcome == "Length of hospital stay" ~
        "Length of\nhospital stay",

      Outcome == "Overall antibiotic duration" ~
        "Overall antibiotic\nduration",

      Outcome == "Carbapenem duration" ~
        "Carbapenem\nduration",

      Outcome == "Carbapenem-free days" ~
        "Carbapenem-free\ndays",

      TRUE ~ Outcome
    )
  )

names(plot_df_cont)[3] <- "Mean difference (days)"

tm <- forest_theme(

  base_size = 12,

  refline_col = "grey60",
  refline_lty = "dashed",

  ci_col = "black",
  ci_fill = "black",
  ci_pch = 15,
  ci_lwd = 1.2,

  core = list(

    bg_params = list(
      fill = "white",
      col = NA
    ),

    padding = grid::unit(c(0.5,0.5),"mm")
  ),

  colhead = list(

    fg_params = list(
      fontface = "bold",
      fontsize = 12
    )
  )
)

p <- forest(
  plot_df_cont[,1:3],
  est = plot_df_cont$Estimate,
  lower = plot_df_cont$`95% CI lower`,
  upper = plot_df_cont$`95% CI upper`,
  ci_column = 3,
  ref_line = 0,
  xlim = c(-10,10),
  ticks_at = c(-10,0,10),
  xlab = NULL,
  theme = tm
)

p <- add_border(
  p,
  part = "header",
  where = "bottom"
)

p <- edit_plot(
  p,
  row = 1,
  col = 1:3,
  gp = grid::gpar(
    fontface = "bold",
    fontsize = 12
  )
)

p <- edit_plot(
  p,
  part = "header",
  gp = grid::gpar(
    fontface = "bold",
    fontsize = 13
  )
)

plot(
  p,
  autofit = TRUE)
