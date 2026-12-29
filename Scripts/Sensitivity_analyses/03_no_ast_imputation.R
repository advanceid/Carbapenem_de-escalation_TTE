# Sensitivity analysis 3: Observed AST dates only
# In 03_ast_landmark.R, replace the time_to_ast and mock_time_to_ast assignments.
# Resume with the calculation of in_followup_ast.

third_gcs <- third_gcs %>%
  filter(!is.na(ast_date))

third_gcs <- third_gcs %>%
  mutate(mock_time_to_ast = as.integer(ast_date - inf_onset))
