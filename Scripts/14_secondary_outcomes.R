# Estimate treatment effects for binary and continuous outcomes
library(survey)
library(dplyr)
library(broom)
library(knitr)

outcomes <- ccw_complete %>%
  group_by(recordid) %>%
  summarise(
    first14_death = first(first14_death),
    in_hospital_death = first(in_hospital_death),
    carbapenem_days = first(carbapenem_days),
    carbapenem_free_days = first(carbapenem_free_days),
    clinical_failure = first(clinical_failure),
    carbapenem_reescalation = first(carbapenem_reescalation),
    icu_after_ast = first(icu_after_ast),
    ab_days_pure = first(ab_days_pure),
    first_los = first(first_los),
    .groups = "drop"
  )

ccw_analysis <- ccw_analysis %>%
  left_join(outcomes, by = "recordid")

des <- svydesign(
  ids = ~recordid,
  weights = ~ipcw_trunc,
  data = ccw_analysis
)

analyse_binary_outcome <- function(outcome, outcome_label, design = des) {

  model_rr <- svyglm(
    reformulate("strategy", response = outcome),
    design = design,
    family = quasibinomial(link = "log")
  )

  rr <- tidy(
    model_rr,
    conf.int = TRUE,
    exponentiate = TRUE
  ) %>%
    filter(term == "strategyswitch") %>%
    transmute(
      Outcome = outcome_label,
      Measure = "RR",
      Estimate = estimate,
      `95% CI lower` = conf.low,
      `95% CI upper` = conf.high,
      `p-value` = p.value
    )

  model_rd <- svyglm(
    reformulate("strategy", response = outcome),
    design = design,
    family = quasibinomial(link = "identity")
  )

  rd <- tidy(
    model_rd,
    conf.int = TRUE
  ) %>%
    filter(term == "strategyswitch") %>%
    transmute(
      Outcome = outcome_label,
      Measure = "RD",
      Estimate = estimate,
      `95% CI lower` = conf.low,
      `95% CI upper` = conf.high,
      `p-value` = p.value
    )

  bind_rows(rr, rd)
}

analyse_continuous_outcome <- function(outcome, outcome_label, design = des) {

  model <- svyglm(
    reformulate("strategy", response = outcome),
    design = design,
    family = gaussian()
  )

  tidy(
    model,
    conf.int = TRUE
  ) %>%
    filter(term == "strategyswitch") %>%
    transmute(
      Outcome = outcome_label,
      Measure = "MD",
      Estimate = estimate,
      `95% CI lower` = conf.low,
      `95% CI upper` = conf.high,
      `p-value` = p.value
    )
}

binary_results <- bind_rows(

  analyse_binary_outcome(
    outcome = "first14_death",
    outcome_label = "14-day mortality"
  ),

  analyse_binary_outcome(
    outcome = "in_hospital_death",
    outcome_label = "In-hospital mortality"
  ),

  analyse_binary_outcome(
    outcome = "icu_after_ast",
    outcome_label = "ICU admission after AST results",
    design = subset(des, !is.na(icu_after_ast))
  ),

  analyse_binary_outcome(
    outcome = "clinical_failure",
    outcome_label = "Composite clinical failure"
  )
)

continuous_results <- bind_rows(

  analyse_continuous_outcome(
    outcome = "first_los",
    outcome_label = "Length of hospital stay"
  ),

  analyse_continuous_outcome(
    outcome = "ab_days_pure",
    outcome_label = "Overall antibiotic duration"
  ),

  analyse_continuous_outcome(
    outcome = "carbapenem_days",
    outcome_label = "Carbapenem duration"
  ),

  analyse_continuous_outcome(
    outcome = "carbapenem_free_days",
    outcome_label = "Carbapenem-free days"
  )
)

secondary_results <- bind_rows(
  binary_results,
  continuous_results
) %>%
  mutate(
    Estimate = round(Estimate, 4),
    `95% CI lower` = round(`95% CI lower`, 3),
    `95% CI upper` = round(`95% CI upper`, 3),
    `p-value` = if_else(
      `p-value` < 0.001,
      "<0.001",
      sprintf("%.3f", `p-value`)
    )
  )

kable(
  secondary_results,
  align = c("l", "l", "r", "r", "r", "r"),
  caption = "Weighted estimates for secondary outcomes"
)

# Predict strategy-specific outcomes
newdata <- data.frame(
  strategy = c("control", "switch")
)

get_estimates <- function(model, outcome) {

  pred <- predict(
    model,
    newdata = newdata,
    type = "response"
  )

  se <- SE(pred)

  data.frame(
    Outcome = outcome,
    Strategy = c("No de-escalation", "De-escalation"),
    Estimate = as.numeric(pred),
    Lower_CI = as.numeric(pred) - 1.96 * se,
    Upper_CI = as.numeric(pred) + 1.96 * se
  )
}

model_14d <- svyglm(
  first14_death ~ strategy,
  design = des,
  family = quasibinomial(link = "identity")
)

res_14d <- get_estimates(model_14d, "14-day mortality")

model_hosp <- svyglm(
  in_hospital_death ~ strategy,
  design = des,
  family = quasibinomial(link = "identity")
)

res_hosp <- get_estimates(model_hosp, "In-hospital mortality")

model_icu <- svyglm(
  icu_after_ast ~ strategy,
  design = subset(des, !is.na(icu_after_ast)),
  family = quasibinomial(link = "identity")
)

res_icu <- get_estimates(model_icu, "ICU admission after AST")

model_los <- svyglm(
  first_los ~ strategy,
  design = des,
  family = gaussian()
)

res_los <- get_estimates(model_los, "Length of hospital stay")

model_ab <- svyglm(
  ab_days_pure ~ strategy,
  design = des,
  family = gaussian()
)

res_ab <- get_estimates(model_ab, "Overall antibiotic duration")

model_carba <- svyglm(
  carbapenem_days ~ strategy,
  design = des,
  family = gaussian()
)

res_carba <- get_estimates(model_carba, "Carbapenem duration")

model_cfd <- svyglm(
  carbapenem_free_days ~ strategy,
  design = des,
  family = gaussian()
)

res_cfd <- get_estimates(model_cfd, "Carbapenem-free days")

estimated_outcomes <- bind_rows(
  res_14d,
  res_hosp,
  res_icu,
  res_los,
  res_ab,
  res_carba,
  res_cfd
)

estimated_outcomes

estimated_outcomes <- estimated_outcomes %>%
  tibble::as_tibble()

estimated_outcomes

# Estimate day 28 mortality using the original primary weights
library(splines)

des_28 <- svydesign(
  ids = ~recordid,
  weights = ~ipcw_trunc,
  data = ccw_analysis
)

final_model_28 <- svyglm(
  first28_death ~ strategy + mock_time_to_ast,
  design = des_28,
  family = quasibinomial(link = "identity")
)

cbind(
  RD = coef(final_model_28),
  confint(final_model_28)
)

median_ast <- median(ccw_analysis$mock_time_to_ast, na.rm = TRUE)

pred_28 <- predict(
  final_model_28,
  newdata = data.frame(
    strategy = c("control", "switch"),
    mock_time_to_ast = median_ast
  ),
  type = "response"
)

pred_28
SE(pred_28)

cbind(
  Estimate = pred_28,
  Lower = pred_28 - 1.96 * SE(pred_28),
  Upper = pred_28 + 1.96 * SE(pred_28)
)
