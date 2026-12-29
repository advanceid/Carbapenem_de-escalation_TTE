# Attach mortality endpoints to the analysis dataset
ccw_analysis <- ccw_analysis %>%
  left_join(baseline %>% select(recordid, first28_death), by = "recordid")

ccw_analysis <- ccw_analysis %>%
  left_join(
    ccw_complete %>%
      distinct(recordid, death21_after_ast),
    by = "recordid"
  )

ccw_analysis <- ccw_analysis %>%
  mutate(
    high_qsofa = if_else(severity_score >= 2, 1L, 0L)
  )

# Estimate 21-day mortality risk ratios, risk differences and risks
library(survey)

des <- svydesign(
  ids = ~recordid,
  weights = ~ipcw_trunc,
  data = ccw_analysis
)

final_model <- svyglm(
  death21_after_ast ~ strategy,
  design = des,
  family = binomial(link = "log")
)

exp(cbind(RR = coef(final_model), confint(final_model)))

des <- svydesign(
  ids = ~recordid,
  weights = ~ipcw_trunc,
  data = ccw_analysis
)

final_model <- svyglm(
  death21_after_ast ~ strategy,
  design = des,
  family = quasibinomial(link = "identity")
)

cbind(RD = coef(final_model), confint(final_model))

model_rd <- svyglm(
  death21_after_ast ~ strategy,
  design = des,
  family = quasibinomial(link = "identity")
)

newdata <- data.frame(
  strategy = c("control", "switch")
)

pred <- predict(
  model_rd,
  newdata = newdata,
  type = "response"
)

pred
SE(pred)
