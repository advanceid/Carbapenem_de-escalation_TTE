# Estimate relative excess risk due to interaction
library(interactionR)
library(flextable)

# ICU status
fit_reri_icu <- glm(
  death21_after_ast ~ strategy * ICU_baseline,
  family = binomial(link = "log"),
  data = ccw_analysis,
  weights = ipcw_icu_trunc
)

res_icu <- interactionR(
  model = fit_reri_icu,
  exposure_names = c("ICU_baseline", "strategy"),
  ci.type = "mover",
  ci.level = 0.95,
  em = FALSE,
  recode = FALSE
)

# qSOFA score
fit_reri_qsofa <- glm(
  death21_after_ast ~ strategy * high_qsofa,
  family = binomial(link = "log"),
  data = ccw_analysis,
  weights = ipcw_qsofa_trunc
)

res_qsofa <- interactionR(
  model = fit_reri_qsofa,
  exposure_names = c("high_qsofa", "strategy"),
  ci.type = "mover",
  ci.level = 0.95,
  em = FALSE,
  recode = FALSE
)

# Age group
fit_reri_age <- glm(
  death21_after_ast ~ strategy * age_group,
  family = binomial(link = "log"),
  data = ccw_analysis,
  weights = ipcw_age_trunc
)

res_age <- interactionR(
  model = fit_reri_age,
  exposure_names = c("age_group", "strategy"),
  ci.type = "mover",
  ci.level = 0.95,
  em = FALSE,
  recode = FALSE
)

# Pathogen group
fit_reri_pathogen <- glm(
  death21_after_ast ~ strategy * pathogen_group,
  family = binomial(link = "log"),
  data = ccw_analysis,
  weights = ipcw_pathogen_trunc
)

res_pathogen <- interactionR(
  model = fit_reri_pathogen,
  exposure_names = c("pathogen_group", "strategy"),
  ci.type = "mover",
  ci.level = 0.95,
  em = FALSE,
  recode = FALSE
)

# Country income group
fit_reri_country <- glm(
  death21_after_ast ~ strategy * LMIC,
  family = binomial(link = "log"),
  data = ccw_analysis,
  weights = ipcw_lmic_trunc
)

res_country <- interactionR(
  model = fit_reri_country,
  exposure_names = c("LMIC", "strategy"),
  ci.type = "mover",
  ci.level = 0.95,
  em = FALSE,
  recode = FALSE
)

zz <- capture.output({
  ft_icu <- interactionR_table(
    res_icu,
    file_path = tempdir()
  )

  ft_qsofa <- interactionR_table(
    res_qsofa,
    file_path = tempdir()
  )

  ft_age <- interactionR_table(
    res_age,
    file_path = tempdir()
  )

  ft_pathogen <- interactionR_table(
    res_pathogen,
    file_path = tempdir()
  )

  ft_country <- interactionR_table(
    res_country,
    file_path = tempdir()
  )
})

ft_icu
ft_qsofa
ft_age
ft_pathogen
ft_country
