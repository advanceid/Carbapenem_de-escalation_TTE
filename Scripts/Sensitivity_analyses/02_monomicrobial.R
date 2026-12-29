# Sensitivity analysis 2: Monomicrobial Gram-negative infections
# In 02_microbiology.R, replace the pathogen_combined_types_ori filter.
# Retain the subsequent Class == "GNB" filter.

ast <- ast %>%
  filter(pathogen_combined_types_ori %in% c("Gram-negative bacteria (GNB)"))
