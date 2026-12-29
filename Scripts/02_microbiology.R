# Select infections with a Gram-negative organism
gnb <- c(
  "Acinetobacter spp.",
  "Achromobacter",
  "Aeromonas",
  "Alcaligenes",
  "Burkholderia",
  "Chromobacterium",
  "Chryseobacterium",
  "Citrobacter",
  "Comamonas",
  "Cronobacter",
  "Cupriavidus",
  "E. coli",
  "Edwardsiella",
  "Elizabethkingia",
  "Enterobacter",
  "Flavobacterium",
  "Haemophilus",
  "Halomonas",
  "K. pneumoniae",
  "Kalamiella",
  "Klebsiella",
  "Kluyvera",
  "Leclercia",
  "Moraxella",
  "Morganella",
  "Myroides",
  "Neisseria",
  "Ochrobactrum",
  "Pandoraea",
  "Pantoea",
  "Pasteurella",
  "Plesiomonas",
  "Pluralibacter",
  "Proteus",
  "Providencia",
  "Pseudomonas spp.",
  "Ralstonia",
  "Raoultella",
  "Roseomonas",
  "Serratia",
  "Shewanella",
  "Sphingomonas",
  "Stenotrophomonas spp."
)

pattern <- str_c(str_replace_all(gnb, "\\.", "\\\\."), collapse = "|")

patient_day <- patient_day %>%
  filter(str_detect(org_combined, pattern))

n_distinct(patient_day$recordid)

# Extract susceptibility results for Gram-negative isolates
ast <- ast %>%
  filter(pathogen_combined_types_ori %in% c("Gram-negative bacteria (GNB)", "Mixed (GNB + GPB)", "GNB with fungi"))

ast <- ast %>%
  filter(Class == "GNB")

ast_3gc <- ast %>%
  select(
    recordid,
    Cefixime,
    Cefotaxime,
    Ceftazidime,
    Ceftriaxone,
    `Ceftazidime/clavulanic acid`,
    Cefazolin,
    Cephalexin,
    Cefepime,
    Cefpirome,
    Aztreonam,
    `Amoxicillin-clavulanate`,
    `Ampicillin/sulbactam`,
    `Cefotaxime/clavulanic acid`,
    Amoxicillin,
    Ampicillin,
    Cefoxitin,
    Cefuroxime,
    Meropenem,
    `Piperacillin/tazobactam`,
    Imipenem,
    `ris_Third-generation cephalosporin`,
    ris_Carbapenem,
    pathogen_combined_types_ori,
    Class
  )

# Apply the beta-lactam and carbapenem susceptibility criteria
patient_day <- patient_day %>%
  left_join(ast_3gc, by = "recordid") %>%
  mutate(
    eligible_3gc =
      (
        Cefixime %in% c(2,3) |
        Cefotaxime %in% c(2,3) |
        Ceftazidime %in% c(2,3) |
        Ceftriaxone %in% c(2,3) |
        `Ceftazidime/clavulanic acid` %in% c(2,3) |
        Cefazolin %in% c(2,3) |
        Cephalexin %in% c(2,3) |
        Cefepime %in% c(2,3) |
        Cefpirome %in% c(2,3) |

        `Piperacillin/tazobactam` %in% c(2,3) |
        `Amoxicillin-clavulanate` %in% c(2,3) |
          `Ampicillin/sulbactam` %in% c(2,3) |
        `Cefotaxime/clavulanic acid` %in% c(2,3) |
        Amoxicillin %in% c(2,3) |
        Ampicillin %in% c(2,3) |
        Cefoxitin %in% c(2,3) |
        Cefuroxime %in% c(2,3)
       )  &
      (
        (Meropenem != 1 & Imipenem != 1) |
        (Meropenem == 1 & Imipenem %in% c(3)) |
        (Imipenem == 1 & Meropenem %in% c(3))
      )
  )

third_gcs <- patient_day %>%
  filter(eligible_3gc == TRUE)

n_distinct(third_gcs$recordid)

# Match treatments to the first 97 columns of the original AST extract
cols_to_add <- setdiff(names(ast)[1:97], names(third_gcs))

third_gcs <- third_gcs %>%
  left_join(
    ast %>%
      select(recordid, all_of(cols_to_add)),
    by = "recordid"
  )

third_gcs$active_therapy <- map_int(seq_len(nrow(third_gcs)), function(i){

  if (is.na(third_gcs$ab_combo[i]) || third_gcs$ab_combo[i] == "No therapy")
    return(0)

  abs <- str_split(third_gcs$ab_combo[i], "\\+")[[1]] |>
    str_trim()

  cols <- intersect(abs, names(third_gcs))

  if (length(cols) == 0)
    return(0)

  any(unlist(third_gcs[i, cols]) %in% c(2, 3), na.rm = TRUE)
})

third_gcs <- third_gcs %>%
  select(recordid, day_relative_to_onset, active_therapy, ab_combo, Ceftriaxone, Ceftazidime,
         Cefepime, Cefixime, Cefazolin, Cefotaxime, everything())
