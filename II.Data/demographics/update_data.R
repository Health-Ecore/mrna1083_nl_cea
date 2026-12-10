box::use(cbsodataR[...])
box::use(dplyr[...])

cbs_popproj <- cbs_get_data("85743NED")
cbs_popproj_meta <- cbs_get_meta("85743NED")


# import population projections
tidy_popproj <- cbs_popproj |>
  filter(
    Geslacht %in% c("3000   ", "4000   "),
    Herkomstland == "T001040",
    Geboorteland == "T001638"
  ) |>
  left_join(cbs_popproj_meta$Leeftijd, by = c("Leeftijd" = "Key")) |>
  mutate(
    sex = case_when(
      Geslacht == "3000   " ~ "male",
      Geslacht == "4000   " ~ "female",
    ),
    sex = as.factor(sex),
    year = as.integer(stringr::str_sub(Perioden, 1, 4)),
    age = round((as.double(Leeftijd) - 10000) / 100),
    digits = 0
  ) |>
  filter(Leeftijd > 10000, Leeftijd <= 19800, year >= 2025) |>
  select(year, sex, age, population = BevolkingOp1Januari_1)

cbs_pophist <- cbs_get_data(
  id = "85721NED",
  Herkomstland = "T001040",
  Geboorteland = "T001638",
  GeboortelandOuders = "T001638"
)
cbs_pophist_meta <- cbs_get_meta("85721NED")

tidy_pophist <- cbs_pophist |>
  filter(
    Geslacht %in% c("3000   ", "4000   "),
    Herkomstland == "T001040",
    Geboorteland == "T001638",
    stringr::str_sub(Perioden, 5, 8) == "MM01"
  ) |>
  left_join(cbs_pophist_meta$Leeftijd, by = c("Leeftijd" = "Key")) |>
  mutate(
    sex = case_when(
      Geslacht == "3000   " ~ "male",
      Geslacht == "4000   " ~ "female",
    ),
    sex = as.factor(sex),
    year = as.integer(stringr::str_sub(Perioden, 1, 4)),
    age = round((as.double(Leeftijd) - 10000) / 100),
    digits = 0
  ) |>
  filter(Leeftijd > 10000, Leeftijd <= 19800, year < 2025) |>
  select(year, sex, age, population = BevolkingOpDeEersteVanDeMaand_1)

total_pop <- bind_rows(tidy_pophist, tidy_popproj) |>
  arrange(age, sex, year)

arrow::write_dataset(
  total_pop,
  path = "II.Data/demographics/demographics_saved"
)


# import life expectancy

cbs_le <- cbs_get_data("37360ned")
cbs_le_meta <- cbs_get_meta("37360ned")

tidy_le <- cbs_le |>
  filter(
    Geslacht == "T001038",
    Perioden == "2016TM21",
    LeeftijdOp31December != "22100"
  ) |>
  mutate(age = round((as.double(LeeftijdOp31December) - 10000) / 100, 0)) |>
  select(age, le = Levensverwachting_4)

arrow::write_dataset(tidy_le, path = "II.Data/demographics/le")


# import labour participation
period <- "2024KW01"
cbs_labpar <- cbs_get_data("85264ned")
cbs_labpar_meta <- cbs_get_meta("85264ned")

tidy_labpar <- cbs_labpar |>
  left_join(cbs_labpar_meta$Leeftijd, by = c("Leeftijd" = "Key")) |>
  mutate(Key = as.double(Leeftijd)) |>
  filter(
    Geslacht == "T001038",
    HoogstBehaaldOnderwijsniveau == "T001143",
    Key >= 70400,
    Key <= 71500,
    Perioden == period
  ) |>
  mutate(
    min_age = as.double(stringr::str_sub(Title, 1, 3)),
    max_age = as.double(stringr::str_sub(Title, 8, 9)) - 1,
    participation = NettoArbeidsparticipatie_24 / 100
  ) |>
  select(
    age = Title,
    min_age,
    max_age,
    participation
  )

arrow::write_dataset(
  tidy_labpar,
  path = "II.Data/demographics/labour_participation"
)


# import labour duration
cbs_labdur <- cbs_get_data("85275ned")
cbs_labdur_meta <- cbs_get_meta("85275ned")

tidy_labdur <- cbs_labdur |>
  left_join(
    cbs_labdur_meta$Persoonskenmerken,
    by = c("Persoonskenmerken" = "Key")
  ) |>
  filter(Geslacht == "T001038", Perioden == period, CategoryGroupID == 2) |>
  mutate(
    min_age = as.double(stringr::str_sub(Title, 11, 12)),
    max_age = as.double(stringr::str_sub(Title, 18, 19)) - 1,
    age_interval = max_age - min_age
  ) |>
  filter(age_interval == 9) |>
  select(min_age, max_age, labourduration = GemiddeldeArbeidsduurInUren_10)

arrow::write_dataset(tidy_labdur, path = "II.Data/demographics/labour_duration")


# import nursing home data
cbs_nursing <- cbs_get_data("82887NED")
cbs_nursing_meta <- cbs_get_meta("82887NED")

pop_nursing <- tidy_popproj |>
  filter(year == 2025) |>
  mutate(
    min_age = case_when(
      age >= 95 ~ 95,
      age < 95 ~ age
    )
  ) |>
  group_by(min_age) |>
  summarise(pop = sum(population))

tidy_nursing <- cbs_nursing |>
  left_join(cbs_nursing_meta$Leeftijd, by = c("Leeftijd" = "Key")) |>
  filter(
    Perioden == max(Perioden),
    Geslacht == "T001038",
    CategoryGroupID == 3
  ) |>
  mutate(
    min_age = case_when(
      Title == "95 jaar of ouder" ~ as.integer(95),
      .default = as.integer(stringr::str_extract(Title, "(\\d)+"))
    ),
    max_age = case_when(
      Title == "95 jaar of ouder" ~ as.integer(100),
      .default = as.integer(stringr::str_extract(Title, "(\\d)+"))
    )
  ) |>
  left_join(pop_nursing, by = "min_age") |>
  mutate(prop_nursing = VerzorgingsEnVerpleeghuis_7 / pop) |>
  select(min_age, max_age, prop_nursing)

arrow::write_dataset(tidy_nursing, path = "II.Data/demographics/nursing_home")


# data from Nivel Monitor Vaccinatiegraad NPG 2023 v20240916.pdf
# 50-59 calculated from NIVEL and CBS data (internal population estimate)
high_risk <- tibble(
  min_age = c(50, 60, 65, 70, 75, 80),
  max_age = c(59, 64, 69, 74, 79, 99),
  n_med_ind = c((200000 + 202000), 24789, 27285, 28640, 31826, 33553),
  n_no_med_ind = c((530000 + 370000), 54319, 38828, 28815, 21796, 14429)
) |>
  mutate(total = n_med_ind + n_no_med_ind, prop = n_med_ind / total)

arrow::write_dataset(
  high_risk,
  path = "II.Data/demographics/high_risk_population"
)

# Mortality probability
cbs_mort <- cbs_get_data("70701NED")
cbs_mort_meta <- cbs_get_meta("70701NED")

tidy_surv <- cbs_mort |>
  filter(Geslacht == "T001038") |>
  left_join(cbs_mort_meta$Leeftijd, by = c("LeeftijdOp31December" = "Key")) |>
  mutate(
    sex = case_when(
      Geslacht == "3000   " ~ "male",
      Geslacht == "4000   " ~ "female",
    ),
    sex = as.factor(sex),
    year = as.integer(stringr::str_sub(Perioden, 1, 4)),
    age = (as.double(LeeftijdOp31December) - 10000) / 100,
    prob = KansOm1JaarOuderTeWorden_1 / 100
  ) |>
  filter(age >= 1, year == 2024) |>
  select(age, prob)

arrow::write_dataset(
  tidy_surv,
  path = "II.Data/demographics/prob_survival"
)

# import hospitalizations
cbs_hosp <- cbs_get_data("84522NED")
cbs_hosp_meta <- cbs_get_meta("84522NED")

incl_key <- c(
  "lower respiratory infections" = "A025637",
  "influenza" = "A025640",
  "covid-19" = "A050879",
  "tia" = "A025632",
  "ischaemic heart disease" = "A025619",
  "cerebrovascular diseases" = "A025633",
  "heart failure" = "A025624"
)

definition_covid <- "A050879"
definition_influenza <- "A025640"
definition_lrti <- "A025637"
definition_respiratory_inclcovid <- c("A025637", "A025640", "A050879")
definition_respiratory_exclcovid <- c("A025637", "A025640")
definition_cardiovascular <- c("A025619", "A025633", "A025624")

tidy_hosp <- cbs_hosp |>
  filter(
    Diagnose %in% incl_key,
    Geslacht == "T001038",
    Leeftijd != "10000  ",
    UrgentieOpname != "A047729"
  ) |>
  left_join(
    select(cbs_hosp_meta$Leeftijd, Key, age_cat = Title),
    by = c("Leeftijd" = "Key")
  ) |>
  left_join(
    tibble(key = incl_key, icd = names(incl_key)),
    by = c("Diagnose" = "key")
  ) |>
  left_join(
    select(
      cbs_hosp_meta$Diagnose,
      Key,
      nl_descr = Title,
      icd_code = Description
    ),
    by = c("Diagnose" = "Key")
  ) |>
  mutate(
    year = as.integer(stringr::str_sub(Perioden, 1, 4)),
    urgency = case_when(
      UrgentieOpname == "T001530" ~ "total",
      UrgentieOpname == "A047728" ~ "urgent only"
    ),
    age_min = as.integer(stringr::str_extract(age_cat, "^\\d+")),
    age_max = as.integer(stringr::str_extract(age_cat, "\\d+(?=\\s*jaar$)")),
    age_max = if_else(age_min == 85 & is.na(age_max), as.integer(100), age_max),
    cat_cardiorespiratory = TRUE,
    cat_covid = if_else(Diagnose %in% definition_covid, TRUE, FALSE),
    cat_influenza = if_else(Diagnose %in% definition_influenza, TRUE, FALSE),
    cat_lrti = if_else(Diagnose %in% definition_lrti, TRUE, FALSE),
    cat_respiratory_inclcovid = if_else(
      Diagnose %in% definition_respiratory_inclcovid,
      TRUE,
      FALSE
    ),
    cat_respiratory_exclcovid = if_else(
      Diagnose %in% definition_respiratory_exclcovid,
      TRUE,
      FALSE
    ),
    cat_cardiovascular = if_else(
      Diagnose %in% definition_cardiovascular,
      TRUE,
      FALSE
    ),
    pop_size = (Opnamen_1 / (OpnamenPer10000Inwoners_2 / 10000))
  ) |>
  select(
    year,
    age_min,
    age_max,
    pop_size,
    icd,
    nl_descr,
    icd_code,
    urgency,
    admissions = Opnamen_1,
    mortality = Overledenen_3,
    starts_with("cat_")
  ) |>
  mutate(
    admissions = admissions,
    mortality = mortality
  )

arrow::write_dataset(
  tidy_hosp,
  path = "II.Data/hospitalization/probs"
)
