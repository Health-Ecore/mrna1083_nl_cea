set.seed(1991)

box::use(dplyr[...])
box::use(purrr[...])
box::use(future[...])
box::use(furrr[...])
box::use(stringr[...])

options(box.path = getwd())
box::purge_cache()
box::use(IV.Functions / currency_cbs)
box::use(IV.Functions / demographics)
box::use(IV.Functions / reference_prices)
box::use(IV.Functions / vaccine)
box::use(IV.Functions / discounting)
box::use(IV.Functions / draws)
box::use(IV.Functions / utilities)
box::use(IV.Functions / productivity)
box::use(IV.Functions / paid)
box::use(IV.Functions / prep)
box::use(IV.Functions / combi_analysis)
box::use(IV.Functions / flu_dectree)
box::use(IV.Functions / covid_dectree)
box::use(IV.Functions / extraction)
box::use(IV.Functions / dsa)
box::use(IV.Functions / combi_pipeline)

n_iter <- iter <- 2500
n_cores <- 8
probabilistic <- TRUE

rds_dir <- "V. Output/combi_manuscript"
if (!dir.exists(rds_dir)) {
  dir.create(rds_dir, recursive = TRUE)
}

vaccines_flu <- list(
  no_vaccine = list(
    name = "no_vaccine",
    nice_name = "No vaccine",
    settings_file = "no_vaccine",
    waning = "none",
    reference_vaccine = NA,
    price = 0
  ),
  flu_sd = list(
    name = "flu_sd",
    nice_name = "Standard-dose influenza vaccine",
    settings_file = "flu_sd",
    waning = "none",
    reference_vaccine = "no_vaccine",
    price = 8
  ),
  flu_mrna_combi = list(
    name = "flu_mrna_combi",
    nice_name = "mRNA influenza within combination vaccine (GP admin)",
    settings_file = "flu_mrna",
    waning = "none",
    reference_vaccine = "flu_sd",
    price = 100
  ),
  flu_mrna_combi_ggd = list(
    name = "flu_mrna_combi_ggd",
    nice_name = "mRNA influenza within combination vaccine (GGD admin)",
    settings_file = "flu_mrna",
    waning = "none",
    reference_vaccine = "flu_sd",
    price = 100
  )
)

vaccines_covid <- list(
  no_vaccine = list(
    name = "no_vaccine",
    nice_name = "No vaccine",
    settings_file = "no_vaccine",
    waning = "none",
    reference_vaccine = "no_vaccine",
    price = 0
  ),
  covid_current = list(
    name = "covid_current",
    nice_name = "Current COVID-vaccine",
    settings_file = "covid_current",
    waning = "none",
    reference_vaccine = "no_vaccine",
    price = 30
  ),
  covid_1283_combi = list(
    name = "covid_1283_combi",
    nice_name = "COVID 1283 within combination vaccine",
    settings_file = "covid_1283_rwe",
    waning = "none",
    reference_vaccine = "covid_current",
    price = 0
  )
)

price_covid_range <- c(15, 40)

settings_covid <- list(
  probabilities = "base_case",
  costs = "base_case",
  outcomes = "base_case",
  vaccine_coverage = "base_case",
  seasonality = "base_case",
  vaccines = vaccines_covid,
  hospitalization_narrow = "covid",
  hospitalization_broad = NA,
  hospitalization_reference = "cbs",
  hospitalization_narrow_exclude = NA,
  hospitalization_broad_exclude = NA
)

settings_flu <- list(
  probabilities = "base_case",
  costs = "base_case",
  outcomes = "base_case",
  vaccine_coverage = "base_case",
  seasonality = "base_case",
  vaccines = vaccines_flu,
  hospitalization_narrow = "influenza",
  hospitalization_broad = "cardiorespiratory",
  hospitalization_reference = "cbs",
  hospitalization_narrow_exclude = NA,
  hospitalization_broad_exclude = c("influenza", "covid")
)
settings <- list(
  min_age = 50,
  max_age = 98,
  included_strategies = c(
    "no_vaccine",
    "current",
    "combi_flu",
    "combi_covid"
  ),
  cohort_type = "closed",
  start_year = 2023,
  start_month = 10,
  hospitalization_year = 2023,
  n_years = 1,
  time_step = "annual",
  currency_year = 2026,
  discount_rate = list(
    health = 0.015,
    economic = 0.03
  ),
  productivity_method = "friction",
  indirect_medical = "exclude",
  include_mortality_nursing = TRUE,
  currency = "EUR",
  risk_stratification = TRUE,
  flu = settings_flu,
  covid = settings_covid
)

strategy_labels <- c(
  "no_vaccine" = "No vaccination",
  "current" = "Current practice",
  "combi_flu" = "Strategy 1 (GP)",
  "combi_covid" = "Strategy 2 (GGD)"
)

wtp_thresholds <- c(20000, 50000)
bivariate_inputs <- function(
  model_run,
  settings,
  intervention,
  combi_vaccine_key,
  perspective = "societal",
  discount = TRUE
) {
  ce_iter_df <- combi_analysis$extract_cost_effectiveness(
    model_run = model_run,
    n_iter = n_iter,
    settings = settings,
    reference_name = "current",
    intervention_name = intervention,
    perspective = perspective,
    discount = discount,
    summarise = FALSE
  ) |>
    purrr::pluck(1)

  n_combi <- model_run |>
    filter(
      strategy == intervention,
      vaccine_status == "vaccinated_flu_covid",
      covid_name == "covid_1283_combi"
    ) |>
    summarise(n = sum(population)) |>
    pull(n)

  n_covid_ref <- model_run |>
    filter(
      strategy == "current",
      covid_name == "covid_current",
      vaccine_status == "vaccinated_flu_covid"
    ) |>
    summarise(n = sum(population)) |>
    pull(n)

  list(
    ce_iter_df = ce_iter_df,
    n_combi = n_combi,
    n_covid_ref = n_covid_ref,
    price_combi_base = settings$flu$vaccines[[combi_vaccine_key]]$price,
    price_covid_base = settings$covid$vaccines$covid_current$price
  )
}

compute_bivariate <- function(
  model_run,
  settings,
  intervention,
  combi_vaccine_key,
  perspective = "societal",
  discount = TRUE,
  step = 2
) {
  inputs <- bivariate_inputs(
    model_run,
    settings,
    intervention,
    combi_vaccine_key,
    perspective,
    discount
  )

  base_grid <- tidyr::expand_grid(
    price_combi = seq(0, 150, by = step),
    price_covid = seq(0, 150, by = step)
  ) |>
    dplyr::mutate(
      cost_adj = inputs$n_combi *
        (price_combi - inputs$price_combi_base) -
        inputs$n_covid_ref *
          (price_covid - inputs$price_covid_base)
    )

  inc_costs <- inputs$ce_iter_df$incremental_costs
  inc_qalys <- inputs$ce_iter_df$incremental_qalys
  K <- length(inc_qalys)
  adj_vec <- base_grid$cost_adj

  wtp_results <- lapply(wtp_thresholds, function(wtp) {
    t_sorted <- sort.int(wtp * inc_qalys - inc_costs)
    count_ce <- length(t_sorted) - findInterval(adj_vec, t_sorted)

    tibble::tibble(
      price_combi = base_grid$price_combi,
      price_covid = base_grid$price_covid,
      wtp_label = paste0("WTP: \u20ac", scales::comma(wtp), "/QALY"),
      prob_ce = count_ce / K
    )
  })

  dplyr::bind_rows(wtp_results) |>
    dplyr::mutate(strategy = strategy_labels[intervention])
}

compute_ejp <- function(
  model_run,
  settings,
  intervention,
  combi_vaccine_key,
  price_covid,
  prob_ce = c(0.5, 0.95),
  perspective = "societal",
  discount = TRUE
) {
  inputs <- bivariate_inputs(
    model_run,
    settings,
    intervention,
    combi_vaccine_key,
    perspective,
    discount
  )
  inc_costs <- inputs$ce_iter_df$incremental_costs
  inc_qalys <- inputs$ce_iter_df$incremental_qalys

  tidyr::expand_grid(wtp = wtp_thresholds, prob = prob_ce) |>
    purrr::pmap_dfr(function(wtp, prob) {
      t_q <- stats::quantile(
        wtp * inc_qalys - inc_costs,
        1 - prob,
        names = FALSE
      )

      tibble::tibble(
        price_covid = price_covid,
        wtp_label = paste0("WTP: \u20ac", scales::comma(wtp), "/QALY"),
        prob_ce = prob,
        ejp_price_combi = inputs$price_combi_base +
          (t_q + inputs$n_covid_ref * (price_covid - inputs$price_covid_base)) /
            inputs$n_combi
      )
    }) |>
    dplyr::mutate(strategy = strategy_labels[intervention])
}

extract_scenario_outcomes <- function(
  model_run,
  settings,
  perspective = "societal",
  discount = TRUE,
  reference = "current",
  interventions = c("combi_flu", "combi_covid")
) {
  events_one <- function(mr) {
    d <- extraction$extract_events_draws(mr, n_iter)
    keep <- d$keys$event %in%
      c(
        "non-medically attended cases",
        "gp visit",
        "hospitalization (total)",
        "mortality (hospital)",
        "mortality (nursing homes)"
      )
    draws$mutate_keys(
      draws$filter_keys(d, keep),
      outcome = case_when(
        str_starts(event, "mortality") ~ "Mortality",
        event == "gp visit" ~ "GP visits",
        event == "hospitalization (total)" ~ "Hospitalizations",
        event == "non-medically attended cases" ~ "Non-medically attended cases"
      ),
      strategy = as.character(strategy)
    )
  }

  events <- draws$bind(
    events_one(rename(model_run, results = flu_results)),
    events_one(rename(model_run, results = covid_results))
  ) |>
    draws$sum_by(by = c("strategy", "outcome")) |>
    draws$as_long()

  prevented <- events |>
    filter(strategy %in% interventions) |>
    left_join(
      events |>
        filter(strategy == reference) |>
        select(outcome, iter, ref = value),
      by = c("outcome", "iter")
    ) |>
    mutate(value = ref - value) |>
    group_by(strategy, outcome) |>
    summarise(
      mean = mean(value),
      low = quantile(value, .025),
      high = quantile(value, .975),
      .groups = "drop"
    )

  costs_one <- function(mr) {
    d <- extraction$extract_costs_draws(mr, n_iter, settings)
    draws$filter_keys(d, d$keys$item != "vaccine")
  }

  costs <- draws$bind(
    costs_one(rename(model_run, results = flu_results)),
    costs_one(rename(model_run, results = covid_results))
  )

  if (discount) {
    start_date <- str_c(
      settings$start_year,
      "-",
      settings$start_month,
      "-01"
    )
    costs <- extraction$discount_draws(
      costs,
      ref_date = start_date,
      rate = settings$discount_rate$economic
    )
  }

  if (perspective == "societal") {
    costs <- draws$filter_keys(costs, costs$keys$perspective_soc == TRUE)
  } else if (perspective == "healthcare") {
    costs <- draws$filter_keys(costs, costs$keys$perspective_hc == TRUE)
  }

  costs_it <- costs |>
    draws$mutate_keys(strategy = as.character(strategy)) |>
    draws$sum_by(by = "strategy") |>
    draws$as_long()

  cost_reduction <- costs_it |>
    filter(strategy %in% interventions) |>
    left_join(
      costs_it |>
        filter(strategy == reference) |>
        select(iter, ref = value),
      by = "iter"
    ) |>
    mutate(value = ref - value) |>
    group_by(strategy) |>
    summarise(
      mean = mean(value),
      low = quantile(value, .025),
      high = quantile(value, .975),
      .groups = "drop"
    ) |>
    mutate(outcome = "Cost reduction vs current (excl. vaccine costs)")

  ce_iter <- combi_analysis$extract_cost_effectiveness(
    model_run = model_run,
    n_iter = n_iter,
    settings = settings,
    reference_name = reference,
    intervention_name = interventions,
    perspective = perspective,
    discount = discount,
    summarise = FALSE
  )

  if (length(interventions) == 1) {
    ce_iter <- purrr::pluck(ce_iter, 1) |>
      mutate(intervention = interventions)
  }

  qalys <- ce_iter |>
    group_by(strategy = intervention) |>
    summarise(
      mean = mean(incremental_qalys),
      low = quantile(incremental_qalys, .025),
      high = quantile(incremental_qalys, .975),
      .groups = "drop"
    ) |>
    mutate(outcome = "QALYs gained vs current")

  bind_rows(prevented, cost_reduction, qalys) |>
    mutate(strategy = as.character(strategy))
}

swap_vac_eff <- function(vac_dat, vac_col, target_names, source_name) {
  vac_dat <- ungroup(vac_dat)

  src_rows <- vac_dat |>
    filter(vac_name == source_name) |>
    select(year, month, all_of(vac_col))

  swapped <- vac_dat |>
    filter(vac_name %in% target_names) |>
    select(-all_of(vac_col)) |>
    left_join(src_rows, by = c("year", "month"))

  vac_dat |>
    filter(!vac_name %in% target_names) |>
    bind_rows(swapped)
}
le <- utilities$import_le() |>
  utilities$calculate_discounted_le(
    settings$discount_rate$health,
    n_years = settings$n_years
  ) |>
  filter(age >= settings$min_age)

productivity_import <- productivity$import_labour(
  minimum_age = settings$min_age,
  maximum_age = settings$max_age + settings$n_years - 1
)

indirect_medical <- paid$import(settings$currency_year) |>
  paid$prep_paid(
    le = le,
    min_age = settings$min_age,
    year = settings$start_year,
    d_rate = settings$discount_rate$economic,
    nursing_le = paid$nursing_le_for(settings, c("flu", "covid"))
  )

probabilities <- tibble::as_tibble(utils::read.csv(
  stringr::str_c(
    "II.Data/flu/probabilities/",
    settings$flu$probabilities,
    ".csv"
  ),
  fileEncoding = "latin1"
)) |>
  mutate(prob = nom / denom) |>
  filter(explanation != "", !(param %in% c("p_hosp_inc_all", "p_hosp_cfr")))

probs_hosp <- combi_analysis$load_hospitalizations(settings)

probs_hosp_flu <- probs_hosp |>
  filter(disease == "flu") |>
  select(
    explanation,
    agegroup,
    param,
    age_start,
    age_end,
    distribution,
    reference,
    prob,
    nom,
    denom
  )

probabilities <- bind_rows(probabilities, probs_hosp_flu)

outcomes <- tibble::as_tibble(utils::read.csv(
  stringr::str_c("II.Data/flu/outcomes/", settings$flu$outcomes, ".csv"),
  fileEncoding = "latin1"
))

costs_import <- tibble::as_tibble(utils::read.csv(
  stringr::str_c("II.Data/flu/costs/", settings$flu$costs, ".csv"),
  fileEncoding = "latin1"
)) |>
  rowwise() |>
  mutate(
    mean = currency_cbs$convert_cpi(
      mean,
      currency_year,
      settings$currency_year
    ),
    sd = currency_cbs$convert_cpi(sd, currency_year, settings$currency_year),
    currency_year = settings$currency_year
  ) |>
  ungroup()

hospital_travel_costs <- (reference_prices$get_value(
  "Gemiddelde afstand van huishouden tot ziekenhuis (excl. buitenpolikliniek)"
) *
  reference_prices$get_value(
    "Auto, kosten per kilometer",
    currency_year_out = settings$currency_year
  ) +
  reference_prices$get_value(
    "Auto, parkeerkosten per bezoek",
    currency_year_out = settings$currency_year
  )) *
  .7 +
  reference_prices$get_value(
    "Ambulancerit, spoedvervoer",
    currency_year_out = settings$currency_year
  ) *
    .3

ref_prices <- tibble(
  cost_category = c(
    "gp",
    "ed",
    "hospitalization and ed",
    "productivity",
    "productivity"
  ),
  cost_item = c(
    "gp visit",
    "emergency department visit",
    "patient transport to hospital by car",
    "productivity per hour (paid jobs)",
    "productivity per hour (informal work)"
  ),
  start_age = 0,
  end_age = 100,
  mean = c(
    reference_prices$get_value(
      "Huisarts, consult gemiddeld (ook geldend voor telefonisch en e-mail consult)",
      currency_year_out = settings$currency_year
    ),
    reference_prices$get_value(
      "Spoedeisende hulp",
      currency_year_out = settings$currency_year
    ),
    hospital_travel_costs,
    reference_prices$get_value(
      "Productiviteitskosten per uur per betaald werkende",
      currency_year_out = settings$currency_year
    ),
    reference_prices$get_value(
      "Vervangingskosten per uur",
      currency_year_out = settings$currency_year
    )
  ),
  sd = NA,
  distribution = "none",
  currency_year = settings$currency_year,
  perspective_hc = c(TRUE, TRUE, FALSE, FALSE, FALSE),
  perspective_soc = TRUE,
  reference = "Dutch costing manual 2024"
)

costs <- bind_rows(costs_import, ref_prices)

seasonality_import <- tibble::as_tibble(utils::read.csv(
  stringr::str_c("II.Data/flu/seasonality/", settings$flu$seasonality, ".csv"),
  fileEncoding = "latin1"
)) |>
  mutate(
    month = lubridate::month(
      lubridate::ymd(paste0("2024-", month, "-01")),
      label = FALSE
    )
  )

flu_dat <- list(
  probs = probabilities,
  costs = costs,
  outcomes = outcomes,
  le = le,
  qol = utilities$import_qol("nl"),
  seasonality = seasonality_import,
  labour = productivity_import,
  indirect_medical = indirect_medical
)

ve_draws_combi <- vaccine$draw_ve(
  c(
    vaccine$ve_draw_files(list(settings$flu$vaccines, settings$covid$vaccines)),
    "flu_sd_vdp"
  ),
  probabilistic = probabilistic,
  iter = n_iter
)

flu_vac_dat <- flu_dectree$prep_data_vac(
  flu_dat,
  disease = "flu",
  settings = settings,
  probabilistic = probabilistic,
  iter = n_iter,
  ve_draws = ve_draws_combi
)

probabilities <- tibble::as_tibble(utils::read.csv(
  stringr::str_c(
    "II.Data/covid/probabilities/",
    settings$covid$probabilities,
    ".csv"
  ),
  fileEncoding = "latin1"
)) |>
  mutate(
    prob = nom / denom,
    param = if_else(param == "p_hosp_inc_all", "p_hosp_inc_narrow", param)
  ) |>
  filter(explanation != "", !(param %in% c("p_hosp_cfr")))

probs_hosp_covid <- probs_hosp |>
  filter(disease == "covid") |>
  select(
    explanation,
    agegroup,
    param,
    age_start,
    age_end,
    distribution,
    reference,
    prob,
    nom,
    denom
  ) |>
  filter(param != "p_hosp_inc_narrow")

probabilities <- bind_rows(probabilities, probs_hosp_covid)

outcomes <- tibble::as_tibble(utils::read.csv(
  stringr::str_c("II.Data/covid/outcomes/", settings$covid$outcomes, ".csv"),
  fileEncoding = "latin1"
))

costs_import <- tibble::as_tibble(utils::read.csv(
  stringr::str_c("II.Data/covid/costs/", settings$covid$costs, ".csv"),
  fileEncoding = "latin1"
)) |>
  rowwise() |>
  mutate(
    mean = currency_cbs$convert_cpi(
      mean,
      currency_year,
      settings$currency_year
    ),
    sd = currency_cbs$convert_cpi(sd, currency_year, settings$currency_year),
    currency_year = settings$currency_year
  ) |>
  ungroup()

costs <- bind_rows(costs_import, ref_prices)

seasonality_import <- tibble::as_tibble(utils::read.csv(
  stringr::str_c(
    "II.Data/covid/seasonality/",
    settings$covid$seasonality,
    ".csv"
  ),
  fileEncoding = "latin1"
)) |>
  mutate(
    month = lubridate::month(
      lubridate::ymd(paste0("2024-", month, "-01")),
      label = FALSE
    )
  )

covid_dat <- list(
  probs = probabilities,
  costs = costs,
  outcomes = outcomes,
  le = le,
  qol = utilities$import_qol("nl"),
  seasonality = seasonality_import,
  labour = productivity_import,
  indirect_medical = indirect_medical
)

covid_vac_dat <- covid_dectree$prep_data_vac(
  covid_dat,
  disease = "covid",
  settings = settings,
  probabilistic = probabilistic,
  iter = n_iter,
  ve_draws = ve_draws_combi
)

demographic_interval <- "year"

pop_start <- demographics$initialize_population(
  settings,
  time_interval = "year"
) |>
  demographics$add_nursinghomes() |>
  demographics$add_highrisk(settings)

pop_novac <- combi_analysis$add_combo(
  pop_start,
  "no_vaccine",
  vaccine_name_flu = "no_vaccine",
  vaccine_name_covid = "no_vaccine",
  coverage_flu = "0pct",
  coverage_covid = "0pct",
  settings = settings
)

pop_current <- combi_analysis$add_combo(
  pop_start,
  "current",
  vaccine_name_flu = "flu_sd",
  vaccine_name_covid = "covid_current",
  coverage_flu = "flu",
  coverage_covid = "covid",
  settings = settings
)

pop_combi_flu <- combi_analysis$add_combo(
  pop_start,
  "combi_flu",
  vaccine_name_flu = "flu_mrna_combi",
  vaccine_name_covid = "covid_1283_combi",
  coverage_flu = "flu",
  coverage_covid = "flu",
  settings = settings
)

cov_flu <- vaccine$read_coverage_ages("flu", settings)
cov_covid <- vaccine$read_coverage_ages("covid", settings)
cov_covid_hr <- vaccine$read_coverage_ages("covid_hr", settings)

pop_combi_covid <- combi_pipeline$build_combi_population(
  pop_start,
  "combi_covid",
  flu_name_combi = "flu_mrna_combi_ggd",
  cov_flu = cov_flu,
  cov_combi = cov_covid
)

population <- demographics$finalize_population(
  bind_rows(
    pop_novac,
    pop_current,
    pop_combi_flu,
    pop_combi_covid
  ),
  settings
)

stopifnot(isTRUE(all.equal(
  arrange(combi_pipeline$restrict_eligibility(cov_covid), age, risk_group),
  arrange(cov_covid_hr, age, risk_group)
)))

cov_flu_hr <- combi_pipeline$restrict_eligibility(cov_flu)

pop_current_hr <- combi_analysis$add_combo(
  pop_start,
  "current",
  vaccine_name_flu = "flu_sd",
  vaccine_name_covid = "covid_current",
  coverage_flu = "flu",
  coverage_covid = "covid_hr",
  settings = settings
)

pop_combi_flu_hr <- combi_pipeline$build_combi_population(
  pop_start,
  "combi_flu",
  flu_name_combi = "flu_mrna_combi",
  cov_flu = cov_flu,
  cov_combi = cov_flu_hr
)

pop_combi_covid_hr <- combi_pipeline$build_combi_population(
  pop_start,
  "combi_covid",
  flu_name_combi = "flu_mrna_combi_ggd",
  cov_flu = cov_flu,
  cov_combi = cov_covid_hr
)

population_hr_flu <- demographics$finalize_population(
  bind_rows(pop_novac, pop_current_hr, pop_combi_flu_hr),
  settings
)

population_hr_covid <- demographics$finalize_population(
  bind_rows(pop_novac, pop_current_hr, pop_combi_covid_hr),
  settings
)

combi_runmodel <- combi_pipeline$run_combi_model(
  flu_dat,
  covid_dat,
  settings,
  flu_vac_dat,
  covid_vac_dat,
  population = population,
  n_iter = n_iter,
  n_cores = n_cores,
  probabilistic = probabilistic,
  iter = iter
)

combi_vaccine_keys <- c(
  combi_flu = "flu_mrna_combi",
  combi_covid = "flu_mrna_combi_ggd"
)

bivariate_grid <- bind_rows(
  compute_bivariate(combi_runmodel, settings, "combi_flu", "flu_mrna_combi"),
  compute_bivariate(
    combi_runmodel,
    settings,
    "combi_covid",
    "flu_mrna_combi_ggd"
  )
) |>
  mutate(
    strategy = factor(
      strategy,
      levels = strategy_labels[c("combi_flu", "combi_covid")]
    ),
    wtp_label = factor(
      wtp_label,
      levels = paste0("WTP: \u20AC", scales::comma(wtp_thresholds), "/QALY")
    )
  )

ejp_price_covid_seq <- seq(price_covid_range[1], price_covid_range[2], by = 5)
ejp_table <- bind_rows(
  compute_ejp(
    combi_runmodel,
    settings,
    "combi_flu",
    "flu_mrna_combi",
    ejp_price_covid_seq
  ),
  compute_ejp(
    combi_runmodel,
    settings,
    "combi_covid",
    "flu_mrna_combi_ggd",
    ejp_price_covid_seq
  )
) |>
  mutate(
    strategy = factor(
      strategy,
      levels = strategy_labels[c("combi_flu", "combi_covid")]
    ),
    wtp_label = factor(
      wtp_label,
      levels = paste0("WTP: \u20AC", scales::comma(wtp_thresholds), "/QALY")
    )
  )

settings_dsa <- settings
settings_dsa$flu$vaccines <- purrr::modify(
  settings_dsa$flu$vaccines,
  function(v) {
    v$price <- 0
    v
  }
)
settings_dsa$covid$vaccines <- purrr::modify(
  settings_dsa$covid$vaccines,
  function(v) {
    v$price <- 0
    v
  }
)

dsa_strategies <- function(combi_strategy) c("current", combi_strategy)

prepped_dsa_shared <- dsa$prep_dsa(
  combi_pipeline$dsa_model(),
  data = list(flu = flu_dat, covid = covid_dat),
  population = filter(population, strategy %in% dsa_strategies("combi_flu")),
  settings = settings_dsa,
  variation = "CrI",
  iter_cri = 2500
)

run_dsa_arm <- function(combi_strategy) {
  population_dsa <- population |>
    filter(strategy %in% dsa_strategies(combi_strategy))

  prepped_dsa_shared |>
    mutate(population = list(population_dsa)) |>
    dsa$run_dsa(
      combi_pipeline$dsa_model(),
      data = list(flu = flu_dat, covid = covid_dat),
      settings = settings_dsa,
      reference_name = "current",
      intervention_name = combi_strategy,
      n_cores = n_cores
    ) |>
    mutate(comparison = combi_strategy)
}

dsa_run_flu <- run_dsa_arm("combi_flu")
dsa_run_covid <- run_dsa_arm("combi_covid")
dsa_run <- bind_rows(dsa_run_flu, dsa_run_covid)

settings_disc3 <- settings
settings_disc3$discount_rate <- list(health = 0.03, economic = 0.03)

settings_disc0 <- settings
settings_disc0$discount_rate <- list(health = 0, economic = 0)

settings_paid <- settings
settings_paid$indirect_medical <- "negative"

settings_nonurs <- settings
settings_nonurs$include_mortality_nursing <- FALSE

flu_dat_narrow <- flu_dat
flu_dat_narrow$probs <- flu_dat$probs |>
  mutate(
    nom = if_else(
      param %in% c("p_hosp_inc_broad", "p_hosp_cfr_broad"),
      0,
      nom
    ),
    prob = nom / denom,
    distribution = if_else(
      param %in% c("p_hosp_inc_broad", "p_hosp_cfr_broad"),
      "none",
      distribution
    )
  )

flu_vac_dat_sd <- swap_vac_eff(
  flu_vac_dat,
  "flu_vac",
  target_names = c("flu_mrna_combi", "flu_mrna_combi_ggd"),
  source_name = "flu_sd"
)
covid_vac_dat_current <- swap_vac_eff(
  covid_vac_dat,
  "covid_vac",
  target_names = "covid_1283_combi",
  source_name = "covid_current"
)

settings_vdp_build <- settings
settings_vdp_build$flu$vaccines$flu_sd$settings_file <- "flu_sd_vdp"
flu_vac_dat_vdp <- flu_dectree$prep_data_vac(
  flu_dat,
  disease = "flu",
  settings = settings_vdp_build,
  probabilistic = probabilistic,
  iter = n_iter,
  ve_draws = ve_draws_combi
)

scenario_specs <- list(
  list(
    label = "Base case",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = TRUE
  ),
  list(
    label = "1a. Assume no additional vaccine effectiveness on cardiorespiratory hospitalizations",
    flu_dat = flu_dat_narrow,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "1b. Remove nursing home mortality",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings_nonurs,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    key = "1c_strategy1",
    label = "1c. Restrict eligibility to 70+ and high-risk 50+",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    population = population_hr_flu,
    interventions = "combi_flu",
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    key = "1c_strategy2",
    label = "1c. Restrict eligibility to 70+ and high-risk 50+",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    population = population_hr_covid,
    interventions = "combi_covid",
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "1d. Assume effectiveness of SD-IIV on cardiorespiratory hospitalizations",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings_vdp_build,
    flu_vac_dat = flu_vac_dat_vdp,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "2a. Effectiveness of the COVID-19 component (mRNA-1283) set equal to BNT162b2 (current)",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat_current,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "2b. Effectiveness of the influenza component (mRNA-1010) set equal to SD-IIV (current)",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat_sd,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "2c. Effectiveness of the COVID-19 component (mRNA-1283) set equal to BNT162b2 (current), and the influenza component (mRNA-1010) equal to SD-IIV (current)",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat_sd,
    covid_vac_dat = covid_vac_dat_current,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "3a. Assume an equal discount rate of 0%",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings_disc0,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "3b. Assume an equal discount rate of 3%",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings_disc3,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "3c. Include indirect medical costs",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings_paid,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "societal",
    reuse_base = FALSE
  ),
  list(
    label = "3d. Assume a healthcare perspective",
    flu_dat = flu_dat,
    covid_dat = covid_dat,
    settings_run = settings,
    flu_vac_dat = flu_vac_dat,
    covid_vac_dat = covid_vac_dat,
    perspective = "healthcare",
    reuse_base = TRUE
  )
)

scenario_defaults <- list(
  population = population,
  interventions = c("combi_flu", "combi_covid")
)
scenario_specs <- lapply(scenario_specs, function(sc) {
  sc <- c(sc, scenario_defaults[setdiff(names(scenario_defaults), names(sc))])
  if (is.null(sc$key)) {
    sc$key <- sc$label
  }
  sc
})

scenario_outcomes_list <- list()
scenario_bivariate_list <- list()

for (sc in scenario_specs) {
  print(sc$key)
  mr <- if (sc$reuse_base) {
    combi_runmodel
  } else {
    print("model run")
    combi_pipeline$run_combi_model(
      sc$flu_dat,
      sc$covid_dat,
      sc$settings_run,
      sc$flu_vac_dat,
      sc$covid_vac_dat,
      population = sc$population,
      n_iter = n_iter,
      n_cores = n_cores,
      probabilistic = probabilistic,
      iter = iter
    )
  }

  print("extract results")

  scenario_outcomes_list[[sc$key]] <- extract_scenario_outcomes(
    model_run = mr,
    settings = sc$settings_run,
    perspective = sc$perspective,
    discount = TRUE,
    interventions = sc$interventions
  ) |>
    mutate(scenario = sc$label)

  print("create bivariate")

  scenario_bivariate_list[[sc$key]] <- purrr::map_dfr(
    sc$interventions,
    function(intervention) {
      compute_bivariate(
        mr,
        sc$settings_run,
        intervention,
        combi_vaccine_keys[[intervention]],
        perspective = sc$perspective,
        discount = TRUE,
        step = 1
      )
    }
  ) |>
    mutate(scenario = sc$label)

  if (!sc$reuse_base) {
    rm(mr)
    gc(verbose = FALSE)
  }
}

scenario_table_long <- bind_rows(scenario_outcomes_list)
scenario_bivariate_grid <- bind_rows(scenario_bivariate_list)

run_date <- format(Sys.Date())
rds_path <- function(name) {
  f <- file.path(rds_dir, paste0(name, "_", run_date, ".rds"))
  if (file.exists(f)) {
    warning(
      "overwriting ",
      basename(f),
      ": an earlier run exists for ",
      run_date,
      ". Saved results are named by date only, so the earlier run cannot be recovered and ",
      "the analysis script cannot tell the two runs apart.",
      call. = FALSE
    )
  }
  f
}

psa_draws <- function(extract_fn) {
  draws$bind(
    draws$mutate_keys(
      extract_fn(rename(combi_runmodel, results = flu_results)),
      disease = "Influenza"
    ),
    draws$mutate_keys(
      extract_fn(rename(combi_runmodel, results = covid_results)),
      disease = "COVID-19"
    )
  )
}

events_draws <- psa_draws(function(mr) {
  extraction$extract_events_draws(mr, n_iter)
})
costs_draws <- psa_draws(function(mr) {
  extraction$extract_costs_draws(mr, n_iter, settings)
})
health_draws <- psa_draws(function(mr) {
  extraction$extract_health_draws(mr, n_iter)
})

saveRDS(events_draws, rds_path("events_draws"))
saveRDS(costs_draws, rds_path("costs_draws"))
saveRDS(health_draws, rds_path("health_draws"))

ce_icer <- combi_analysis$extract_cost_effectiveness(
  model_run = combi_runmodel,
  n_iter = n_iter,
  settings = settings,
  reference_name = "current",
  intervention_name = c("combi_flu", "combi_covid"),
  perspective = "societal",
  discount = TRUE,
  summarise = TRUE
)

ce_ceac <- combi_analysis$extract_cost_effectiveness(
  model_run = combi_runmodel,
  n_iter = n_iter,
  settings = settings,
  reference_name = "no_vaccine",
  intervention_name = c("current", "combi_flu", "combi_covid"),
  perspective = "societal",
  discount = TRUE,
  summarise = FALSE
)

scenario_levels <- unique(vapply(scenario_specs, `[[`, character(1), "label"))

context <- list(
  settings = settings,
  vaccines_flu = vaccines_flu,
  vaccines_covid = vaccines_covid,
  price_covid_range = price_covid_range,
  strategy_labels = strategy_labels,
  wtp_thresholds = wtp_thresholds,
  n_iter = n_iter,
  flu_dat = flu_dat,
  covid_dat = covid_dat,
  flu_vac_dat = flu_vac_dat,
  covid_vac_dat = covid_vac_dat,
  population = population,
  productivity_import = productivity_import,
  ref_prices = ref_prices,
  scenario_levels = scenario_levels,
  seed = 1991,
  probabilistic = probabilistic,
  git_sha = local({
    out <- tryCatch(
      suppressWarnings(system2(
        "git",
        c("rev-parse", "HEAD"),
        stdout = TRUE,
        stderr = FALSE
      )),
      error = function(e) character(0)
    )
    if (length(out) == 1L) out else NA_character_
  }),
  git_dirty = local({
    out <- tryCatch(
      suppressWarnings(
        system2(
          "git",
          c("status", "--porcelain"),
          stdout = TRUE,
          stderr = FALSE
        )
      ),
      error = function(e) NULL
    )
    if (is.null(out)) NA else length(out) > 0L
  }),
  r_version = R.version.string,
  renv_lock_md5 = local({
    out <- tryCatch(unname(tools::md5sum("renv.lock")), error = function(e) {
      NA_character_
    })
    if (length(out) == 1L && !is.na(out)) out else NA_character_
  }),
  run_finished_at = format(Sys.time(), tz = "UTC", usetz = TRUE)
)

saveRDS(ce_icer, rds_path("ce_icer"))
saveRDS(ce_ceac, rds_path("ce_ceac"))
saveRDS(bivariate_grid, rds_path("bivariate_grid"))
saveRDS(ejp_table, rds_path("ejp_table"))
saveRDS(dsa_run, rds_path("dsa_run"))
saveRDS(scenario_table_long, rds_path("scenario_table_long"))
saveRDS(scenario_bivariate_grid, rds_path("scenario_bivariate_grid"))
saveRDS(context, rds_path("context"))

message("Saved combi_manuscript run outputs for ", run_date)
