box::use(dplyr[...])
box::use(IV.Functions / discounting)
box::use(IV.Functions / draws)
box::use(IV.Functions / vaccine)
box::use(IV.Functions / extraction)
box::use(IV.Functions / flu_dectree)
box::use(IV.Functions / covid_dectree)
box::use(IV.Functions / dectree_twostream)

#' Add combination of vaccines
#'
#' @param population population created with demographics$initialize_population()
#' @param strategy_name name of the current strategy
#' @param vaccine_name_flu name of the flu vaccine
#' @param vaccine_name_covid name of the covid vaccine
#' @param coverage_flu coverage scenario flu, 0 if vaccine_name == "no_vaccine"
#' @param coverage_covid coverage scenario covid, 0 if vaccine_name == "no_vaccine"
#' @param settings settings list
#' @return the population in long format with `strategy`, `flu_name`, `covid_name` and a
#'   `vaccine_status` column ("vaccinated_flu_covid"/"vaccinated_flu"/"unvaccinated"),
#'   with `population` split by the combined coverage
#' @export
add_combo <- function(
  population,
  strategy_name,
  vaccine_name_flu,
  vaccine_name_covid,
  coverage_flu,
  coverage_covid,
  settings
) {
  data_coverage_flu <- vaccine$read_coverage(coverage_flu) |>
    mutate(name = "flu")

  data_coverage_covid <- vaccine$read_coverage(coverage_covid) |>
    mutate(name = "covid")

  data_coverage <- bind_rows(data_coverage_flu, data_coverage_covid) |>
    vaccine$expand_coverage_ages(settings) |>
    rename(vaccinated = coverage) |>
    select(name, age, risk_group, vaccinated) |>
    tidyr::pivot_wider(
      names_from = "name",
      values_from = c("vaccinated")
    ) |>
    mutate(
      vaccinated_flu_covid = covid,
      vaccinated_flu = flu - covid,
      unvaccinated = 1 - vaccinated_flu_covid - vaccinated_flu
    ) |>
    select(-flu, -covid)

  pop_out <- population |>
    left_join(data_coverage, by = c("age", "risk_group")) |>
    mutate(
      vaccinated_flu_covid = population * vaccinated_flu_covid,
      vaccinated_flu = population * vaccinated_flu,
      unvaccinated = population * unvaccinated,
      strategy = strategy_name,
      flu_name = vaccine_name_flu,
      covid_name = vaccine_name_covid
    ) |>
    select(
      strategy,
      flu_name,
      covid_name,
      year,
      month,
      age,
      risk_group,
      vaccinated_flu_covid,
      vaccinated_flu,
      unvaccinated,
      prop_nursing
    ) |>
    tidyr::pivot_longer(
      c("vaccinated_flu_covid", "vaccinated_flu", "unvaccinated"),
      names_to = "vaccine_status",
      values_to = "population"
    )

  return(pop_out)
}

#' Apply vaccination strategy costs (flu + covid combined)
#'
#' @param flu_costs prepped flu costs tibble (already has one "administration costs" row at
#'   the GP rate, and no "vaccine" row yet)
#' @param covid_costs prepped COVID costs tibble (already has one "administration costs" row
#'   at the GGD rate, and no "vaccine" row yet)
#' @param flu_name name of the flu vaccine for this row (or "no_vaccine")
#' @param covid_name name of the covid vaccine for this row (or "no_vaccine")
#' @param vaccine_status "unvaccinated", "vaccinated_flu", or "vaccinated_flu_covid"
#' @param strategy strategy name for this row
#' @param settings settings list
#' @return a list with elements `flu` and `covid`
#' @export
apply_strategy_costs <- function(
  flu_costs,
  covid_costs,
  flu_name,
  covid_name,
  vaccine_status,
  strategy,
  settings
) {
  combi_channel <- c(combi_flu = "flu", combi_covid = "covid")

  price_or_zero <- function(disease, name) {
    if (name == "no_vaccine") {
      return(0)
    }
    price <- settings[[disease]]$vaccines[[name]]$price
    if (is.null(price)) {
      stop(stringr::str_c(
        "apply_strategy_costs(): vaccine '",
        name,
        "' is not defined in ",
        "settings$",
        disease,
        "$vaccines. Add it to the ",
        "vaccines_",
        disease,
        " list in the calling script (see ",
        "vaccines_flu/vaccines_covid in combi_manuscript_run.R), or check the vaccine name for ",
        "a typo."
      ))
    }
    price
  }

  if (vaccine_status == "unvaccinated") {
    flu_price <- 0
    covid_price <- 0
    zero_flu_admin <- TRUE
    zero_covid_admin <- TRUE
  } else if (vaccine_status == "vaccinated_flu") {
    flu_price <- price_or_zero("flu", flu_name)
    covid_price <- 0
    zero_flu_admin <- FALSE
    zero_covid_admin <- TRUE
  } else if (vaccine_status == "vaccinated_flu_covid") {
    flu_price <- price_or_zero("flu", flu_name)
    covid_price <- price_or_zero("covid", covid_name)

    if (strategy %in% names(combi_channel)) {
      channel <- combi_channel[[as.character(strategy)]]
      zero_flu_admin <- (channel != "flu")
      zero_covid_admin <- (channel != "covid")
    } else {
      zero_flu_admin <- FALSE
      zero_covid_admin <- FALSE
    }
  } else {
    stop(stringr::str_c(
      "apply_strategy_costs(): unrecognised vaccine_status '",
      vaccine_status,
      "'."
    ))
  }

  list(
    flu = vaccine$add_vaccine_costs(flu_costs, flu_price, !zero_flu_admin),
    covid = vaccine$add_vaccine_costs(
      covid_costs,
      covid_price,
      !zero_covid_admin
    )
  )
}

#' Run one cohort cell end to end, for both diseases
#'
#' @param month,year,age,risk_group cohort cell keys
#' @param vaccine_status,strategy vaccination arm and strategy name
#' @param prop_nursing proportion of the cell in a nursing home
#' @param population cell size (a count, not the population tibble)
#' @param flu_name,covid_name vaccine names for this arm, used to look prices up
#' @param flu_probs,covid_probs prepped probabilities for this age
#' @param flu_costs,covid_costs prepped costs for this age, BEFORE strategy costing
#' @param flu_vac,covid_vac per-vaccine effectiveness schedules
#' @param flu_ae,covid_ae per-vaccine adverse-event probabilities
#' @param flu_dat,covid_dat raw model data (from load_data())
#' @param flu_prep,covid_prep the full prepped-data objects
#' @param probabilistic TRUE/FALSE
#' @param iter number of iterations
#' @param settings settings
#' @return a list with `flu` and `covid`, each the `calc_results()` tibble for this cell
#' @export
run_cohort_cell <- function(
  month,
  year,
  age,
  risk_group,
  vaccine_status,
  strategy,
  prop_nursing,
  population,
  flu_name,
  covid_name,
  flu_probs,
  flu_costs,
  flu_vac,
  flu_ae,
  covid_probs,
  covid_costs,
  covid_vac,
  covid_ae,
  flu_dat,
  covid_dat,
  flu_prep,
  covid_prep,
  probabilistic,
  iter,
  settings
) {
  vac_costs <- apply_strategy_costs(
    flu_costs,
    covid_costs,
    flu_name,
    covid_name,
    vaccine_status,
    strategy,
    settings
  )

  list(
    flu = dectree_twostream$run_cell(
      spec = flu_dectree$spec(),
      month = month,
      year = year,
      age = age,
      risk_group = risk_group,
      vaccine_status = vaccine_status,
      population = population,
      prop_nursing = prop_nursing,
      probs = flu_probs,
      costs = vac_costs$flu,
      vac = flu_vac,
      ae = flu_ae,
      dat = flu_dat,
      prep = flu_prep,
      probabilistic = probabilistic,
      iter = iter,
      settings = settings
    ),
    covid = dectree_twostream$run_cell(
      spec = covid_dectree$spec(),
      month = month,
      year = year,
      age = age,
      risk_group = risk_group,
      vaccine_status = vaccine_status,
      population = population,
      prop_nursing = prop_nursing,
      probs = covid_probs,
      costs = vac_costs$covid,
      vac = covid_vac,
      ae = covid_ae,
      dat = covid_dat,
      prep = covid_prep,
      probabilistic = probabilistic,
      iter = iter,
      settings = settings
    )
  )
}

#' Extract cost-effectiveness results
#'
#' @param model_run output of the model run
#' @param n_iter number of iterations
#' @param settings settings list
#' @param reference_name name of the reference strategy
#' @param intervention_name name of the intervention
#' @param perspective "healthcare" or "societal"
#' @param discount TRUE or FALSE, whether to discount the results
#' @param summarise TRUE or FALSE, whether to summarise the results; if TRUE the output is not per iteration
#' @return incremental cost-effectiveness results comparing each intervention with the
#'   reference: costs and QALYs of reference and intervention, and the incremental values, per
#'   iteration, plus the ICER when summarise = TRUE. Returns a list of tibbles for a single
#'   intervention, or one tibble when several interventions are supplied
#' @export
extract_cost_effectiveness <- function(
  model_run,
  n_iter,
  settings,
  reference_name = "no_vaccine",
  intervention_name,
  perspective = "societal",
  discount = TRUE,
  summarise = FALSE
) {
  res <- extraction$extract_cost_effectiveness(
    model_run,
    n_iter,
    settings,
    reference_name = reference_name,
    intervention_name = intervention_name,
    perspective = perspective,
    discount = discount,
    summarise = summarise,
    results_col = c(Influenza = "flu_results", `COVID-19` = "covid_results")
  )

  if (length(intervention_name) == 1) list(res) else res
}

#' Load hospitalization data
#'
#' @param settings settings list (uses hospitalization_year, min_age and the flu/covid
#'   hospitalization definition fields). Loads `"flu"` and `"covid"` when they are in
#'   `names(settings)`; stops when neither is.
#' @return long tibble of hospitalization admission and case-fatality probabilities by
#'   disease, definition and age group (columns: disease, explanation, agegroup, category,
#'   param, age_start, age_end, nom, denom, distribution, reference, prob)
#' @export
load_hospitalizations <- function(settings) {
  diseases <- intersect(c("flu", "covid"), names(settings))
  if (length(diseases) == 0L) {
    stop(
      "combi_analysis$load_hospitalizations(): `settings` has neither `$flu` nor ",
      "`$covid`, so there is no hospitalization data to load."
    )
  }
  bind_rows(purrr::map(diseases, function(d) {
    dectree_twostream$load_hospitalizations(settings, d)
  }))
}

#' Create cost-effectiveness acceptability curve (CEAC)
#'
#' @param output output of extract_cost_effectiveness(), with summarise = FALSE
#' @param wtp_seq sequence of willingness-to-pay values for the CEAC
#' @param colors vector of line colours, one per strategy
#' @return a ggplot object with the probability that each strategy is cost-effective across
#'   the willingness-to-pay range
#' @export
create_ceac <- function(
  output,
  wtp_seq = seq(0, 100000, by = 1000),
  colors = c(
    "#0091d3",
    "#82bb25",
    "#ed1262",
    "#01775f",
    "#94372f",
    "#005c87",
    "#4d6e16",
    "#99003a"
  )
) {
  colors <- unname(colors)
  nmb <- output |>
    select(
      intervention,
      iter,
      qalys = incremental_qalys,
      costs = incremental_costs
    ) |>
    mutate(
      data = purrr::pmap(
        list(costs, qalys),
        ~ tibble(wtp = wtp_seq) |> mutate(nmb = (..2 * wtp) - ..1),
        wtp_seq = wtp_seq
      )
    ) |>
    tidyr::unnest(data)

  reference_label <- "reference"
  nmb <- bind_rows(
    nmb,
    nmb |>
      distinct(iter, wtp) |>
      mutate(intervention = reference_label, qalys = 0, costs = 0, nmb = 0)
  )

  ceac_data_max <- nmb |>
    group_by(iter, wtp) |>
    summarise(max_nmb = max(nmb), .groups = "drop")

  iterations <- dplyr::n_distinct(nmb$iter)

  ceac_data <- nmb |>
    left_join(ceac_data_max, by = c("wtp", "iter")) |>
    group_by(iter, wtp) |>
    mutate(option_ce = if_else(nmb == max_nmb, 1 / sum(nmb == max_nmb), 0)) |>
    ungroup() |>
    group_by(intervention, wtp) |>
    summarise(prob = (sum(option_ce) / iterations), .groups = "drop") |>
    mutate(
      strategy = if_else(
        intervention == reference_label,
        "Current strategy",
        intervention
      )
    )

  ceac_data |>
    ggplot2::ggplot(ggplot2::aes(
      x = wtp,
      y = prob,
      color = strategy
    )) +
    ggplot2::geom_line() +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::scale_y_continuous(
      name = "Probability strategy is cost effective",
      limits = c(0, 1),
      labels = scales::label_percent()
    ) +
    ggplot2::scale_x_continuous(
      name = "Willingness to pay",
      labels = scales::label_currency(prefix = "€")
    ) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.major = ggplot2::element_line(color = "grey85"),
      panel.grid.minor = ggplot2::element_line(color = "grey92")
    )
}
