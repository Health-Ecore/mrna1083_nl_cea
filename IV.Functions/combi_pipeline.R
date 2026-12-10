box::use(dplyr[...])
box::use(purrr[...])
box::use(future[...])
box::use(furrr[...])

box::use(IV.Functions / prep)
box::use(IV.Functions / flu_dectree)
box::use(IV.Functions / covid_dectree)
box::use(IV.Functions / combi_analysis)
box::use(IV.Functions / parallel_helper)
box::use(IV.Functions / dsa_contract)

.novaccination_reference <- c(flu = "flu_sd", covid = "covid_current")

#' Run the combination-vaccine model on already-prepped data
#'
#' @param flu_dat,covid_dat the per-disease data lists
#' @param settings the nested settings list, carrying `$flu` and `$covid`
#' @param flu_prep,covid_prep `prep$prep_data()` results (or stacks of them)
#' @param flu_vac_dat,covid_vac_dat prepped vaccine-effectiveness data (or stacks of them)
#' @param population the cohort to run, one row per (strategy, status, age, risk group)
#' @param probabilistic TRUE/FALSE, passed to the tree workers. **No default**
#' @param iter per-iteration cell width for the tree workers
#' @return `population` with `flu_results` / `covid_results` list-columns, one row per
#'   cohort cell
#' @export
run_combi_prepped <- function(
  flu_dat,
  covid_dat,
  settings,
  flu_prep,
  covid_prep,
  flu_vac_dat,
  covid_vac_dat,
  population,
  probabilistic,
  iter
) {
  furrr_opts <- furrr_options(
    globals = FALSE,
    packages = NULL,
    seed = FALSE
  )

  flu_prep <- flu_dectree$estimate_novaccination(
    reference_strategy = .novaccination_reference[["flu"]],
    prepped_data = flu_prep,
    vac_dat = flu_vac_dat,
    coverage_data = "flu",
    settings = settings
  )

  covid_prep <- covid_dectree$estimate_novaccination(
    reference_strategy = .novaccination_reference[["covid"]],
    prepped_data = covid_prep,
    vac_dat = covid_vac_dat,
    coverage_data = "covid",
    settings = settings
  )

  combi_runmodel <- population |>
    left_join(
      select(flu_prep, age, flu_probs = probs, flu_costs = costs),
      by = "age"
    ) |>
    left_join(
      flu_vac_dat,
      by = c("year", "month", flu_name = "vac_name")
    ) |>
    left_join(
      select(covid_prep, age, covid_probs = probs, covid_costs = costs),
      by = "age"
    ) |>
    left_join(
      covid_vac_dat,
      by = c("year", "month", covid_name = "vac_name")
    ) |>
    mutate(
      cell = future_pmap(
        list(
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
          covid_ae
        ),
        parallel_helper$load_function("combi_analysis", "run_cohort_cell"),
        flu_dat = flu_dat,
        covid_dat = covid_dat,
        flu_prep = flu_prep,
        covid_prep = covid_prep,
        probabilistic = probabilistic,
        iter = iter,
        settings = settings,
        .options = furrr_opts
      ),
      flu_results = map(cell, "flu"),
      covid_results = map(cell, "covid"),
      cell = NULL
    )

  return(combi_runmodel)
}

#' Run the full combination-vaccine model over one cohort
#'
#' @param flu_dat,covid_dat the per-disease data lists, as assembled in the run script
#' @param settings the nested settings list, carrying `$flu` and `$covid`
#' @param flu_vac_dat,covid_vac_dat prepped vaccine-effectiveness data
#' @param population the cohort to run, one row per (strategy, status, age, risk group)
#' @param n_iter PSA width for the draws taken in `prep$prep_data()`
#' @param n_cores workers for the per-cohort-cell `future_pmap()`; 1 runs sequentially. The
#'   function sets `plan(sequential)` on entry, whatever `n_cores` is, so a cluster left over
#'   from an earlier call is closed first
#' @param probabilistic TRUE/FALSE, passed to `prep$prep_data()` and to the tree workers.
#'   **No default, deliberately.** It decides whether the run is deterministic, and a silent
#'   default is how a "deterministic" verification run ends up drawing from the PSA
#'   distributions with nothing to say so. Every caller states it.
#' @param iter per-iteration cell width for the tree workers. Defaults to `n_iter` because
#'   the driver sets them equal, but they are separate parameters -- see the module header
#' @return `population` with `flu_results` / `covid_results` list-columns, one row per
#'   cohort cell
#' @export
run_combi_model <- function(
  flu_dat,
  covid_dat,
  settings,
  flu_vac_dat,
  covid_vac_dat,
  population,
  n_iter = 1000,
  n_cores = 1,
  probabilistic,
  iter = n_iter
) {
  plan(sequential)

  flu_prep <- prep$prep_data(
    flu_dat,
    settings,
    probabilistic = probabilistic,
    iter = n_iter
  )

  covid_prep <- prep$prep_data(
    covid_dat,
    settings,
    probabilistic = probabilistic,
    iter = n_iter
  )

  if (n_cores > 1) {
    plan(multisession, workers = n_cores)
    on.exit(plan(sequential), add = TRUE)
  }

  run_combi_prepped(
    flu_dat,
    covid_dat,
    settings,
    flu_prep,
    covid_prep,
    flu_vac_dat,
    covid_vac_dat,
    population,
    probabilistic,
    iter
  )
}

#' @param strategy_name "combi_flu" or "combi_covid"; used to look up the administration cost, so not a free label
#' @param flu_name_combi the influenza vaccine the combi recipients receive
#' @param cov_flu,cov_combi coverage tables by age and risk group for influenza and for the combi target
#' @return a table with the three vaccination-status groups combined
#' @export
build_combi_population <- function(
  pop_start,
  strategy_name,
  flu_name_combi,
  cov_flu,
  cov_combi
) {
  coverage_joined <- cov_flu |>
    rename(flu = coverage) |>
    left_join(
      cov_combi |> rename(combi = coverage),
      by = c("age", "risk_group")
    ) |>
    mutate(
      pct_combi = combi,
      pct_flu_only = pmax(flu - combi, 0),
      pct_unvaccinated = pmax(1 - flu, 0)
    )

  pop_base <- pop_start |>
    left_join(coverage_joined, by = c("age", "risk_group"))

  bind_rows(
    pop_base |>
      transmute(
        strategy = strategy_name,
        flu_name = flu_name_combi,
        covid_name = "covid_1283_combi",
        year,
        month,
        age,
        risk_group,
        prop_nursing,
        vaccine_status = "vaccinated_flu_covid",
        population = population * pct_combi
      ),
    pop_base |>
      transmute(
        strategy = strategy_name,
        flu_name = "flu_sd",
        covid_name = "no_vaccine",
        year,
        month,
        age,
        risk_group,
        prop_nursing,
        vaccine_status = "vaccinated_flu",
        population = population * pct_flu_only
      ),
    pop_base |>
      transmute(
        strategy = strategy_name,
        flu_name = "no_vaccine",
        covid_name = "no_vaccine",
        year,
        month,
        age,
        risk_group,
        prop_nursing,
        vaccine_status = "unvaccinated",
        population = population * pct_unvaccinated
      )
  )
}

#' The restricted-eligibility rule: everyone 70+, plus high-risk 50+
#'
#' @param cov a coverage table by age and risk group
#' @return `cov` with coverage set to zero outside the eligible group
#' @export
restrict_eligibility <- function(cov) {
  mutate(
    cov,
    coverage = if_else(risk_group == "high" | age >= 70, coverage, 0)
  )
}

#' The combination analysis as a DSA model
#'
#' @return a DSA model (`dsa_contract$new_dsa_model()`)
#' @export
dsa_model <- function() {
  dsa_contract$new_dsa_model(
    diseases = list(
      flu = flu_dectree$dsa_disease(),
      covid = covid_dectree$dsa_disease()
    ),
    run = .dsa_run,
    results_col = c(Influenza = "flu_results", `COVID-19` = "covid_results"),
    calibration_vaccines = unname(.novaccination_reference)
  )
}

.dsa_run <- function(preps, vac, population, data, settings, iter) {
  run_combi_prepped(
    data$flu,
    data$covid,
    settings,
    preps$flu,
    preps$covid,
    vac$flu,
    vac$covid,
    population,
    probabilistic = FALSE,
    iter = iter
  )
}
