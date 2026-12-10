box::use(dplyr[...])
box::use(purrr[...])
box::use(future[plan, multisession, sequential])
box::use(furrr[future_pmap, furrr_options])
box::use(IV.Functions / calc)
box::use(IV.Functions / dectree_contract)
box::use(IV.Functions / dectree_twostream)
box::use(IV.Functions / prep)
box::use(IV.Functions / vaccine)
box::use(IV.Functions / dsa_contract)
box::use(IV.Functions / parallel_helper)

#' Estimate incidence no vaccination
#'
#' @param reference_strategy name of reference strategy
#' @param prepped_data prepped data, e.g flu_prep
#' @param vac_dat data prepared using prep_data_vac()
#' @param coverage_data name of csv file with vaccination coverage
#' @param settings settings list
#' @return `prepped_data` with the selected incidence probabilities rescaled to the level
#'   without vaccination, using Inc_novac = Inc_pop / (1 - coverage * VE)
#' @export
estimate_novaccination <- function(
  reference_strategy,
  prepped_data,
  vac_dat,
  coverage_data,
  settings
) {
  dectree_twostream$estimate_novaccination(
    reference_strategy = reference_strategy,
    prepped_data = prepped_data,
    vac_dat = vac_dat,
    coverage_data = coverage_data,
    settings = settings,
    vac_col = "flu_vac",
    param_gp = spec()$params$gp,
    param_nurhom_mort = spec()$params$nurhom_mort
  )
}

#' Simplify costs for the analysis
#'
#' @param costs prepped costs table (one row per cost item)
#' @param ae_spec the adverse-event table of a disease spec (`spec()$ae`). It is not called
#'   `spec`, because `spec = spec()` as a default would refer to itself
#' @return `costs` with added logical `linked_*` columns that link each cost item to the
#'   event types whose counts calc$costs() multiplies it by
#' @export
simplify_costs <- function(costs, ae_spec = spec()$ae) {
  calc$link_costs(costs, ae_spec)
}

#' Function to prepare efficacy data vaccines
#'
#' @param data data created with load_data()
#' @param disease disease to be included, either flu (default) or covid
#' @param settings settings list
#' @param probabilistic TRUE/FALSE for probabilistic
#' @param iter number of iterations, only used if probabilistic == TRUE
#' @param multiplier_vac name of the vaccine whose effectiveness should be multiplied (DSA)
#' @param multiplier_outcome outcome(s) to which the multiplier is applied (DSA)
#' @param multiplier multiplier to apply to the vaccine effectiveness (DSA), default is NA
#' @param ve_draws optional `vaccine$draw_ve()` object; see
#' @return table with one row per vac_name/year/month and a nested column (flu_vac or
#'   covid_vac) of effectiveness by outcome; relative VE is converted to absolute VE against
#'   the reference vaccine. A second column (flu_ae or covid_ae) holds the adverse-event
#'   probabilities of each vaccine from vaccine$calculate_ae_probs() (grade 3 and grade 4,
#'   local and systemic). They do not vary by age or time, so they are matched on vac_name
#'   alone. This column is the only way adverse-event data reaches the tree.
#' @export
prep_data_vac <- function(
  data,
  disease = "flu",
  settings,
  probabilistic,
  iter,
  multiplier_vac = NA,
  multiplier_outcome = NA,
  multiplier = NA,
  ve_draws = NULL
) {
  dectree_twostream$prep_data_vac(
    data = data,
    disease = disease,
    settings = settings,
    probabilistic = probabilistic,
    iter = iter,
    multiplier_vac = multiplier_vac,
    multiplier_outcome = multiplier_outcome,
    multiplier = multiplier,
    ve_draws = ve_draws
  )
}

#' Combine n deterministic influenza vaccine-data sets into one set of n iterations
#'
#' @param vac_list a list of `n` deterministic `prep_data_vac()` results for influenza
#' @return one object of the same shape, with `stack_n` and `stack_varies` attributes
#' @export
stack_vac_data <- function(vac_list) {
  dectree_twostream$stack_vac_data(vac_list, disease = "flu")
}
#' Add vaccine effect
#'
#' @param vaccine_status vaccination status: "unvaccinated", "vaccinated_flu" or
#'   "vaccinated_flu_covid"
#' @param effectiveness effectiveness table (outcome + effectiveness) for the cohort
#' @param settings settings
#' @param age age of the cohort; selects the age group of an age-specific vaccine (see
#'   dectree_twostream$add_vaccine_effect()). Needed only when `effectiveness` is given by age group
#' @return a named list of VE multipliers (named ve_<outcome>); 1 means no protection
#'   (unvaccinated against flu), otherwise 1 - effectiveness per iteration
#' @export
add_vaccine_effect <- function(
  vaccine_status,
  effectiveness,
  settings,
  age = NULL
) {
  sp <- spec()
  dectree_twostream$add_vaccine_effect(
    vaccine_status,
    effectiveness,
    settings,
    protected = sp$status$protected,
    known = sp$status$known,
    age = age
  )
}

#' Function to run decision tree
#'
#' @param n number of individuals
#' @param probs probabilities (table with param/prob, where prob holds one value per iteration)
#' @param vac_effect vaccine effect (named ve_<outcome> list from add_vaccine_effect())
#' @param prop_nursing proportion of population in a nursing home
#' @param settings settings (uses include_mortality_nursing)
#' @return named list of expected event counts (multiplied by n): hospitalizations
#'   (narrow/broad, ICU/non-ICU, survivors), mortality (hospital/nursing/total), ED,
#'   GP and non-medically-attended cases
#' @export
run_tree <- function(n, probs, vac_effect, prop_nursing, settings) {
  sp <- spec()
  dectree_twostream$run_tree(
    n,
    probs,
    vac_effect,
    prop_nursing,
    settings,
    param_gp = sp$params$gp,
    param_nurhom_mort = sp$params$nurhom_mort
  )
}

#' Calculate outcomes after decision tree has run
#'
#' @param current_month month to calculate results for (NA for annual time steps)
#' @param current_year current year of the simulation
#' @param age age of the cohort
#' @param risk_group risk group of the cohort
#' @param tree outcomes of run_tree()
#' @param costs prepped costs data
#' @param vaccine_status vaccination status (see add_vaccine_effect())
#' @param pop_size size of the cohort
#' @param probs prepped probabilities for this age
#' @param vac_ae per-vaccine adverse-event probabilities for this row (the named
#'   grade3/grade4 local/systemic list from vaccine$calculate_ae_probs()); passed to
#'   run_tree_adverse_events() only when this cohort is vaccinated
#' @param flu_dat flu disease-level data object (e.g. indirect medical costs)
#' @param flu_prep prepped per-age flu data (outcomes, productivity, le, le_nursing)
#' @param probabilistic TRUE/FALSE for probabilistic
#' @param iter number of iterations
#' @param settings settings list
#' @return a named list of per-cohort results (see calc$results())
#' @export
calc_results <- function(
  current_month,
  current_year,
  age,
  risk_group,
  tree,
  costs,
  vaccine_status,
  pop_size,
  probs,
  vac_ae,
  flu_dat,
  flu_prep,
  probabilistic,
  iter,
  settings
) {
  sp <- spec()
  dectree_twostream$calc_results(
    current_month = current_month,
    current_year = current_year,
    age = age,
    risk_group = risk_group,
    tree = tree,
    costs = costs,
    vaccine_status = vaccine_status,
    pop_size = pop_size,
    probs = probs,
    vac_ae = vac_ae,
    disease_dat = flu_dat,
    disease_prep = flu_prep,
    probabilistic = probabilistic,
    iter = iter,
    settings = settings,
    spec = sp,
    vaccinated = sp$status$vaccinated,
    known = sp$status$known_results
  )
}

#' Disease spec for the shared calculation
#'
#' @return a validated spec list from dectree_contract$new_spec()
#' @export
spec <- function() {
  if (is.null(.spec_cache$v)) {
    .spec_cache$v <- .build_spec()
  }
  .spec_cache$v
}

.spec_cache <- new.env(parent = emptyenv())

.build_spec <- function() {
  dectree_contract$new_spec(
    id = "flu",
    label_total = "total cases",
    label_non_ma = "non-medically attended cases",
    ae = dectree_contract$new_ae_spec(
      key = c(
        "grade3_local",
        "grade3_systemic",
        "grade4_local",
        "grade4_systemic"
      ),
      label = c(
        "adverse event, grade 3 (local)",
        "adverse event, grade 3 (systemic)",
        "adverse event, grade 4 (local)",
        "adverse event, grade 4 (systemic)"
      ),
      cost_link = c(
        "linked_ae_g3_local",
        "linked_ae_g3_syst",
        "linked_ae_g4_local",
        "linked_ae_g4_syst"
      ),
      cost_item = "adverse event, grade 3",
      severe = FALSE
    ),
    params = list(
      gp = "p_gp_flu",
      nurhom_mort = "p_nurhom_mort_flu"
    ),
    status = list(
      protected = c("vaccinated_flu", "vaccinated_flu_covid"),
      known = c("unvaccinated", "vaccinated_flu", "vaccinated_flu_covid"),
      vaccinated = c("vaccinated_flu", "vaccinated_flu_covid"),
      known_results = c(
        "unvaccinated",
        "vaccinated_flu",
        "vaccinated_flu_covid"
      )
    )
  )
}

#' Add the vaccine cost row for a single-disease influenza cohort cell
#'
#' @param costs prepped influenza costs table (already holds one "administration costs" row;
#'   no "vaccine" row yet)
#' @param flu_name name of the influenza vaccine for this row, a key of `settings$flu$vaccines`,
#'   or `"no_vaccine"` (accepted only with `vaccine_status = "unvaccinated"`)
#' @param vaccine_status `"unvaccinated"` (no vaccine price, no administration) or
#'   `"vaccinated_flu"` (vaccine price and administration). `"vaccinated_flu_covid"` is
#'   rejected; `combi_analysis$apply_strategy_costs()` handles it.
#' @param settings settings list carrying `settings$flu$vaccines[[flu_name]]$price`
#' @return `costs` with one extra "vaccine" row (and administration set to zero when unvaccinated)
#' @export
apply_strategy_costs <- function(costs, flu_name, vaccine_status, settings) {
  if (
    length(vaccine_status) != 1L ||
      !(vaccine_status %in% c("vaccinated_flu", "unvaccinated"))
  ) {
    stop(
      "flu_dectree$apply_strategy_costs(): vaccine_status '",
      paste(vaccine_status, collapse = ", "),
      "' is not accepted; it must be one of 'vaccinated_flu', 'unvaccinated'. ",
      "combi_analysis$apply_strategy_costs() handles 'vaccinated_flu_covid'."
    )
  }

  if (vaccine_status == "unvaccinated") {
    return(vaccine$add_vaccine_costs(costs, 0, charge_admin = FALSE))
  }

  if (flu_name == "no_vaccine") {
    stop(
      "flu_dectree$apply_strategy_costs(): a 'vaccinated_flu' cohort with flu_name ",
      "'no_vaccine' would be charged an administration fee without a vaccine. Build the ",
      "no-vaccine strategy from a 0% coverage file; its vaccinated rows then have population ",
      "0 and demographics$finalize_population() drops them."
    )
  }

  price <- settings$flu$vaccines[[flu_name]]$price
  if (is.null(price)) {
    stop(
      "flu_dectree$apply_strategy_costs(): vaccine '",
      flu_name,
      "' is not defined in settings$flu$vaccines. Add it to the ",
      "vaccines_flu list in the calling script, or check the spelling of the ",
      "vaccine name."
    )
  }
  vaccine$add_vaccine_costs(costs, price, charge_admin = TRUE)
}

#' Run one single-disease influenza cohort cell end to end
#'
#' @param month,year,age,risk_group cohort cell keys
#' @param vaccine_status `"vaccinated_flu"` or `"unvaccinated"` (see [apply_strategy_costs()])
#' @param strategy strategy name for this row. Accepted because the model's `pmap` passes the
#'   `strategy` column, and UNUSED: single-disease costing does not depend on the strategy,
#'   unlike combi, where it names the administration channel
#' @param prop_nursing proportion of the cell in a nursing home
#' @param population cell size (a count, not the population tibble)
#' @param flu_name name of the flu vaccine for this arm, used to look the price up
#' @param flu_probs prepped probabilities for this age
#' @param flu_costs prepped costs for this age, BEFORE strategy costing
#' @param flu_vac per-vaccine effectiveness schedule
#' @param flu_ae per-vaccine adverse-event probabilities
#' @param flu_dat raw flu model data
#' @param flu_prep the full prepped-data object
#' @param probabilistic TRUE/FALSE
#' @param iter number of iterations
#' @param settings settings
#' @return the `calc_results()` list/tibble for this cohort cell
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
  flu_probs,
  flu_costs,
  flu_vac,
  flu_ae,
  flu_dat,
  flu_prep,
  probabilistic,
  iter,
  settings
) {
  costs <- apply_strategy_costs(flu_costs, flu_name, vaccine_status, settings)

  dectree_twostream$run_cell(
    spec = spec(),
    month = month,
    year = year,
    age = age,
    risk_group = risk_group,
    vaccine_status = vaccine_status,
    population = population,
    prop_nursing = prop_nursing,
    probs = flu_probs,
    costs = costs,
    vac = flu_vac,
    ae = flu_ae,
    dat = flu_dat,
    prep = flu_prep,
    probabilistic = probabilistic,
    iter = iter,
    settings = settings
  )
}

.novaccination_reference <- "flu_sd"

#' Run the single-disease influenza model on already-prepped data
#'
#' @param flu_dat the flu data list
#' @param settings the nested settings list, carrying `$flu`
#' @param flu_prep a `prep$prep_data()` result (or a stack of them)
#' @param flu_vac_dat prepped vaccine-effectiveness data (or a stack of them)
#' @param population the cohort to run, e.g. from [build_population()]
#' @param probabilistic TRUE/FALSE, passed to the tree workers. **No default**
#' @param iter per-iteration cell width for the tree workers
#' @return `population` with the joined prepped columns and a `flu_results` list-column
#' @export
run_prepped <- function(
  flu_dat,
  settings,
  flu_prep,
  flu_vac_dat,
  population,
  probabilistic,
  iter
) {
  furrr_opts <- furrr_options(
    globals = FALSE,
    packages = NULL,
    seed = FALSE
  )

  flu_prep <- estimate_novaccination(
    reference_strategy = .novaccination_reference,
    prepped_data = flu_prep,
    vac_dat = flu_vac_dat,
    coverage_data = "flu",
    settings = settings
  )

  population |>
    left_join(
      select(flu_prep, age, flu_probs = probs, flu_costs = costs),
      by = "age"
    ) |>
    left_join(
      flu_vac_dat,
      by = c("year", "month", flu_name = "vac_name")
    ) |>
    mutate(
      flu_results = future_pmap(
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
          flu_probs,
          flu_costs,
          flu_vac,
          flu_ae
        ),
        parallel_helper$load_function("flu_dectree", "run_cohort_cell"),
        flu_dat = flu_dat,
        flu_prep = flu_prep,
        probabilistic = probabilistic,
        iter = iter,
        settings = settings,
        .options = furrr_opts
      )
    )
}

#' Run the full single-disease influenza model over one cohort
#'
#' @param flu_dat the flu data list, as assembled in the run script
#' @param settings the nested settings list, carrying `$flu`
#' @param flu_vac_dat prepped vaccine-effectiveness data (`prep_data_vac()`)
#' @param population the cohort to run, one row per (strategy, status, age, risk group), e.g.
#'   from [build_population()]
#' @param n_iter PSA width for the draws taken in `prep$prep_data()`
#' @param n_cores workers for the per-cohort-cell `future_pmap()`; 1 runs sequentially. The
#'   function sets `plan(sequential)` on entry, whatever `n_cores` is, so a cluster left over
#'   from an earlier call is closed first
#' @param probabilistic TRUE/FALSE, passed to `prep$prep_data()` and to the tree workers.
#'   **No default, deliberately**: it decides whether the run is deterministic.
#' @param iter per-iteration cell width for the tree workers. Defaults to `n_iter`, but they
#'   are separate parameters (see `combi_pipeline`'s header)
#' @return `population` with the joined prepped columns and a `flu_results` list-column, one
#'   row per cohort cell
#' @export
run_model <- function(
  flu_dat,
  settings,
  flu_vac_dat,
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

  if (n_cores > 1) {
    plan(multisession, workers = n_cores)
    on.exit(plan(sequential), add = TRUE)
  }

  run_prepped(
    flu_dat,
    settings,
    flu_prep,
    flu_vac_dat,
    population,
    probabilistic,
    iter
  )
}

#' Build a single-strategy influenza population
#'
#' @param pop_start the starting cohort, with `year`, `month`, `age`, `risk_group`,
#'   `prop_nursing` and `population`
#' @param strategy_name strategy label added to every row
#' @param cov a coverage table by age (`vaccine$read_coverage_ages()`): `age`, `risk_group`,
#'   `coverage`. It needs a row for every age and risk group in `pop_start`; otherwise this
#'   stops with an error
#' @param vaccine_name the influenza vaccine given to the vaccinated group
#' @param vaccine_min_age lowest age that receives `vaccine_name`; default `-Inf` (everyone)
#' @param fallback_name vaccine given below `vaccine_min_age`; default `"flu_sd"`
#' @return table with the vaccinated and unvaccinated groups combined
#' @export
build_population <- function(
  pop_start,
  strategy_name,
  cov,
  vaccine_name,
  vaccine_min_age = -Inf,
  fallback_name = "flu_sd"
) {
  if (anyDuplicated(cov[c("age", "risk_group")]) > 0L) {
    stop(
      "flu_dectree$build_population(): `cov` has repeated (age, risk_group) rows. ",
      "Joining it to `pop_start` would duplicate cohort rows and count the ",
      "population twice."
    )
  }

  pop_base <- pop_start |>
    left_join(
      select(cov, age, risk_group, coverage),
      by = c("age", "risk_group")
    )

  if (anyNA(pop_base$coverage)) {
    missing_cells <- pop_base |>
      filter(is.na(coverage)) |>
      distinct(age, risk_group)
    stop(
      "flu_dectree$build_population(): `cov` has no coverage for ",
      nrow(missing_cells),
      " (age, risk_group) combination(s) of `pop_start`, e.g. age ",
      missing_cells$age[[1]],
      " / ",
      missing_cells$risk_group[[1]],
      ". Without a match, coverage and population would be NA."
    )
  }

  if (any(pop_base$coverage < 0 | pop_base$coverage > 1)) {
    stop(
      "flu_dectree$build_population(): coverage must lie in [0, 1]; found range [",
      min(pop_base$coverage),
      ", ",
      max(pop_base$coverage),
      "]. The unvaccinated group is capped with pmax() but the vaccinated group is not, so ",
      "a value outside this range would inflate the vaccinated population."
    )
  }

  bind_rows(
    pop_base |>
      transmute(
        strategy = strategy_name,
        flu_name = if (vaccine_name == "no_vaccine") {
          "no_vaccine"
        } else {
          if_else(age >= vaccine_min_age, vaccine_name, fallback_name)
        },
        year,
        month,
        age,
        risk_group,
        prop_nursing,
        vaccine_status = "vaccinated_flu",
        population = population * coverage
      ),
    pop_base |>
      transmute(
        strategy = strategy_name,
        flu_name = "no_vaccine",
        year,
        month,
        age,
        risk_group,
        prop_nursing,
        vaccine_status = "unvaccinated",
        population = population * pmax(1 - coverage, 0)
      )
  )
}

#' The influenza entry in the DSA contract
#'
#' @return a DSA disease (`dsa_contract$new_dsa_disease()`)
#' @export
dsa_disease <- function() {
  dsa_contract$new_dsa_disease(
    name = "flu",
    ae_spec = spec()$ae,
    ve_outcomes = dectree_twostream$ve_outcomes(),
    prep_vac = .dsa_prep_vac,
    stack_vac = stack_vac_data
  )
}

.dsa_prep_vac <- function(
  dat,
  settings,
  multiplier_vac,
  multiplier_outcome,
  multiplier
) {
  prep_data_vac(
    dat,
    disease = "flu",
    settings = settings,
    probabilistic = FALSE,
    iter = 1,
    multiplier_vac = multiplier_vac,
    multiplier_outcome = multiplier_outcome,
    multiplier = multiplier
  )
}

#' The flu-only analysis as a DSA model
#'
#' @return a DSA model (`dsa_contract$new_dsa_model()`)
#' @export
dsa_model <- function() {
  dsa_contract$new_dsa_model(
    diseases = list(flu = dsa_disease()),
    run = .dsa_run,
    results_col = "flu_results",
    calibration_vaccines = .novaccination_reference
  )
}

.dsa_run <- function(preps, vac, population, data, settings, iter) {
  run_prepped(
    data$flu,
    settings,
    preps$flu,
    vac$flu,
    population,
    probabilistic = FALSE,
    iter = iter
  )
}
