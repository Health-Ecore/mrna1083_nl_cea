box::use(dplyr[...])
box::use(purrr[...])
box::use(IV.Functions / calc)
box::use(IV.Functions / dectree_contract)
box::use(IV.Functions / dectree_twostream)
box::use(IV.Functions / dsa_contract)

#' Estimate incidence no vaccination
#'
#' @param reference_strategy name of reference strategy
#' @param prepped_data prepped data, e.g covid_prep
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
    vac_col = "covid_vac",
    param_gp = spec()$params$gp,
    param_nurhom_mort = spec()$params$nurhom_mort
  )
}

#' Simplify costs for the analysis
#'
#' @param costs prepped costs table (one row per cost item)
#' @param ae_spec the adverse-event table of a disease spec; defaults to the one in this module
#' @return `costs` with added logical `linked_*` columns that link each cost item to the
#'   event types whose counts calc$costs() multiplies it by
#' @export
simplify_costs <- function(costs, ae_spec = spec()$ae) {
  calc$link_costs(costs, ae_spec)
}

#' Function to prepare efficacy data vaccines
#'
#' @param data data created with load_data()
#' @param disease disease to be included, either covid (default) or flu
#' @param settings settings list
#' @param probabilistic TRUE/FALSE for probabilistic
#' @param iter number of iterations, only used if probabilistic == TRUE
#' @param multiplier_vac name of the vaccine whose effectiveness should be multiplied (DSA)
#' @param multiplier_outcome outcome(s) to which the multiplier is applied (DSA)
#' @param multiplier multiplier to apply to the vaccine effectiveness (DSA), default is NA
#' @param ve_draws optional `vaccine$draw_ve()` object; see
#'   [dectree_twostream::prep_data_vac()].
#' @return the result of dectree_twostream$prep_data_vac(): a table with one row per
#'   vac_name/year/month, a nested `covid_vac` column of effectiveness and a `covid_ae`
#'   column of adverse-event probabilities
#' @export
prep_data_vac <- function(
  data,
  disease = "covid",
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

#' Combine n deterministic COVID-19 vaccine-data sets into one set of n iterations
#'
#' @param vac_list a list of `n` deterministic `prep_data_vac()` results for COVID-19
#' @return one object of the same shape, with `stack_n` and `stack_varies` attributes
#' @export
stack_vac_data <- function(vac_list) {
  dectree_twostream$stack_vac_data(vac_list, disease = "covid")
}

#' Add vaccine effect
#'
#' @param vaccine_status vaccination status: "unvaccinated", "vaccinated_flu",
#'   "vaccinated_covid" or "vaccinated_flu_covid"
#' @param effectiveness effectiveness table (outcome + effectiveness) for the cohort
#' @param settings settings
#' @param age age of the cohort; selects the age group of an age-specific vaccine (see
#'   dectree_twostream$add_vaccine_effect()). Needed only when `effectiveness` is given by age group
#' @return a named list of VE multipliers (named ve_<outcome>); 1 means no protection
#'   (flu-only or unvaccinated against COVID-19), otherwise 1 - effectiveness per iteration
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
#' @param vaccine_status vaccination status. Narrower than add_vaccine_effect(): only
#'   "unvaccinated", "vaccinated_flu" and "vaccinated_flu_covid" are accepted here;
#'   "vaccinated_covid" reaches the stop() branch
#' @param pop_size size of the cohort
#' @param probs prepped probabilities for this age
#' @param vac_ae per-vaccine adverse-event probabilities for this row (the named
#'   grade3/grade4 local/systemic list from vaccine$calculate_ae_probs()); passed to
#'   run_tree_adverse_events() only when this cohort is vaccinated
#' @param covid_dat COVID disease-level data object (e.g. indirect medical costs)
#' @param covid_prep prepped per-age COVID data (outcomes, productivity, le, le_nursing)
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
  covid_dat,
  covid_prep,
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
    disease_dat = covid_dat,
    disease_prep = covid_prep,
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
    id = "covid",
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
      gp = "p_gp_covid",
      nurhom_mort = "p_nurhom_mort_covid"
    ),
    status = list(
      protected = c("vaccinated_covid", "vaccinated_flu_covid"),
      known = c(
        "unvaccinated",
        "vaccinated_flu",
        "vaccinated_covid",
        "vaccinated_flu_covid"
      ),
      vaccinated = "vaccinated_flu_covid",
      known_results = c(
        "unvaccinated",
        "vaccinated_flu",
        "vaccinated_flu_covid"
      )
    )
  )
}

#' The COVID-19 entry in the DSA contract
#'
#' @return a DSA disease (`dsa_contract$new_dsa_disease()`)
#' @export
dsa_disease <- function() {
  dsa_contract$new_dsa_disease(
    name = "covid",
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
    disease = "covid",
    settings = settings,
    probabilistic = FALSE,
    iter = 1,
    multiplier_vac = multiplier_vac,
    multiplier_outcome = multiplier_outcome,
    multiplier = multiplier
  )
}
