box::use(dplyr[...])
box::use(purrr[...])
box::use(IV.Functions / calc)
box::use(IV.Functions / vaccine)

.vac_column_names <- function(disease) {
  if (disease == "flu") {
    list(nesting = "flu_vac", ae = "flu_ae")
  } else if (disease == "covid") {
    list(nesting = "covid_vac", ae = "covid_ae")
  } else {
    stop(stringr::str_c(
      "prep_data_vac(): `disease` must be \"flu\" or \"covid\", not \"",
      disease,
      "\"."
    ))
  }
}

.is_banded <- function(eff) {
  "band" %in% names(eff) && any(!is.na(eff$band) & eff$band != "all")
}

.chain_rve <- function(vac_now, vac_reference, vac, ref) {
  band_cols <- c("age_min", "age_max", "band")
  if (!.is_banded(vac_reference)) {
    vac_reference <- select(vac_reference, -any_of(band_cols))
    return(
      vac_now |>
        left_join(vac_reference, by = c("outcome", "month", "year")) |>
        mutate(
          effectiveness = map2(
            effectiveness,
            effectiveness_reference,
            ~ 1 - ((1 - .y) * (1 - .x))
          )
        ) |>
        select(-effectiveness_reference)
    )
  }

  if (!.is_banded(vac_now)) {
    stop(
      "dectree_twostream$prep_data_vac(): '",
      vac,
      "' is relative to the reference '",
      ref,
      "', which has age groups, but it has none itself. Give its vaccine YAML the same age groups as the reference."
    )
  }
  ref_b <- vac_reference |>
    mutate(
      ref_min = coalesce(age_min, 0),
      ref_max = coalesce(age_max, Inf)
    ) |>
    select(-any_of(band_cols))
  joined <- vac_now |>
    mutate(.row = row_number()) |>
    inner_join(
      ref_b,
      by = join_by(outcome, month, year, age_min >= ref_min, age_max <= ref_max)
    )
  if (nrow(joined) != nrow(vac_now) || anyDuplicated(joined$.row) > 0L) {
    stop(
      "dectree_twostream$prep_data_vac(): each age group of '",
      vac,
      "' must lie inside exactly one age group of its reference '",
      ref,
      "'."
    )
  }
  joined |>
    arrange(.row) |>
    mutate(
      effectiveness = map2(
        effectiveness,
        effectiveness_reference,
        ~ 1 - ((1 - .y) * (1 - .x))
      )
    ) |>
    select(-effectiveness_reference, -ref_min, -ref_max, -.row)
}

#' Combine n deterministic influenza or COVID-19 vaccine-data sets into one set of n iterations
#'
#' @param vac_list a list of `n` deterministic `prep_data_vac()` results for one disease
#' @param disease "flu" or "covid"
#' @return one object of the same shape, with `stack_n` and `stack_varies` attributes
#' @export
stack_vac_data <- function(vac_list, disease) {
  vaccine$stack_effectiveness(
    vac_list,
    nested_col = .vac_column_names(disease)$nesting,
    arg = paste0(disease, "_vac_data")
  )
}

#' The vaccine-effectiveness outcomes a two-stream tree reads
#'
#' @return character vector of outcome names
#' @export
ve_outcomes <- function() {
  c("hosp_narrow", "hosp_broad", "out_lower", "non_medical")
}

#' Prepare vaccine effectiveness and adverse events for influenza or COVID-19
#'
#' @param data data created with load_data()
#' @param disease "flu" or "covid"; selects the settings for that disease and the two output
#'   column names. Any other value stops with an error
#' @param settings settings list
#' @param probabilistic TRUE/FALSE for probabilistic
#' @param iter number of iterations, only used if probabilistic == TRUE
#' @param multiplier_vac name of the vaccine whose effectiveness should be multiplied (DSA)
#' @param multiplier_outcome outcome(s) to which the multiplier is applied (DSA)
#' @param multiplier multiplier to apply to the vaccine effectiveness (DSA), default is NA
#' @param ve_draws optional result of `vaccine$draw_ve()`: for each vaccine file and outcome,
#'   one effectiveness value per iteration (`numeric(iter)`). It is made inside this function
#'   when not given. A script that calls this function more than once must make one set that
#'   covers every vaccine file it uses; otherwise the same vaccine gets different random
#'   samples in each call. A set that lacks one of the vaccine files causes an error.
#' @return table with one row per vac_name/year/month and a nested column (flu_vac or
#'   covid_vac) of effectiveness by outcome, plus a second column (flu_ae or covid_ae) with
#'   the adverse-event probabilities of each vaccine. These probabilities do not vary by age
#'   or time, so they are matched on vac_name alone and repeated in every year/month row. This
#'   column is the only way adverse-event data reaches the tree.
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
  if (identical(settings$time_step, "monthly")) {
    stop(
      'dectree_twostream$prep_data_vac(): time_step = "monthly" is not supported. ',
      "The probabilities are annual, so every month would get the full annual ",
      "incidence; there is no monthly population builder; and each call ages the ",
      "population by a full year."
    )
  }

  vac_keys <- .vac_column_names(disease)
  nesting_key <- vac_keys$nesting
  ae_key <- vac_keys$ae

  vac_overview <- tibble()
  ae_overview <- tibble()

  if (is.null(ve_draws)) {
    ve_draws <- vaccine$draw_ve(
      vaccine$ve_draw_files(settings[[disease]]$vaccines),
      probabilistic,
      iter
    )
  }

  for (i in 1:length(settings[[disease]]$vaccines)) {
    vac_cur <- settings[[disease]]$vaccines[[i]]

    vac_dat <- vaccine$import_flu_vaccine(
      vaccine = vac_cur$name,
      vaccine_settings_file = vac_cur$settings_file,
      administration = 1,
      year_start = settings$start_year,
      waning = vac_cur$waning,
      n_years = 1,
      probabilistic = probabilistic,
      iter = iter,
      settings = settings,
      ve_draws = vaccine$file_ve_draws(
        ve_draws,
        vac_cur$settings_file,
        "dectree_twostream"
      )
    )

    ae_overview <- bind_rows(
      ae_overview,
      tibble(
        vac_name = names(settings[[disease]]$vaccines)[[i]],
        ae = list(vac_dat$adverse_events)
      )
    )

    vaccine$require_ve_band_coverage(
      vac_dat$effectiveness,
      settings$min_age,
      settings$max_age + settings$n_years - 1,
      vac_cur$settings_file
    )

    vac_dat$effectiveness <- vac_dat$effectiveness |>
      group_by(outcome, across(any_of(c("age_min", "age_max", "band")))) |>
      slice(1:12) |>
      ungroup()

    if (!anyNA(multiplier_outcome) && !anyNA(multiplier)) {
      if (multiplier_vac == vac_cur$name) {
        if (length(multiplier) == 1L && is.null(names(multiplier))) {
          vac_dat$effectiveness <- vac_dat$effectiveness |>
            mutate(
              effectiveness = case_when(
                outcome %in% multiplier_outcome ~ map(
                  effectiveness,
                  ~ .x * multiplier
                ),
                .default = effectiveness
              )
            )
        } else {
          vac_dat$effectiveness <- vaccine$apply_ve_band_multiplier(
            vac_dat$effectiveness,
            multiplier_outcome,
            multiplier,
            "dectree_twostream$prep_data_vac()"
          )
        }
      } else {
        vac_dat$effectiveness <- vac_dat$effectiveness
      }
    }

    if (settings$time_step == "annual") {
      vac_dat$effectiveness <- vaccine$collapse_ve_annual(
        vac_dat$effectiveness,
        data$seasonality,
        settings,
        annual_month = NA
      )
    }

    vac_now <- vac_dat$effectiveness |>
      mutate(vac_name = names(settings[[disease]]$vaccines)[[i]])

    if (!(is.na(vac_cur$reference_vaccine))) {
      if (vac_cur$reference_vaccine != "no_vaccine") {
        vac_reference <- vac_overview |>
          filter(vac_name == vac_cur$reference_vaccine) |>
          select(-vac_name) |>
          rename(effectiveness_reference = effectiveness)

        vac_now <- .chain_rve(
          vac_now,
          vac_reference,
          vac_cur$name,
          vac_cur$reference_vaccine
        )
      }
    }

    vac_overview <-
      bind_rows(vac_overview, vac_now)
  }

  if ("band" %in% names(vac_overview)) {
    vac_overview <- vac_overview |>
      mutate(
        age_min = coalesce(age_min, 0),
        age_max = coalesce(age_max, Inf),
        band = coalesce(band, "all")
      )
  }

  names(ae_overview)[names(ae_overview) == "ae"] <- ae_key

  ret <- vac_overview |>
    group_by(vac_name, year, month) |>
    tidyr::nest(.key = nesting_key) |>
    left_join(ae_overview, by = "vac_name")

  return(ret)
}

#' Rescale incidence to the level without vaccination
#'
#' @param reference_strategy the vaccine whose coverage and effectiveness are removed
#' @param prepped_data result of prep$prep_data() for this disease
#' @param vac_dat the result of prep_data_vac() for this disease
#' @param coverage_data coverage scenario name, read from II.Data/coverage/<name>.csv
#' @param settings settings (uses min_age, max_age, start_year)
#' @param vac_col name of the nested effectiveness column in `vac_dat` ("flu_vac" /
#'   "covid_vac"), which prep_data_vac() created
#' @param param_gp name of the GP-incidence parameter, from `spec()$params$gp`
#' @param param_nurhom_mort name of the nursing-home mortality parameter for deaths caused by
#'   the disease, from `spec()$params$nurhom_mort` (e.g. "p_nurhom_mort_flu"). It is rescaled
#'   only when `settings$include_mortality_nursing` is TRUE, which is also when [run_tree()]
#'   reads it. The all-cause `p_nurhom_mort` is not rescaled.
#' @return `prepped_data` with its `probs` column rescaled to the level without vaccination
#' @export
estimate_novaccination <- function(
  reference_strategy,
  prepped_data,
  vac_dat,
  coverage_data,
  settings,
  vac_col,
  param_gp,
  param_nurhom_mort
) {
  vac_row <- filter(vac_dat, vac_name == reference_strategy)
  vac_eff <- pluck(vac_row[[vac_col]], 1)

  selected_probs <- tibble(
    probs = c("p_hosp_inc_narrow", "p_hosp_inc_broad", param_gp),
    eff_name = c("hosp_narrow", "hosp_broad", "out_lower")
  )

  if (isTRUE(settings$include_mortality_nursing)) {
    selected_probs <- bind_rows(
      selected_probs,
      tibble(probs = param_nurhom_mort, eff_name = "hosp_narrow")
    )
  }

  data_coverage <- vaccine$read_coverage(coverage_data) |>
    vaccine$expand_coverage_ages(settings) |>
    rename(vaccinated = coverage) |>
    select(age, risk_group, vaccinated) |>
    mutate(
      unvaccinated = 1 - vaccinated
    ) |>
    filter(risk_group == "average") |>
    select(-risk_group)

  ret <- prepped_data |>
    left_join(data_coverage, by = "age") |>
    mutate(
      probs = pmap(
        list(probs, vaccinated, age),
        function(probs, vaccinated, age, vac_eff, selected_probs) {
          vac_eff_age <- vaccine$select_ve_age(
            vac_eff,
            age,
            "dectree_twostream$estimate_novaccination()"
          )
          probs_sel <- probs |>
            filter(param %in% selected_probs$probs) |>
            left_join(selected_probs, by = c("param" = "probs")) |>
            mutate(
              eff_data = map(
                eff_name,
                ~ vac_eff_age |>
                  filter(outcome == .x) |>
                  pull(effectiveness) |>
                  pluck(1)
              ),
              prob = map2(prob, eff_data, ~ .x / (1 - (vaccinated * .y)))
            ) |>
            select(param, prob)

          probs_notsel <- probs |>
            filter(!(param %in% selected_probs$probs))

          return(bind_rows(probs_sel, probs_notsel))
        },
        vac_eff,
        selected_probs
      )
    ) |>
    select(-vaccinated, -unvaccinated)
}

#' Calculate the results for one cohort cell of an influenza or COVID-19 model
#'
#' @param current_month,current_year,age,risk_group cohort cell keys. `current_month` may be
#'   NA for an annual run, in which case month 1 is used
#' @param tree result of [run_tree()]
#' @param costs prepped costs for this cohort, already holding the linked_* columns
#' @param vaccine_status the vaccination status of the cohort
#' @param pop_size number of people in the cell
#' @param probs prepped probabilities for this age
#' @param vac_ae adverse-event probabilities of the vaccine, used only when vaccinated
#' @param disease_dat raw data for this disease (from load_data())
#' @param disease_prep the full prepped data for this disease
#' @param probabilistic,iter,settings run settings
#' @param spec the disease spec
#' @param vaccinated statuses where the vaccine for this disease was given, from
#'   `spec()$status$vaccinated`
#' @param known statuses this function accepts, from `spec()$status$known_results`
#' @return the [calc::results()] list for this cohort cell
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
  disease_dat,
  disease_prep,
  probabilistic,
  iter,
  settings,
  spec,
  vaccinated,
  known
) {
  sel_age <- age

  if (vaccine_status %in% vaccinated) {
    vaccinate <- TRUE
    ae_tree <- calc$ae_counts(pop_size, vac_ae, spec)
  } else if (vaccine_status %in% known) {
    vaccinate <- FALSE
    ae_tree <- NA
  } else {
    stop(stringr::str_c(
      "Vaccine status not correct, the value given is: ",
      vaccine_status,
      ". calc_results() accepts: ",
      paste(known, collapse = ", "),
      "."
    ))
  }

  if (is.na(current_month)) {
    sel_month <- 1
  } else {
    sel_month <- current_month
  }

  prep_age <- dplyr::filter(disease_prep, age == sel_age)

  return(calc$results(
    current_month = sel_month,
    current_year = current_year,
    age = age,
    risk_group = risk_group,
    vaccinate = vaccinate,
    tree = tree,
    tree_ae = ae_tree,
    costs = costs,
    pop_size = pop_size,
    probs = probs,
    disease_dat = disease_dat,
    disease_prep = prep_age,
    probabilistic = probabilistic,
    iter = iter,
    settings = settings,
    spec = spec
  ))
}

#' Turn a vaccination status into ve_<outcome> multipliers
#'
#' @param vaccine_status the vaccination status of the cohort
#' @param effectiveness table with `outcome` and a column `effectiveness`
#' @param settings settings (not used; kept so the arguments match the disease functions)
#' @param protected statuses that protect against this disease, from
#'   `spec()$status$protected`
#' @param known every status this disease accepts, from `spec()$status$known`. Any other
#'   status gives an error that lists the accepted ones
#' @param age age of the cohort, which selects the age group of an age-specific vaccine (the
#'   age at vaccination, because the influenza and COVID-19 time horizon is one year). Needed
#'   only when `effectiveness` is given by age group; otherwise it is ignored
#' @return named list of `ve_<outcome>` multipliers
#' @export
add_vaccine_effect <- function(
  vaccine_status,
  effectiveness,
  settings,
  protected,
  known,
  age = NULL
) {
  effectiveness <- vaccine$select_ve_age(
    effectiveness,
    if (is.null(age)) NA else age,
    "dectree_twostream$add_vaccine_effect()"
  )

  if (vaccine_status %in% protected) {
    effectiveness <- mutate(
      effectiveness,
      effectiveness = map(effectiveness, ~ 1 - .x)
    )
  } else if (vaccine_status %in% known) {
    effectiveness <- mutate(effectiveness, effectiveness = 1)
  } else {
    stop(stringr::str_c(
      "Vaccine status not correct, the value given is: ",
      vaccine_status,
      ". Vaccine status should be: ",
      paste(known, collapse = ", ")
    ))
  }

  out_eff <- as.list(effectiveness$effectiveness)
  names(out_eff) <- stringr::str_c("ve_", effectiveness$outcome)

  return(out_eff)
}

#' Run the respiratory decision tree with two hospitalisation definitions
#'
#' @param n number of individuals in the cohort cell
#' @param probs probabilities (table with param/prob, where `prob` holds one value per iteration)
#' @param vac_effect named `ve_<outcome>` list from the disease's add_vaccine_effect()
#' @param prop_nursing proportion of the cell in a nursing home
#' @param settings settings (uses include_mortality_nursing)
#' @param param_gp name of the GP-incidence parameter for this disease, e.g. "p_gp_flu",
#'   taken from `spec()$params$gp`
#' @param param_nurhom_mort name of the nursing-home mortality parameter for this disease, e.g.
#'   "p_nurhom_mort_flu", taken from `spec()$params$nurhom_mort`. It is read only when
#'   `settings$include_mortality_nursing` is TRUE
#' @return named list of expected event counts (each multiplied by n): hospitalisations
#'   (narrow/broad, ICU/non-ICU, survivors), mortality (hospital/nursing/total), ED, GP and
#'   non-medically-attended cases
#' @export
run_tree <- function(
  n,
  probs,
  vac_effect,
  prop_nursing,
  settings,
  param_gp,
  param_nurhom_mort
) {
  l_probs <- probs$prob |> as.list()
  names(l_probs) <- probs$param

  if (!(param_gp %in% names(l_probs))) {
    stop(
      "dectree_twostream$run_tree(): `probs` has no parameter `",
      param_gp,
      "`. spec()$params$gp names it, and it must be in the prepped ",
      "probabilities."
    )
  }
  names(l_probs)[match(param_gp, names(l_probs))] <- "p_gp"

  if (isTRUE(settings$include_mortality_nursing)) {
    if (!(param_nurhom_mort %in% names(l_probs))) {
      stop(
        "dectree_twostream$run_tree(): `probs` has no parameter `",
        param_nurhom_mort,
        "`, which is needed because settings$include_mortality_nursing is TRUE. ",
        "spec()$params$nurhom_mort names it."
      )
    }
    names(l_probs)[match(param_nurhom_mort, names(l_probs))] <-
      "p_nurhom_mort_disease"
  }

  if (!("p_hosp_broad_season" %in% names(l_probs))) {
    l_probs$p_hosp_broad_season <- 1
  }

  all_params <- append(l_probs, vac_effect)
  all_params <- append(all_params, list(p_nursing = prop_nursing))
  with(all_params, {
    hosp_narrow <- p_hosp_inc_narrow * ve_hosp_narrow
    hosp_broad <- p_hosp_inc_broad * p_hosp_broad_season * ve_hosp_broad
    hosp <- hosp_narrow + hosp_broad
    ed_only <- hosp * (1 - p_ed_hosp) / p_ed_hosp
    ed_total <- hosp + ed_only
    hosp_icu <- hosp * p_hosp_icu
    hosp_nonicu <- hosp * (1 - p_hosp_icu)
    hosp_mort_narrow <- hosp_narrow * p_hosp_cfr_narrow
    hosp_mort_broad <- hosp_broad * p_hosp_cfr_broad
    hosp_mort <- hosp_mort_narrow + hosp_mort_broad
    hosp_surv_narrow <- hosp_narrow * (1 - p_hosp_cfr_narrow)
    hosp_surv_broad <- hosp_broad * (1 - p_hosp_cfr_broad)
    hosp_surv <- hosp_surv_narrow + hosp_surv_broad

    gp <- p_gp * ve_out_lower

    nma <- p_gp * ((1 - p_gp_visit) / p_gp_visit) * ve_non_medical

    if (settings$include_mortality_nursing == TRUE) {
      mort_nursing <- prop_nursing *
        p_nurhom_mort *
        p_nurhom_mort_disease *
        ve_hosp_narrow
    } else if (settings$include_mortality_nursing == FALSE) {
      mort_nursing <- 0
    }

    return(list(
      hosp_narrow = hosp_narrow * n,
      hosp_broad = hosp_broad * n,
      hosp = hosp * n,
      hosp_mort_narrow = hosp_mort_narrow * n,
      hosp_mort_broad = hosp_mort_broad * n,
      hosp_mort = hosp_mort * n,
      hosp_surv_narrow = hosp_surv_narrow * n,
      hosp_surv_broad = hosp_surv_broad * n,
      hosp_surv = hosp_surv * n,
      hosp_icu = hosp_icu * n,
      hosp_nonicu = hosp_nonicu * n,
      ed = ed_total * n,
      ed_only = ed_only * n,
      gp = gp * n,
      nursing_mort = mort_nursing * n,
      total_mort = (mort_nursing + hosp_mort) * n,
      nma = nma * n
    ))
  })
}

#' Load hospitalization probabilities for one disease
#'
#' @param settings settings (uses `hospitalization_year`, `min_age`, and
#'   `settings[[disease]]$hospitalization_narrow`, `$hospitalization_broad` and their
#'   `_exclude` counterparts)
#' @param disease the disease to load the definitions for: the name of its entry in the
#'   settings, `"flu"` or `"covid"`. The entry must exist in `settings` and hold both
#'   `hospitalization_narrow` and `hospitalization_broad`; otherwise this stops with an error.
#' @return long table of hospital admission and case-fatality probabilities by
#'   definition and age group for that disease (columns: disease, explanation, agegroup,
#'   category, param, age_start, age_end, nom, denom, distribution, reference, prob)
#' @export
load_hospitalizations <- function(settings, disease) {
  if (
    !is.character(disease) ||
      length(disease) != 1 ||
      is.null(settings[[disease]]) ||
      !all(
        c("hospitalization_narrow", "hospitalization_broad") %in%
          names(settings[[disease]])
      )
  ) {
    stop(
      "load_hospitalizations(): settings$",
      paste(disease, collapse = "/"),
      " must exist and hold hospitalization_narrow and hospitalization_broad ",
      "(use NA for a definition that is not modelled).",
      call. = FALSE
    )
  }

  data_import <- arrow::open_dataset(
    sources = "II.Data/hospitalization/probs"
  ) |>
    filter(year == settings$hospitalization_year, urgency == "total") |>
    select(
      age_min,
      age_max,
      icd,
      admissions,
      pop_size,
      mortality,
      starts_with("cat")
    ) |>
    collect()

  s <- settings[[disease]]
  tidy <- tibble(
    definition = c("narrow", "broad"),
    disease = disease,
    param_hosp = c("p_hosp_inc_narrow", "p_hosp_inc_broad"),
    param_mort = c("p_hosp_cfr_narrow", "p_hosp_cfr_broad"),
    outcome = c(s$hospitalization_narrow, s$hospitalization_broad),
    exclude = list(
      s$hospitalization_narrow_exclude,
      s$hospitalization_broad_exclude
    )
  ) |>
    mutate(
      data = purrr::map2(
        outcome,
        exclude,
        function(sel_outcome, sel_exclude, data_import) {
          if (is.na(sel_outcome)) {
            return(tibble(
              age_min = 0,
              age_max = 100,
              icd = NA,
              admissions = 0,
              mortality = 0,
              pop_size = 1
            ))
          } else if (sum(is.na(sel_exclude) > 0)) {
            data_import |>
              select(
                age_min,
                age_max,
                icd,
                admissions,
                mortality,
                pop_size,
                outcome = starts_with(stringr::str_c("cat_", sel_outcome))
              ) |>
              filter(outcome) |>
              select(1:6)
          } else {
            data_import |>
              select(
                age_min,
                age_max,
                icd,
                admissions,
                mortality,
                pop_size,
                outcome = starts_with(stringr::str_c("cat_", sel_outcome)),
                all_of(stringr::str_c("cat_", sel_exclude))
              ) |>
              filter(outcome, !if_any(starts_with("cat_"), ~ .x == TRUE)) |>
              select(1:6)
          }
        },
        data_import
      )
    ) |>
    tidyr::unnest(data) |>
    arrange(admissions) |>
    summarise(
      admissions = sum(admissions, na.rm = FALSE),
      mortality = sum(mortality, na.rm = FALSE),
      pop_size = last(pop_size),
      .by = c(
        "param_hosp",
        "param_mort",
        "definition",
        "disease",
        "outcome",
        "age_min",
        "age_max",
      )
    ) |>
    mutate(
      age_max = age_max - 1,
      outcome = if_else(is.na(outcome), "not included", outcome),
      mortality = if_else(is.nan(mortality), 0, mortality)
    ) |>
    filter(age_max >= settings$min_age)

  ret <- tidy |>
    mutate(
      denom_admissions = pop_size,
      denom_mortality = admissions,
      denom_mortality = if_else(denom_mortality == 0, 1, denom_mortality)
    ) |>
    tidyr::pivot_longer(cols = c("admissions", "mortality")) |>
    mutate(
      nom = value,
      denom = if_else(name == "admissions", denom_admissions, denom_mortality),
      distribution = "gamma",
      prob = nom / denom,
      agegroup = stringr::str_c(age_min, "-", age_max),
      explanation = stringr::str_c(
        "Hospital ",
        name,
        ", ",
        definition,
        " definition, outcome (",
        outcome,
        ")"
      ),
      category = "all",
      param = if_else(name == "admissions", param_hosp, param_mort),
      reference = "CBS",
      age_min = as.numeric(age_min),
    ) |>
    select(
      disease,
      explanation,
      agegroup,
      category,
      param,
      age_start = age_min,
      age_end = age_max,
      nom,
      denom,
      distribution,
      reference,
      prob
    )

  return(ret)
}

#' Run the per-disease half of one cohort cell
#'
#' @param spec the disease spec (`flu_dectree$spec()` / `covid_dectree$spec()`); supplies the
#'   adverse-event table, the parameter names and the status sets
#' @param month,year,age,risk_group cohort cell keys
#' @param vaccine_status the cohort's vaccination arm
#' @param population cell size (a count, not the population tibble)
#' @param prop_nursing proportion of the cell in a nursing home
#' @param probs prepped probabilities for this age
#' @param costs prepped costs for this age, ALREADY strategy-costed (a "vaccine" row appended,
#'   administration charged or zeroed) and not yet linked: [calc::link_costs()] is applied here
#' @param vac per-vaccine effectiveness schedule (the nested `<disease>_vac` cell)
#' @param ae per-vaccine adverse-event probabilities (the `<disease>_ae` cell)
#' @param dat raw model data for this disease
#' @param prep the full prepped-data object for this disease
#' @param probabilistic TRUE/FALSE
#' @param iter number of iterations
#' @param settings settings
#' @return the [calc_results()] tibble/list for this cohort cell and disease
#' @export
run_cell <- function(
  spec,
  month,
  year,
  age,
  risk_group,
  vaccine_status,
  population,
  prop_nursing,
  probs,
  costs,
  vac,
  ae,
  dat,
  prep,
  probabilistic,
  iter,
  settings
) {
  disease_costs <- calc$link_costs(costs, spec$ae)

  ve <- add_vaccine_effect(
    vaccine_status,
    vac,
    settings,
    protected = spec$status$protected,
    known = spec$status$known,
    age = age
  )

  tree <- run_tree(
    population,
    probs,
    ve,
    prop_nursing,
    settings,
    param_gp = spec$params$gp,
    param_nurhom_mort = spec$params$nurhom_mort
  )

  calc_results(
    current_month = month,
    current_year = year,
    age = age,
    risk_group = risk_group,
    tree = tree,
    costs = disease_costs,
    vaccine_status = vaccine_status,
    pop_size = population,
    probs = probs,
    vac_ae = ae,
    disease_dat = dat,
    disease_prep = prep,
    probabilistic = probabilistic,
    iter = iter,
    settings = settings,
    spec = spec,
    vaccinated = spec$status$vaccinated,
    known = spec$status$known_results
  )
}
