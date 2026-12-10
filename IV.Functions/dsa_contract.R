.dsa_disease_fields <- c(
  "name",
  "ae_spec",
  "ve_outcomes",
  "prep_vac",
  "stack_vac"
)
.dsa_model_fields <- c("diseases", "run", "results_col", "calibration_vaccines")
.prep_vac_formals <- c(
  "dat",
  "settings",
  "multiplier_vac",
  "multiplier_outcome",
  "multiplier"
)
.run_formals <- c("preps", "vac", "population", "data", "settings", "iter")

#' Build a DSA disease adapter
#'
#' @param name one lower-case word, e.g. `"flu"`. Prefixes the scenario-table columns
#'   (`<name>_prep`, `<name>_multiplier_vac`, `<name>_multiplier_outcome`,
#'   `<name>_multiplier`, `<name>_vac_data`) and indexes `settings[[name]]` and
#'   `data[[name]]`
#' @param ae_spec the disease spec's adverse-event table, `<module>$spec()$ae`
#' @param ve_outcomes the vaccine-effectiveness outcomes the DSA varies, in row order
#' @param prep_vac `function(dat, settings, multiplier_vac, multiplier_outcome, multiplier)`
#'   returning deterministic vaccine data (`probabilistic = FALSE`, `iter = 1`)
#' @param stack_vac `function(vac_list)` stacking n deterministic vaccine-data objects
#' @return the adapter list, invisibly
#' @export
new_dsa_disease <- function(name, ae_spec, ve_outcomes, prep_vac, stack_vac) {
  validate_dsa_disease(list(
    name = name,
    ae_spec = ae_spec,
    ve_outcomes = ve_outcomes,
    prep_vac = prep_vac,
    stack_vac = stack_vac
  ))
}

#' Validate a DSA disease adapter
#'
#' @param x a list built by [new_dsa_disease()]
#' @return `x`, invisibly
#' @export
validate_dsa_disease <- function(x) {
  if (!is.list(x) || !identical(sort(names(x)), sort(.dsa_disease_fields))) {
    stop(
      "validate_dsa_disease(): a DSA disease is a list with exactly the fields ",
      paste(.dsa_disease_fields, collapse = ", "),
      "; got ",
      paste(names(x), collapse = ", "),
      "."
    )
  }
  if (
    !is.character(x$name) ||
      length(x$name) != 1L ||
      is.na(x$name) ||
      !grepl("^[a-z][a-z0-9]*$", x$name)
  ) {
    stop(
      "validate_dsa_disease(): `name` must be one lower-case word such as \"flu\". It ",
      "prefixes the scenario-table columns and indexes settings[[name]] and data[[name]]."
    )
  }
  if (
    !is.data.frame(x$ae_spec) ||
      !all(c("cost_link", "cost_item") %in% names(x$ae_spec))
  ) {
    stop(
      "validate_dsa_disease(",
      x$name,
      "): `ae_spec` must be the disease spec's ",
      "adverse-event table (<module>$spec()$ae), with `cost_link` and `cost_item`."
    )
  }
  if (
    !is.character(x$ve_outcomes) ||
      length(x$ve_outcomes) == 0L ||
      anyNA(x$ve_outcomes) ||
      anyDuplicated(x$ve_outcomes) > 0L
  ) {
    stop(
      "validate_dsa_disease(",
      x$name,
      "): `ve_outcomes` must be a non-empty character ",
      "vector without NA or duplicates."
    )
  }
  if (
    !is.function(x$prep_vac) ||
      !identical(names(formals(x$prep_vac)), .prep_vac_formals)
  ) {
    stop(
      "validate_dsa_disease(",
      x$name,
      "): `prep_vac` must be a function(",
      paste(.prep_vac_formals, collapse = ", "),
      ")."
    )
  }
  if (!is.function(x$stack_vac) || length(formals(x$stack_vac)) != 1L) {
    stop(
      "validate_dsa_disease(",
      x$name,
      "): `stack_vac` must be a function of one ",
      "argument, the list of vaccine-data objects to stack."
    )
  }
  invisible(x)
}

#' Build a DSA model adapter
#'
#' @param diseases named list of one or two DSA diseases ([new_dsa_disease()]), each named
#'   by its own `name`. The order fixes the RNG order of `dsa$prep_dsa()` and the row order
#'   of its table
#' @param run `function(preps, vac, population, data, settings, iter)`: the model run on
#'   already-prepped (stacked) inputs, returning a model run carrying `results_col`
#' @param results_col the results column(s) for `extraction$extract_cost_effectiveness()`;
#'   several must be named by disease label, as that function requires
#' @param calibration_vaccines the vaccines whose effectiveness enters every model run
#'   whatever the cohort holds, because `run` backs them out of the observed incidence (the
#'   no-vaccination calibration). `dsa`'s Rule D never drops their rows. Default: none
#' @return the adapter list, invisibly
#' @export
new_dsa_model <- function(
  diseases,
  run,
  results_col,
  calibration_vaccines = character(0)
) {
  validate_dsa_model(list(
    diseases = diseases,
    run = run,
    results_col = results_col,
    calibration_vaccines = calibration_vaccines
  ))
}

#' Validate a DSA model adapter
#'
#' @param x a list built by [new_dsa_model()]
#' @return `x`, invisibly
#' @export
validate_dsa_model <- function(x) {
  if (!is.list(x) || !identical(sort(names(x)), sort(.dsa_model_fields))) {
    stop(
      "validate_dsa_model(): a DSA model is a list with exactly the fields ",
      paste(.dsa_model_fields, collapse = ", "),
      "."
    )
  }
  d <- x$diseases
  if (!is.list(d) || length(d) < 1L || length(d) > 2L) {
    stop(
      "validate_dsa_model(): `diseases` must hold one or two DSA diseases. The ",
      "shared-parameter rule is defined for a pair; see this module's header."
    )
  }
  for (one in d) {
    validate_dsa_disease(one)
  }
  own <- vapply(d, function(one) one$name, character(1), USE.NAMES = FALSE)
  if (is.null(names(d)) || !identical(names(d), own)) {
    stop(
      "validate_dsa_model(): `diseases` must be named by each disease's own name; got ",
      "names ",
      paste(names(d), collapse = ", "),
      " for diseases ",
      paste(own, collapse = ", "),
      "."
    )
  }
  if (anyDuplicated(own) > 0L) {
    stop("validate_dsa_model(): a disease appears twice in `diseases`.")
  }
  if (!is.function(x$run) || !identical(names(formals(x$run)), .run_formals)) {
    stop(
      "validate_dsa_model(): `run` must be a function(",
      paste(.run_formals, collapse = ", "),
      ")."
    )
  }
  rc <- x$results_col
  if (
    !is.character(rc) || length(rc) < 1L || anyNA(rc) || anyDuplicated(rc) > 0L
  ) {
    stop(
      "validate_dsa_model(): `results_col` must name one or more distinct columns."
    )
  }
  if (
    length(rc) > 1L &&
      (is.null(names(rc)) ||
        any(names(rc) == "") ||
        anyDuplicated(names(rc)) > 0L)
  ) {
    stop(
      "validate_dsa_model(): several `results_col` must be named by unique disease ",
      "labels, e.g. c(Influenza = \"flu_results\", `COVID-19` = \"covid_results\")."
    )
  }
  cv <- x$calibration_vaccines
  if (!is.character(cv) || anyNA(cv)) {
    stop(
      "validate_dsa_model(): `calibration_vaccines` must be a character vector of ",
      "vaccine names (character(0) for none)."
    )
  }
  invisible(x)
}
