box::use(dplyr[...])
box::use(purrr[...])
box::use(IV.Functions / discounting)
box::use(IV.Functions / draws)

extract_core_helper <- function(model_run, columns) {
  model_run |>
    tidyr::hoist(.col = results, columns) |>
    select(
      strategy,
      year,
      month,
      age_cat,
      age,
      risk_group,
      population,
      vaccine_status,
      date,
      season,
      all_of(columns)
    )
}

extract_iterations_helper <- function(unnest_model_run, n_iter) {
  draws$as_long(draws$build(unnest_model_run, n_iter = n_iter))
}

prep_events_frame <- function(model_run) {
  extract_core_helper(model_run, "events") |>
    tidyr::unnest(events) |>
    rename(value = number)
}

prep_costs_frame <- function(model_run, settings) {
  ret <- extract_core_helper(model_run, "costs") |>
    tidyr::unnest(costs) |>
    select(
      strategy,
      year,
      month,
      age_cat,
      age,
      risk_group,
      population,
      vaccine_status,
      date,
      season,
      item = cost_item,
      value = total,
      cost_category,
      perspective_hc,
      perspective_soc
    ) |>
    mutate(discounted = FALSE)

  if (settings$indirect_medical != "exclude") {
    indirect_medical <- model_run |>
      extract_core_helper("indirect_medical") |>
      mutate(
        indirect_medical = map(
          indirect_medical,
          ~ tibble(
            item = "indirect medical costs",
            perspective_hc = FALSE,
            perspective_soc = TRUE,
            value = list(.x$indirect_med_costs),
            discounted = .x$discounted,
            cost_category = "indirect medical"
          )
        )
      ) |>
      tidyr::unnest(indirect_medical)
    ret <- bind_rows(ret, indirect_medical)
  }

  ret
}

prep_health_frame <- function(model_run) {
  qalys <- extract_core_helper(model_run, "health") |>
    tidyr::unnest(health) |>
    select(
      strategy,
      year,
      month,
      age_cat,
      age,
      risk_group,
      population,
      vaccine_status,
      date,
      season,
      item = event,
      value = total_qaly_loss
    ) |>
    mutate(discounted = FALSE, category = "qaly")

  mort_hosp <- extract_core_helper(model_run, "mortality_hosp") |>
    tidyr::unnest(mortality_hosp)

  mort_nursing <- extract_core_helper(model_run, "mortality_nursing") |>
    tidyr::unnest(mortality_nursing)

  mort <- bind_rows(mort_hosp, mort_nursing) |>
    tidyr::pivot_longer(
      cols = c("le", "disc_le", "qale", "disc_qale"),
      names_to = "category"
    ) |>
    rename(item = event) |>
    select(-number) |>
    mutate(
      discounted = stringr::str_sub(category, 1, 2) == "di",
      category = as.factor(if_else(
        stringr::str_detect(category, "qale"),
        "qale",
        "le"
      ))
    )

  bind_rows(qalys, mort)
}

costs_simplify_cols <- c(
  "strategy",
  "year",
  "month",
  "age_cat",
  "age",
  "risk_group",
  "population",
  "vaccine_status",
  "date",
  "season",
  "discounted",
  "perspective_hc",
  "perspective_soc"
)

health_simplify_cols <- c(
  "strategy",
  "year",
  "month",
  "age_cat",
  "age",
  "risk_group",
  "population",
  "vaccine_status",
  "date",
  "season",
  "discounted",
  "category"
)

simplify_as_long <- function(x) {
  draws$as_long(x) |> relocate("iter", .before = "value")
}

#' Discount simulation results by date
#'
#' @param x an `he_draws` object (results per simulation run) with a `date` column
#' @param ref_date reference date from which values are discounted
#' @param rate discount rate
#' @return an `he_draws` object with discounted values and `discounted = TRUE`
#' @export
discount_draws <- function(x, ref_date, rate) {
  factors <- discounting$discount_table(
    tibble::tibble(x$keys, value = 1),
    ref_date = ref_date,
    col_value = "value",
    rate = rate
  )
  draws$scale_rows(draws$set_keys(x, select(factors, -value)), factors$value)
}

#' Extract events as an `he_draws` object
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @return an `he_draws` object (see `IV.Functions/draws.R`)
#' @export
extract_events_draws <- function(model_run, n_iter) {
  draws$build(prep_events_frame(model_run), n_iter = n_iter)
}

#' Extract costs as an `he_draws` object
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @param settings settings
#' @param simplify when TRUE, sum over `item` and `cost_category`, as
#'   `extract_costs(simplify = TRUE)` does
#' @return an `he_draws` object (see `IV.Functions/draws.R`)
#' @export
extract_costs_draws <- function(model_run, n_iter, settings, simplify = FALSE) {
  d <- draws$build(prep_costs_frame(model_run, settings), n_iter = n_iter)
  if (simplify) draws$sum_by(d, by = costs_simplify_cols) else d
}

#' Extract health outcomes as an `he_draws` object
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @param simplify when TRUE, sum over `item`, as
#'   `extract_health(simplify = TRUE)` does
#' @return an `he_draws` object (see `IV.Functions/draws.R`)
#' @export
extract_health_draws <- function(model_run, n_iter, simplify = FALSE) {
  d <- draws$build(prep_health_frame(model_run), n_iter = n_iter)
  if (simplify) draws$sum_by(d, by = health_simplify_cols) else d
}

#' Columns that define a group when costs are simplified
#'
#' @return a character vector of column names
#' @export
costs_simplify_columns <- function() costs_simplify_cols

#' Columns that define a group when health outcomes are simplified
#'
#' @return a character vector of column names
#' @export
health_simplify_columns <- function() health_simplify_cols

#' Cost-effectiveness per simulation run from simplified costs and health outcomes
#'
#' @param costs_d simplified costs (`he_draws`)
#' @param health_d simplified health outcomes (`he_draws`)
#' @param settings settings
#' @param reference_name name of the comparator strategy (one only)
#' @param intervention_name name of the intervention strategy (one only)
#' @param perspective "healthcare" or "societal"
#' @param discount TRUE or FALSE
#' @return a table with one row per simulation run: `iter`, reference, intervention and
#'   incremental costs and QALYs
#' @export
ce_from_simplified_draws <- function(
  costs_d,
  health_d,
  settings,
  reference_name,
  intervention_name,
  perspective,
  discount
) {
  if (length(reference_name) != 1L || length(intervention_name) != 1L) {
    stop(
      "ce_from_simplified_draws() needs exactly one reference_name and exactly one ",
      "intervention_name, but got ",
      length(reference_name),
      " and ",
      length(intervention_name),
      ". Several strategies would be pooled into one group. Call it once per ",
      "comparison, as extract_cost_effectiveness() does."
    )
  }
  cat_col <- as.character(health_d$keys$category)
  disc_col <- health_d$keys$discounted
  qalys_morbidity <- draws$filter_keys(health_d, cat_col == "qaly" & !disc_col)
  qalys_mortality <- draws$filter_keys(health_d, cat_col == "qale" & disc_col)

  if (discount == TRUE) {
    start_date <- stringr::str_c(
      settings$start_year,
      "-",
      settings$start_month,
      "-",
      "01"
    )
    qalys_morbidity <- discount_draws(
      qalys_morbidity,
      start_date,
      settings$discount_rate$health
    )
    costs_d <- discount_draws(
      costs_d,
      start_date,
      settings$discount_rate$economic
    )
  }

  if (perspective == "societal") {
    costs_d <- draws$filter_keys(costs_d, costs_d$keys$perspective_soc == TRUE)
  } else if (perspective == "healthcare") {
    costs_d <- draws$filter_keys(costs_d, costs_d$keys$perspective_hc == TRUE)
  }

  qalys_inc <- draws$incremental(
    draws$bind(qalys_morbidity, qalys_mortality),
    reference_name,
    intervention_name
  )
  costs_inc <- draws$incremental(costs_d, reference_name, intervention_name)

  tibble(
    iter = seq_len(costs_inc$n_iter),
    reference_costs = colSums(costs_inc$reference),
    intervention_costs = colSums(costs_inc$intervention),
    incremental_costs = colSums(costs_inc$value),
    reference_qalys = colSums(qalys_inc$reference),
    intervention_qalys = colSums(qalys_inc$intervention),
    incremental_qalys = colSums(qalys_inc$value) * -1
  )
}

#' Summarise cost-effectiveness over simulation runs
#'
#' @param ce cost-effectiveness per simulation run, from [ce_from_simplified_draws()]
#' @return a one-row table of 24 summary columns plus `icer`
#' @export
ce_summarise_frame <- function(ce) {
  ce |>
    select(-iter) |>
    summarise(
      across(
        .cols = everything(),
        list(
          mean = ~ mean(.),
          median = ~ stats::median(.),
          cri_low = ~ stats::quantile(., .025),
          cri_high = ~ stats::quantile(., .975)
        )
      ),
      icer = incremental_costs_mean / incremental_qalys_mean
    )
}

#' Extract events
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @param settings settings
#' @param summarise TRUE to summarise over simulation runs, FALSE to keep every run
#' @return event counts per age group and event; one row per simulation run when
#'   summarise = FALSE, otherwise the mean, median and 95% credible interval
#' @export
extract_events <- function(model_run, n_iter, settings, summarise = TRUE) {
  d <- draws$build(prep_events_frame(model_run), n_iter = n_iter)

  if (summarise == TRUE) {
    draws$stats_by(d, by = names(d$keys))
  } else {
    draws$as_long(d)
  }
}

#' Extract costs
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @param settings settings
#' @param summarise TRUE to summarise over simulation runs (no output per run)
#' @param simplify TRUE to sum over cost items (output per run)
#' @return costs per age group, cost item and perspective; one row per simulation run
#'   when summarise = FALSE, otherwise the mean, median and 95% credible interval.
#'   With simplify = TRUE, rows are sorted by group.
#' @export
extract_costs <- function(
  model_run,
  n_iter,
  settings,
  summarise = TRUE,
  simplify = FALSE
) {
  if (summarise && simplify) {
    stop("summarise and simplify cannot both be TRUE.")
  }

  d <- draws$build(prep_costs_frame(model_run, settings), n_iter = n_iter)

  if (summarise) {
    draws$stats_rowwise(d)
  } else if (simplify) {
    simplify_as_long(draws$sum_by(d, by = costs_simplify_cols))
  } else {
    draws$as_long(d)
  }
}

#' Extract health outcomes
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @param settings settings
#' @param summarise TRUE to summarise over simulation runs (no output per run)
#' @param simplify TRUE to sum over items (output per run)
#' @return QALYs lost to morbidity and (discounted) quality-adjusted life expectancy lost
#'   to mortality, per age group. summarise and simplify cannot both be TRUE.
#'   With simplify = TRUE, rows are sorted by group.
#' @export
extract_health <- function(
  model_run,
  n_iter,
  settings,
  summarise = TRUE,
  simplify = FALSE
) {
  if (summarise && simplify) {
    stop("summarise and simplify cannot both be TRUE.")
  }

  d <- draws$build(prep_health_frame(model_run), n_iter = n_iter)

  if (summarise) {
    draws$stats_rowwise(d)
  } else if (simplify) {
    simplify_as_long(draws$sum_by(d, by = health_simplify_cols))
  } else {
    draws$as_long(d)
  }
}

#' Add incremental results
#'
#' @param extracted_data output of an extract_ function with summarise = FALSE
#' @param reference_name name of the reference strategy
#' @param intervention_name name of the intervention strategy
#' @return a table with the reference and intervention totals per group and their
#'   difference in a `value` column. Stops if `extracted_data` is summarised
#' @export
add_incremental <- function(
  extracted_data,
  reference_name = "no_vaccine",
  intervention_name
) {
  if ((is.null(extracted_data$value))) {
    stop(
      "extracted_data is summarised; extract it again with summarise = FALSE."
    )
  }

  join_columns <- colnames(select(
    extracted_data,
    -strategy,
    -value,
    -population,
    -vaccine_status
  ))
  join_columns_syms <- rlang::syms(join_columns)

  res_reference <- extracted_data |>
    filter(strategy == reference_name) |>
    rename(reference = value) |>
    group_by(!!!join_columns_syms) |>
    summarise(
      reference = sum(reference),
      reference_name = reference_name,
      .groups = "drop"
    )

  res_intervention <- extracted_data |>
    filter(strategy == intervention_name) |>
    rename(intervention = value) |>
    group_by(!!!join_columns_syms) |>
    summarise(
      intervention = sum(intervention),
      intervention_name = intervention_name,
      .groups = "drop"
    )

  combined <- full_join(res_reference, res_intervention, by = join_columns) |>
    mutate(value = intervention - reference)

  return(combined)
}

#' Extract cost-effectiveness results
#'
#' @param model_run model results (output of run())
#' @param n_iter number of simulation runs
#' @param settings settings
#' @param reference_name name of the reference strategy; one name, or one per intervention
#' @param intervention_name name of the intervention strategy, or several names; each is
#'   compared with the reference separately
#' @param perspective "healthcare" or "societal"
#' @param discount TRUE or FALSE, whether to discount the results
#' @param summarise TRUE to summarise over simulation runs (no output per run)
#' @param results_col name(s) of the column(s) of `model_run` that hold the results.
#'   One name (default `"results"`): that column is used, after renaming it to `results`
#'   if needed; this fails if `model_run` already has a different `results` column.
#'   Several names: the combined influenza and COVID-19 analysis. The vector must be named,
#'   with the names giving the disease labels in the `disease` column (e.g.
#'   `c(Influenza = "flu_results", "COVID-19" = "covid_results")`), without duplicates, and
#'   every column must exist in `model_run`. Each disease is extracted and simplified
#'   separately, the diseases are added up in the order of `results_col`, and only then are
#'   reference and intervention compared.
#' @return reference, intervention and incremental costs and QALYs per simulation run,
#'   plus the ICER when summarise = TRUE. For a single intervention there are no
#'   `reference` and `intervention` columns; for several interventions these two columns
#'   come first and identify the comparison
#' @export
extract_cost_effectiveness <- function(
  model_run,
  n_iter,
  settings,
  reference_name = "no_vaccine",
  intervention_name,
  perspective = "societal",
  discount = TRUE,
  summarise = FALSE,
  results_col = "results"
) {
  if (!is.character(results_col) || length(results_col) < 1L) {
    stop(
      "extract_cost_effectiveness(): `results_col` must be a character vector of column names."
    )
  }
  if (anyNA(results_col) || anyDuplicated(results_col)) {
    stop(
      "extract_cost_effectiveness(): `results_col` has missing or duplicated column names (",
      paste(results_col, collapse = ", "),
      ")."
    )
  }
  missing_cols <- setdiff(results_col, names(model_run))
  if (length(missing_cols) > 0L) {
    stop(
      "extract_cost_effectiveness(): these `results_col` columns are not in model_run: ",
      paste(missing_cols, collapse = ", "),
      "."
    )
  }

  if (length(results_col) == 1L) {
    if (results_col != "results") {
      if ("results" %in% names(model_run)) {
        stop(
          "extract_cost_effectiveness(): model_run already has a `results` column, so `",
          results_col,
          "` cannot be renamed to it. Drop or rename the existing `results` column ",
          "first, or pass results_col = \"results\"."
        )
      }
      model_run <- rename(model_run, results = all_of(results_col))
    }
    costs_d <- extract_costs_draws(model_run, n_iter, settings, simplify = TRUE)
    health_d <- extract_health_draws(model_run, n_iter, simplify = TRUE)
  } else {
    disease_labels <- names(results_col)
    if (
      is.null(disease_labels) ||
        anyNA(disease_labels) ||
        any(disease_labels == "") ||
        anyDuplicated(disease_labels)
    ) {
      stop(
        "extract_cost_effectiveness(): with several `results_col` the vector must be named ",
        "with unique, non-empty disease labels (used in the `disease` column), e.g. ",
        "c(Influenza = \"flu_results\", `COVID-19` = \"covid_results\")."
      )
    }
    as_results <- function(col) {
      if (col == "results") {
        return(model_run)
      }
      if ("results" %in% names(model_run)) {
        model_run <- select(model_run, -"results")
      }
      rename(model_run, results = all_of(col))
    }
    combine <- function(extract_one, by_cols) {
      parts <- lapply(seq_along(results_col), function(i) {
        draws$mutate_keys(
          extract_one(as_results(results_col[[i]])),
          disease = disease_labels[[i]]
        )
      })
      draws$sum_by(do.call(draws$bind, parts), by = by_cols)
    }

    health_d <- combine(
      function(mr) extract_health_draws(mr, n_iter, simplify = TRUE),
      by_cols = health_simplify_cols
    )
    costs_d <- combine(
      function(mr) extract_costs_draws(mr, n_iter, settings, simplify = TRUE),
      by_cols = costs_simplify_cols
    )
  }

  one_pair <- function(reference, intervention) {
    ce <- ce_from_simplified_draws(
      costs_d = costs_d,
      health_d = health_d,
      settings = settings,
      reference_name = reference,
      intervention_name = intervention,
      perspective = perspective,
      discount = discount
    )
    if (summarise == TRUE) {
      ce_summarise_frame(ce)
    } else {
      ce
    }
  }

  if (length(reference_name) == 1L && length(intervention_name) == 1L) {
    return(one_pair(reference_name, intervention_name))
  }

  tibble(reference = reference_name, intervention = intervention_name) |>
    mutate(ce = purrr::map2(reference, intervention, one_pair)) |>
    tidyr::unnest(ce)
}
