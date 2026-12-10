box::use(foreach[...])
box::use(dplyr[...])
box::use(purrr[...])
box::use(furrr[...])
box::use(future[...])
box::use(IV.Functions / prep)
box::use(IV.Functions / utilities)
box::use(IV.Functions / calc)
box::use(IV.Functions / extraction)
box::use(IV.Functions / vaccine)
box::use(IV.Functions / dsa_contract)

.dsa_furrr_options <- function() {
  furrr_options(
    globals = FALSE,
    packages = NULL,
    seed = FALSE
  )
}

#' Build the DSA scenario table for one analysis
#'
#' @param model a DSA model (`dsa_contract$new_dsa_model()`), e.g. `combi_pipeline$dsa_model()`
#' @param data named list of raw model data, one element per disease of `model`, e.g.
#'   `list(flu = flu_dat, covid = covid_dat)`
#' @param population the cohort, with BOTH the reference and the intervention strategy.
#'   Stored on every row for [run_dsa()]; nothing here reads it
#' @param settings settings list; `settings[[<disease>]]$vaccines` supplies the VE rows
#' @param variation a number (`0.2` for ±20%) or the string `"CrI"`
#' @param iter_cri iterations of the probabilistic prep the CrI bounds are percentiles of.
#'   Match it to the PSA `iter`, stated as a literal in the run script
#' @return tibble, one row per scenario: category, disease, param, offset, `<d>_prep` per
#'   disease, `<d>_multiplier_vac` / `_outcome` / `<d>_multiplier` per disease, variation,
#'   direction, population, `<d>_vac_data` per disease
#' @export
prep_dsa <- function(
  model,
  data,
  population,
  settings,
  variation = .2,
  iter_cri = 1000
) {
  dsa_contract$validate_dsa_model(model)
  diseases <- names(model$diseases)
  .require_disease_inputs(data, settings, diseases, "prep_dsa()")
  bound <- .dsa_bounds(variation, "prep_dsa()")

  base <- map(set_names(diseases), function(d) {
    prep$prep_data(data[[d]], settings, probabilistic = FALSE, iter = 1)
  })
  qol <- map(set_names(diseases), function(d) {
    utilities$prep_qol(data[[d]]$qol, FALSE, 1)
  })
  prob <- map(set_names(diseases), function(d) {
    if (identical(bound$mode, "CrI")) {
      prep$prep_data(data[[d]], settings, probabilistic = TRUE, iter = iter_cri)
    } else {
      NA
    }
  })

  cri <- map(set_names(diseases), function(d) {
    list(
      probs = .cri_names(data[[d]]$probs, "param", bound$mode),
      costs = .cri_names(data[[d]]$costs, "cost_item", bound$mode)
    )
  })

  params <- bind_rows(
    .dsa_rows_probs(diseases, base, prob, cri, bound),
    .dsa_rows_costs(diseases, model, data, base, prob, cri, bound),
    .dsa_rows_outcomes(diseases, data, base, prob, qol, bound, settings),
    .dsa_rows_productivity(diseases, base, bound)
  )
  ve <- .dsa_rows_ve(diseases, model, settings, base, bound)

  for (d in diseases) {
    params[[paste0(d, "_multiplier_vac")]] <- NA
    params[[paste0(d, "_multiplier_outcome")]] <- NA
    params[[paste0(d, "_multiplier")]] <- if (ve$banded) list(NA_real_) else NA
  }

  out <- bind_rows(
    .dsa_base_row(diseases, base, ve$banded),
    bind_rows(params, ve$rows)
  ) |>
    mutate(population = list(population))

  for (d in diseases) {
    out[[paste0(d, "_vac_data")]] <- .vac_data_by_multiplier(
      out[[paste0(d, "_multiplier_vac")]],
      out[[paste0(d, "_multiplier_outcome")]],
      out[[paste0(d, "_multiplier")]],
      function(mv, mo, m) {
        model$diseases[[d]]$prep_vac(data[[d]], settings, mv, mo, m)
      }
    )
  }
  out
}

.dsa_bounds <- function(variation, where) {
  if (is.double(variation)) {
    label <- stringr::str_c(variation * 100, "% increase and decrease")
    list(
      mode = "pm",
      pm_offsets = c(1 - variation, 1 + variation),
      pm_label = label,
      vac_label = label
    )
  } else if (identical(variation, "CrI")) {
    list(
      mode = "CrI",
      pm_offsets = c(0.8, 1.2),
      pm_label = "20% increase and decrease",
      vac_label = "CrI"
    )
  } else {
    stop(
      where,
      ": `variation` must be a number (e.g. 0.2) or the string \"CrI\", not ",
      deparse(variation)
    )
  }
}

.cri_names <- function(tbl, col, mode) {
  if (!identical(mode, "CrI")) {
    return(character(0))
  }
  unique(filter(tbl, distribution != "none")[[col]])
}

.dsa_all_label <- function(diseases) {
  if (length(diseases) == 2L) "both" else diseases[[1]]
}

.dsa_arm <- function(d) paste0("prep_dsa(", d, ")")

.with_base_preps <- function(rows, diseases, base) {
  for (d in diseases) {
    rows[[.prep_col(d)]] <- rep(list(base[[d]]), nrow(rows))
  }
  rows
}

.dsa_rows_probs <- function(diseases, base, prob, cri, bound) {
  bind_rows(map(diseases, function(d) {
    params <- .dsa_probs_params(
      base[[d]],
      base[[d]]$probs[[1]] |> pull(param),
      .dsa_arm(d)
    )
    rows <- .dsa_bound_rows(
      params,
      cri[[d]]$probs,
      bound$pm_offsets,
      bound$pm_label
    ) |>
      mutate(disease = d, category = "probs")
    rows[[.prep_col(d)]] <- pmap(
      list(rows$param, rows$offset),
      calc_dsa_probs,
      base[[d]],
      prob[[d]]
    )
    rows$offset <- as.character(rows$offset)
    .with_base_preps(rows, setdiff(diseases, d), base)
  }))
}

.dsa_rows_costs <- function(diseases, model, data, base, prob, cri, bound) {
  per <- map(set_names(diseases), function(d) {
    params <- .dsa_cost_params(
      base[[d]]$costs[[1]],
      model$diseases[[d]]$ae_spec,
      .dsa_arm(d)
    )
    rows <- .dsa_bound_rows(
      params,
      cri[[d]]$costs,
      bound$pm_offsets,
      bound$pm_label
    ) |>
      mutate(category = "costs")
    rows[[paste0(d, "_data")]] <- pmap(
      list(rows$param, rows$offset),
      calc_dsa_costs,
      base[[d]],
      prob[[d]]
    )
    rows$offset <- as.character(rows$offset)
    rows[[d]] <- map2_dbl(
      rows[[paste0(d, "_data")]],
      rows$param,
      function(x, p) {
        x$costs[[1]] |>
          filter(cost_item == p) |>
          pull(cost) |>
          unlist()
      }
    )
    rows
  })
  shared <- if (length(diseases) == 2L) {
    .shared_cost_items(data[[diseases[[1]]]]$costs, data[[diseases[[2]]]]$costs)
  } else {
    character(0)
  }
  .dsa_compose_costs(per, base, shared)
}

.dsa_compose_costs <- function(per, base, shared) {
  diseases <- names(per)
  keys <- c("param", "offset", "variation", "direction", "category")
  joined <- Reduce(
    function(acc, x) full_join(acc, x, by = keys),
    rev(unname(per))
  )
  out <- joined |>
    mutate(
      is_shared = if_all(all_of(diseases), ~ !is.na(.x)) & param %in% shared
    ) |>
    tidyr::pivot_longer(
      all_of(diseases),
      names_to = "disease",
      values_to = "value",
      values_drop_na = TRUE
    ) |>
    filter(!(is_shared & disease != diseases[[1]])) |>
    mutate(disease = if_else(is_shared, "both", disease))
  for (d in diseases) {
    out[[.prep_col(d)]] <- if_else(
      out$disease %in% c(d, "both"),
      out[[paste0(d, "_data")]],
      list(base[[d]])
    )
  }
  select(
    out,
    category,
    param,
    offset,
    variation,
    direction,
    disease,
    all_of(.prep_col(diseases))
  )
}

.dsa_rows_outcomes <- function(
  diseases,
  data,
  base,
  prob,
  qol,
  bound,
  settings
) {
  vals <- map(set_names(diseases), function(d) {
    data[[d]]$outcomes |>
      .drop_zero_outcomes(.dsa_arm(d)) |>
      select(category, item, start_age, end_age, mean, sd, distribution)
  })
  cri_items <- map(vals, .outc_cri_items, bound$mode)
  shared <- if (length(diseases) == 2L) {
    .shared_outcome_items(vals[[1]], vals[[2]])
  } else {
    tibble::tibble(category = character(0), item = character(0))
  }
  with_bounds <- function(items, cri) {
    .dsa_bound_expand(
      items,
      .rows_in(items, cri),
      bound$pm_offsets,
      bound$pm_label
    )
  }
  blocks <- c(
    list(.dsa_outc_rows(
      with_bounds(shared, cri_items[[1]]),
      diseases,
      "both",
      base,
      prob,
      qol,
      settings
    )),
    map(diseases, function(d) {
      own <- vals[[d]] |>
        distinct(category, item) |>
        anti_join(shared, by = c("category", "item"))
      .dsa_outc_rows(
        with_bounds(own, cri_items[[d]]),
        d,
        d,
        base,
        prob,
        qol,
        settings
      )
    })
  )
  bind_rows(blocks) |>
    mutate(param = stringr::str_c(outcome_cat, " | ", param)) |>
    select(-outcome_cat)
}

.outc_cri_items <- function(vals, mode) {
  if (!identical(mode, "CrI")) {
    return(tibble::tibble(category = character(0), item = character(0)))
  }
  vals |>
    group_by(category, item) |>
    summarise(all_cri = all(distribution != "none"), .groups = "drop") |>
    filter(all_cri) |>
    select(category, item)
}

.dsa_outc_rows <- function(items_df, vary, label, base, prob, qol, settings) {
  diseases <- names(base)
  if (nrow(items_df) == 0L) {
    out <- tibble::tibble(
      category = character(0),
      outcome_cat = character(0),
      param = character(0),
      offset = character(0),
      variation = character(0),
      direction = character(0),
      disease = character(0)
    )
    for (d in diseases) {
      out[[.prep_col(d)]] <- list()
    }
    return(out)
  }
  out <- items_df |>
    rename(outcome_cat = category, param = item) |>
    mutate(category = "outcomes")
  for (d in diseases) {
    out[[.prep_col(d)]] <- if (d %in% vary) {
      pmap(
        list(out$param, out$outcome_cat, out$offset),
        calc_dsa_outc,
        base[[d]],
        prob[[d]]
      ) |>
        map2(out$param, .recalc_le_if_needed, qol[[d]], 1, settings)
    } else {
      rep(list(base[[d]]), nrow(out))
    }
  }
  out |>
    mutate(disease = label, offset = as.character(offset)) |>
    select(
      category,
      outcome_cat,
      param,
      offset,
      variation,
      direction,
      disease,
      all_of(.prep_col(diseases))
    )
}

.dsa_rows_productivity <- function(diseases, base, bound) {
  first <- base[[diseases[[1]]]]$productivity
  for (d in diseases[-1]) {
    if (!identical(base[[d]]$productivity, first)) {
      stop(
        "prep_dsa(): the productivity inputs of ",
        diseases[[1]],
        " and ",
        d,
        " differ. Productivity is varied once for every disease of an analysis (one ",
        "tornado bar), which holds only for identical inputs."
      )
    }
  }
  dsa_prod <- .dsa_bound_rows(
    .dsa_prod_params(first[[1]]),
    character(0),
    bound$pm_offsets,
    bound$pm_label
  ) |>
    mutate(category = "productivity")
  for (d in diseases) {
    dsa_prod[[.prep_col(d)]] <- pmap(
      list(dsa_prod$param, dsa_prod$offset),
      calc_dsa_productivity,
      base[[d]]
    )
  }
  dsa_prod |>
    mutate(offset = as.character(offset), disease = .dsa_all_label(diseases))
}

.dsa_rows_ve <- function(diseases, model, settings, base, bound) {
  mult_cols <- function(d) {
    paste0(d, c("_multiplier_vac", "_multiplier_outcome", "_multiplier"))
  }
  cols_for <- function(d, vac_name, outcome, multiplier, other_mult) {
    cols <- list(disease = d, category = "vaccine effectiveness")
    for (o in diseases) {
      m <- mult_cols(o)
      if (o == d) {
        cols[[m[1]]] <- vac_name
        cols[[m[2]]] <- outcome
        cols[[m[3]]] <- multiplier
      } else {
        cols[[m[1]]] <- NA_character_
        cols[[m[2]]] <- NA_character_
        cols[[m[3]]] <- other_mult
      }
    }
    cols
  }

  banded <- FALSE
  if (identical(bound$mode, "CrI")) {
    cri <- map(set_names(diseases), function(d) {
      calc_vac_cri_offsets(
        settings[[d]]$vaccines,
        model$diseases[[d]]$ve_outcomes
      )
    })
    banded <- any(vapply(
      cri,
      function(x) is.list(x$multiplier_low),
      logical(1)
    ))
    na_mult <- NA_real_
    if (banded) {
      cri <- map(cri, .as_list_multipliers)
      na_mult <- list(NA_real_)
    }
    rows <- bind_rows(map(diseases, function(d) {
      if (nrow(cri[[d]]) == 0L) {
        return(NULL)
      }
      long <- tidyr::pivot_longer(
        cri[[d]],
        c(multiplier_low, multiplier_high),
        names_to = "direction",
        values_to = "m"
      )
      cols <- cols_for(d, long$vac_name, long$outcome, long$m, na_mult)
      cols$direction <- stringr::str_remove(long$direction, "^multiplier_")
      tibble::tibble(!!!cols)
    }))
    if (nrow(rows) == 0L) {
      return(list(rows = NULL, banded = banded))
    }
    rows$offset <- if (banded) {
      .vac_offset_chr(.own_disease_values(rows, "_multiplier"))
    } else {
      as.character(unlist(.own_disease_values(rows, "_multiplier")))
    }
  } else {
    rows <- bind_rows(map(diseases, function(d) {
      pairs <- .vac_varied_pairs(
        settings[[d]]$vaccines,
        model$diseases[[d]]$ve_outcomes
      )
      if (nrow(pairs) == 0L) {
        return(NULL)
      }
      tibble::tibble(
        !!!cols_for(
          d,
          pairs$vac_name,
          pairs$outcome,
          list(bound$pm_offsets),
          list(NA)
        )
      )
    }))
    if (nrow(rows) == 0L) {
      return(list(rows = NULL, banded = banded))
    }
    rows <- tidyr::unnest(rows, all_of(paste0(diseases, "_multiplier")))
    multiplier <- unlist(.own_disease_values(rows, "_multiplier"))
    rows$offset <- multiplier
    rows$direction <- if_else(multiplier < 1, "low", "high")
  }
  rows$param <- stringr::str_c(
    rows$category,
    "(",
    unlist(.own_disease_values(rows, "_multiplier_vac")),
    ") | ",
    unlist(.own_disease_values(rows, "_multiplier_outcome"))
  )
  rows$variation <- bound$vac_label
  rows$offset <- as.character(rows$offset)
  list(rows = .with_base_preps(rows, diseases, base), banded = banded)
}

.own_disease_values <- function(rows, suffix) {
  out <- vector("list", nrow(rows))
  for (d in unique(rows$disease)) {
    i <- which(rows$disease == d)
    out[i] <- as.list(rows[[paste0(d, suffix)]][i])
  }
  out
}

.dsa_base_row <- function(diseases, base, banded) {
  cols <- list(
    category = "base_case",
    disease = .dsa_all_label(diseases),
    param = "base_case",
    offset = as.character(1)
  )
  for (d in diseases) {
    cols[[.prep_col(d)]] <- list(base[[d]])
  }
  for (d in diseases) {
    cols[[paste0(d, "_multiplier_vac")]] <- NA
    cols[[paste0(d, "_multiplier_outcome")]] <- NA
    cols[[paste0(d, "_multiplier")]] <- if (banded) list(NA_real_) else NA
  }
  cols$variation <- "base case"
  cols$direction <- "base case"
  tibble::tibble(!!!cols)
}

.vac_data_by_multiplier <- function(
  multiplier_vac,
  multiplier_outcome,
  multiplier,
  build
) {
  n <- length(multiplier)
  out <- vector("list", n)
  seen_args <- list()
  seen_val <- list()

  for (i in seq_len(n)) {
    args <- list(multiplier_vac[[i]], multiplier_outcome[[i]], multiplier[[i]])
    hit <- 0L
    for (j in seq_along(seen_args)) {
      if (identical(seen_args[[j]], args)) {
        hit <- j
        break
      }
    }
    if (hit == 0L) {
      seen_args[[length(seen_args) + 1L]] <- args
      seen_val[[length(seen_val) + 1L]] <- build(
        args[[1]],
        args[[2]],
        args[[3]]
      )
      hit <- length(seen_args)
    }
    out[[i]] <- seen_val[[hit]]
  }

  out
}

.run_dsa_batch <- function(
  tbl,
  model,
  data,
  settings,
  reference_name,
  intervention_name
) {
  n <- nrow(tbl)
  diseases <- names(model$diseases)

  preps <- map(set_names(diseases), function(d) {
    prep$stack_preps(tbl[[.prep_col(d)]], arg = .prep_col(d))
  })
  vac <- map(set_names(diseases), function(d) {
    model$diseases[[d]]$stack_vac(tbl[[paste0(d, "_vac_data")]])
  })

  n_varying <- sum(map_dbl(preps, function(p) {
    sum(attr(p, "stack_varies")$n_cells_varying)
  })) +
    sum(map_dbl(vac, function(v) attr(v, "stack_varies")))
  if (n > 1L && n_varying == 0L) {
    stop(
      "run_dsa(): none of the ",
      n,
      " scenarios in this batch changes any model input, so all of them would ",
      "give the base case. The scenario table is wrong."
    )
  }

  divides <- function(a, b) a > 1L && b > 1L && (a %% b == 0L || b %% a == 0L)
  n_years <- as.integer(settings$n_years %||% 0L)
  if (n > 1L && (divides(12L, n) || divides(n_years, n))) {
    warning(
      "run_dsa(): n = ",
      n,
      " divides a length in the model data ",
      "(12 months, or n_years = ",
      settings$n_years,
      "). A vector of length ",
      n,
      " of the wrong size could then go unnoticed. The checks below still apply to this run, ",
      "but use a number of scenarios that divides neither."
    )
  }

  population <- tbl$population[[1L]]
  same_pop <- vapply(tbl$population, identical, logical(1), population)
  if (!all(same_pop)) {
    stop(
      "run_dsa(): scenario ",
      which(!same_pop)[1],
      " has a different population from the first scenario. One model run cannot cover two ",
      "cohorts; run those scenarios in separate calls."
    )
  }

  model_run <- model$run(
    preps = preps,
    vac = vac,
    population = population,
    data = data,
    settings = settings,
    iter = n
  )

  res <- extraction$extract_cost_effectiveness(
    model_run,
    n,
    settings,
    reference_name = reference_name,
    intervention_name = intervention_name,
    summarise = FALSE,
    results_col = model$results_col
  )

  if (!identical(res$iter, seq_len(n))) {
    stop(
      "run_dsa(): the extracted results are not numbered 1 to ",
      n,
      ", so the results cannot be matched to the scenarios."
    )
  }
  if (nrow(res) != n) {
    stop(
      "run_dsa(): extraction returned ",
      nrow(res),
      " rows for ",
      n,
      " scenarios. This step needs summarise = FALSE; summarise = TRUE averages ",
      "over the scenarios."
    )
  }

  inc_c <- unname(res$incremental_costs)
  inc_q <- unname(res$incremental_qalys)

  tbl |>
    select(-all_of(paste0(diseases, "_vac_data"))) |>
    mutate(
      icer = inc_c / inc_q,
      incremental_costs = inc_c,
      incremental_qalys = inc_q
    )
}

#' Run the deterministic sensitivity analysis
#'
#' @param prepped_dsa scenario table from [prep_dsa()]. Its `population` column holds the
#'   arm's cohort, with both the reference and the intervention strategy
#' @param model the DSA model the table was built with (`dsa_contract$new_dsa_model()`)
#' @param data named list of raw model data, as for [prep_dsa()]
#' @param settings settings list
#' @param reference_name,intervention_name the comparison. No defaults: both must name a
#'   strategy present in the cohort
#' @param n_cores workers for the per-cohort-cell model run
#' @param batch evaluate at most this many scenarios per model run. `Inf` (default) runs
#'   them all at once; smaller batches lower peak memory
#' @return `prepped_dsa` without its `<disease>_vac_data` columns, with `icer`,
#'   `incremental_costs` and `incremental_qalys` appended
#' @export
run_dsa <- function(
  prepped_dsa,
  model,
  data,
  settings,
  reference_name,
  intervention_name,
  n_cores = 1,
  batch = Inf
) {
  dsa_contract$validate_dsa_model(model)
  .require_disease_inputs(data, settings, names(model$diseases), "run_dsa()")
  tbl <- ungroup(prepped_dsa)

  tbl <- drop_absent_vac_rows(
    tbl,
    tbl$population[[1L]],
    "run_dsa()",
    vaccines = lapply(
      set_names(names(model$diseases)),
      function(d) settings[[d]]$vaccines
    ),
    calibration = model$calibration_vaccines
  )

  plan(sequential)
  plan(multisession, workers = n_cores)
  on.exit(plan(sequential), add = TRUE)

  run_batch <- function(t) {
    .run_dsa_batch(t, model, data, settings, reference_name, intervention_name)
  }
  out <- if (is.finite(batch) && batch < nrow(tbl)) {
    idx <- split(seq_len(nrow(tbl)), ceiling(seq_len(nrow(tbl)) / batch))
    bind_rows(lapply(idx, function(k) run_batch(tbl[k, ])))
  } else {
    run_batch(tbl)
  }

  .warn_inert_dsa_rows(out, "run_dsa()")
}

.prep_col <- function(d) paste0(d, "_prep")

.require_disease_inputs <- function(data, settings, diseases, where) {
  missing_data <- setdiff(diseases, names(data))
  if (length(missing_data) > 0L) {
    stop(
      where,
      ": `data` has no element for ",
      paste(missing_data, collapse = ", "),
      ". Pass a list named by the model's diseases, e.g. ",
      "list(flu = flu_dat, covid = covid_dat)."
    )
  }
  no_vac <- diseases[vapply(
    diseases,
    function(d) is.null(settings[[d]]$vaccines),
    logical(1)
  )]
  if (length(no_vac) > 0L) {
    stop(
      where,
      ": settings$",
      no_vac[[1]],
      "$vaccines is NULL. Vaccines are read from settings$<disease>$vaccines."
    )
  }
  invisible(TRUE)
}

.dsa_disease_tags <- c(flu = "Influenza: ", covid = "COVID-19: ")

#' The disease tags a DSA table's labels need
#'
#' @param dsa_run output of [run_dsa()], before or after [label_directions()]
#' @return `c(flu = "Influenza: ", covid = "COVID-19: ")` for a two-disease table,
#'   `character(0)` for a one-disease one
#' @export
dsa_disease_tags <- function(dsa_run) {
  base <- dsa_run$disease[dsa_run$category == "base_case"]
  if (length(base) == 0L) {
    stop(
      "dsa_disease_tags(): the table has no base-case row (category \"base_case\"), ",
      "and that row names the model's diseases."
    )
  }
  if (any(base == "both")) .dsa_disease_tags else character(0)
}

#' Build the human-readable composite label used for DSA parameter axes/tables
#'
#' @param disease disease column
#' @param param raw param column
#' @param variation variation column
#' @param param_labels optional tibble with columns `param`, `label` giving nice
#'   descriptions for raw param values; unmapped values fall back to the raw param
#' @param disease_tags named character vector of prefixes by disease; diseases not named get
#'   none. Default: the combi pair. Pass character(0) for a one-disease analysis
#' @returns character vector of composite labels
#' @export
format_dsa_label <- function(
  disease,
  param,
  variation,
  param_labels = NULL,
  disease_tags = .dsa_disease_tags
) {
  if (!is.null(param_labels)) {
    nice <- tibble::tibble(param = param) |>
      dplyr::left_join(param_labels, by = "param") |>
      dplyr::pull(label)
    param <- dplyr::coalesce(nice, param)
  }

  if (is.null(disease_tags)) {
    disease_tags <- character(0)
  }
  disease_tag <- unname(disease_tags[disease])
  disease_tag[is.na(disease_tag)] <- ""
  label <- stringr::str_c(disease_tag, param)

  dplyr::case_when(
    variation == "CrI" ~ stringr::str_c(label, "*"),
    variation == "20% increase and decrease" ~ stringr::str_c(label, "^"),
    .default = stringr::str_c(label, " - ", variation)
  )
}

#' Create Tornado diagram of DSA
#'
#' @param dsa_data output of run_dsa() passed through label_directions(): this function
#'   filters on its "Low value" / "High value" / "Base case" vocabulary, which prep_dsa()'s
#'   raw "low" / "high" / "base case" does not match. Filter to ONE comparison before
#'   calling; this function plots a single comparison at a time.
#' @param settings vestigial — nothing in the body reads it, so it is never forced and a
#'   named call can omit it entirely; it does however occupy the second positional slot, so
#'   a positional call must still pass something there
#' @param parameter name of the column in `dsa_data` to plot: "icer",
#'   "incremental_costs" or "incremental_qalys" (produced by run_dsa()), or "nmb"
#'   (computed by the caller)
#' @param cutoff cutoff value (integer), to select only the top impactfull parameters
#' @param x_label optional x-axis title; when NULL a title is derived from `parameter`
#'   ("Incremental cost-effectiveness ratio (ICER)", "Net monetary benefit (NMB)",
#'   "Incremental costs", "Incremental QALYs", else `parameter` verbatim). Note the x-axis
#'   is ALWAYS formatted as euro currency regardless of `parameter`, so plotting
#'   "incremental_qalys" mislabels the units unless the caller adds its own
#'   scale_x_continuous() layer on top
#' @param param_labels optional tibble with columns `param`, `label` mapping raw
#'   param values to human-readable descriptions (see format_dsa_label())
#' @param disease_tags passed to format_dsa_label(). Default: [dsa_disease_tags()] of
#'   `dsa_data`, i.e. the combi tags for a two-disease table and none for a one-disease one
#' @return a ggplot object: a single-panel tornado diagram ranking parameters by their
#'   impact on the chosen `parameter`, with a vline at the base-case value. Not faceted —
#'   disease is folded into the axis label by format_dsa_label(), so flu and COVID bars
#'   share one panel and are told apart by their "Influenza: " / "COVID-19: " prefix
#' @export
create_tornado <- function(
  dsa_data,
  settings,
  parameter = "icer",
  cutoff = NA,
  x_label = NULL,
  param_labels = NULL,
  disease_tags = dsa_disease_tags(dsa_data)
) {
  if (is.null(x_label)) {
    x_label <- switch(
      parameter,
      icer = "Incremental cost-effectiveness ratio (ICER)",
      nmb = "Net monetary benefit (NMB)",
      incremental_costs = "Incremental costs",
      incremental_qalys = "Incremental QALYs",
      parameter
    )
  }

  base_case_value <- dsa_data |>
    filter(direction == "Base case") |>
    pull(parameter)

  dsa_tidy <- dsa_data |>
    filter(direction != "Base case") |>
    select(
      category,
      disease,
      param,
      direction,
      variation,
      value = all_of(parameter)
    ) |>
    mutate(
      param = format_dsa_label(
        disease,
        param,
        variation,
        param_labels,
        disease_tags
      ),
      param = as.factor(param)
    )

  importance <- dsa_tidy |>
    mutate(diff = value - base_case_value) |>
    select(category, disease, param, direction, diff) |>
    tidyr::pivot_wider(names_from = "direction", values_from = diff) |>
    mutate(delta = abs(`High value` - `Low value`)) |>
    arrange(-delta) |>
    mutate(location = -1 * row_number()) |>
    select(disease, param, location)

  if (!(is.na(cutoff))) {
    importance <- importance |>
      slice(1:cutoff)
  }
  selected_params <- importance |>
    pull(param)

  dsa_tidy |>
    filter(param %in% selected_params) |>
    left_join(importance, by = c("param", "disease")) |>
    mutate(
      valuemin = case_when(
        value < base_case_value ~ value,
        value > base_case_value ~ base_case_value,
        value == base_case_value ~ value
      ),
      valuemax = case_when(
        value < base_case_value ~ base_case_value,
        value > base_case_value ~ value,
        value == base_case_value ~ value
      )
    ) |>
    ggplot2::ggplot() +
    ggplot2::geom_rect(ggplot2::aes(
      xmin = valuemin,
      xmax = valuemax,
      ymin = location - .4,
      ymax = location + .4,
      fill = direction
    )) +
    ggplot2::geom_vline(xintercept = base_case_value) +
    ggplot2::scale_y_continuous(
      breaks = importance$location,
      labels = importance$param
    ) +
    ggplot2::scale_x_continuous(
      name = x_label,
      labels = scales::label_currency(prefix = "€")
    ) +
    ggplot2::scale_fill_manual(
      values = c("High value" = "#82bb25", "Low value" = "#ed1262")
    ) +
    ggplot2::labs(fill = NULL)
}

#' Map a DSA table's `direction` to the display vocabulary
#'
#' @param dsa_run output of [run_dsa()]
#' @return `dsa_run` with `direction` mapped
#' @export
label_directions <- function(dsa_run) {
  if (!"direction" %in% names(dsa_run)) {
    stop(
      "dsa$label_directions(): `dsa_run` has no `direction` column, so low and high values ",
      "cannot be told apart. Build the table again with prep_dsa()."
    )
  }
  vocab <- c(low = "Low value", high = "High value", `base case` = "Base case")
  unknown <- setdiff(unique(dsa_run$direction), names(vocab))
  if (length(unknown) > 0L) {
    stop(
      "dsa$label_directions(): unknown direction value(s) ",
      paste0("`", unknown, "`", collapse = ", "),
      ". create_tornado() and dsa_variations() would drop those rows silently."
    )
  }
  dsa_run$direction <- unname(vocab[dsa_run$direction])
  dsa_run
}

#' Add each scenario's net monetary benefit
#'
#' @param dsa_run output of [run_dsa()]
#' @param wtp willingness to pay per QALY, one number
#' @return `dsa_run` with `nmb = wtp * incremental_qalys - incremental_costs`
#' @export
add_nmb <- function(dsa_run, wtp) {
  if (!is.numeric(wtp) || length(wtp) != 1L || is.na(wtp)) {
    stop(
      "dsa$add_nmb(): `wtp` must be one number, the willingness to pay per QALY."
    )
  }
  mutate(dsa_run, nmb = wtp * incremental_qalys - incremental_costs)
}

#' Stop when a varied DSA parameter has no label
#'
#' @param dsa_run output of [run_dsa()]
#' @param param_labels tibble with columns `param` and `label`
#' @return `dsa_run`, invisibly
#' @export
check_param_labels <- function(dsa_run, param_labels) {
  unlabelled <- setdiff(
    unique(dsa_run$param[dsa_run$category != "base_case"]),
    param_labels$param
  )
  if (length(unlabelled) > 0L) {
    stop(
      "dsa$check_param_labels(): these DSA parameters have no entry in param_labels and ",
      "would print their raw names: ",
      paste(unlabelled, collapse = ", "),
      "."
    )
  }
  invisible(dsa_run)
}

#' Labels for the vaccine-effectiveness rows of a DSA table
#'
#' @param vaccines list of vaccine catalogues, e.g.
#'   `list(settings$flu$vaccines, settings$covid$vaccines)`; `no_vaccine` is skipped
#' @param outcome_labels named character vector, outcome -> label
#' @return tibble with columns `param` and `label`
#' @export
ve_param_labels <- function(vaccines, outcome_labels) {
  vac_name <- unlist(
    lapply(vaccines, function(cat) setdiff(names(cat), "no_vaccine")),
    use.names = FALSE
  )
  tidyr::expand_grid(vac_name = vac_name, outcome = names(outcome_labels)) |>
    mutate(
      vac_nice_name = purrr::map_chr(vac_name, function(v) {
        unlist(
          lapply(vaccines, function(cat) cat[[v]]$nice_name),
          use.names = FALSE
        )[1]
      }),
      param = stringr::str_c(
        "vaccine effectiveness(",
        vac_name,
        ") | ",
        outcome
      ),
      label = stringr::str_c(
        "Vaccine effectiveness, ",
        vac_nice_name,
        ": ",
        outcome_labels[outcome]
      )
    ) |>
    select(param, label)
}

#' The low/high table of one DSA arm
#'
#' @param dsa_arm ONE comparison of a [run_dsa()] result, after [label_directions()], with a
#'   `label` column (from [format_dsa_label()]) and the `value` column
#' @param value the outcome column, `"nmb"` by default (see [add_nmb()])
#' @return tibble: `parameter`, `<value>_low`, `<value>_high`, `perc_<value>_low`,
#'   `perc_<value>_high`
#' @export
dsa_variations <- function(dsa_arm, value = "nmb") {
  missing_cols <- setdiff(
    c("category", "direction", "label", value),
    names(dsa_arm)
  )
  if (length(missing_cols) > 0L) {
    stop(
      "dsa$dsa_variations(): `dsa_arm` has no column(s) ",
      paste(missing_cols, collapse = ", "),
      ". Run label_directions(), add the outcome and a `label` first."
    )
  }
  if (
    "comparison" %in% names(dsa_arm) && length(unique(dsa_arm$comparison)) > 1L
  ) {
    stop(
      "dsa$dsa_variations(): `dsa_arm` holds ",
      length(unique(dsa_arm$comparison)),
      " comparisons; filter it to one arm first."
    )
  }
  base_value <- dsa_arm[[value]][dsa_arm$category == "base_case"]
  if (length(base_value) == 0L) {
    stop(
      "dsa$dsa_variations(): no base_case row to measure the change against."
    )
  }
  base_value <- base_value[1]

  rows <- dsa_arm |>
    filter(category != "base_case", direction %in% c("Low value", "High value"))
  dup <- rows |> count(label, direction) |> filter(n > 1L)
  if (nrow(dup) > 0L) {
    stop(
      "dsa$dsa_variations(): label(s) ",
      paste0("`", unique(dup$label), "`", collapse = ", "),
      " occur on more than one row per direction, so low and high cannot be paired."
    )
  }

  perc <- paste0("perc_", value)
  rows$parameter <- rows$label
  rows[[perc]] <- (rows[[value]] - base_value) / base_value
  rows$direction <- if_else(rows$direction == "Low value", "low", "high")
  high <- paste0(value, "_high")
  low <- paste0(value, "_low")
  rows |>
    select(parameter, direction, all_of(c(value, perc))) |>
    tidyr::pivot_wider(
      names_from = direction,
      values_from = all_of(c(value, perc))
    ) |>
    mutate(.spread = abs(.data[[high]] - .data[[low]])) |>
    arrange(desc(.spread)) |>
    select(-.spread)
}

calc_dsa_probs <- function(
  sel_param,
  offset,
  prepped_data,
  prepped_data_prob = NA
) {
  sel_data <- prepped_data$probs

  if (is.double(offset)) {
    ret <- map(
      sel_data,
      function(x, sel_param, offset) {
        out <- x |>
          mutate(
            prob = case_when(
              param == sel_param ~ map(prob, ~ .x * offset),
              .default = prob
            )
          )
        return(out)
      },
      sel_param,
      offset
    )
  } else if (offset %in% c("low", "high")) {
    sel_data_prob <- prepped_data_prob$probs
    ret <- map2(
      sel_data,
      sel_data_prob,
      function(x, x_prob, sel_param, offset) {
        vec <- x_prob |> filter(param == sel_param) |> pull(prob) |> unlist()
        new_value <- stats::quantile(vec, if_else(offset == "high", .975, .025))

        out <- x |>
          mutate(
            prob = case_when(
              param == sel_param ~ as.list(new_value),
              .default = prob
            )
          )

        return(out)
      },
      sel_param,
      offset
    )
  } else {
    stop("input for offset not correct, should be a double or low or high")
  }

  prepped_data$probs <- ret
  return(prepped_data)
}

calc_dsa_costs <- function(
  sel_param,
  offset,
  prepped_data,
  prepped_data_prob = NA
) {
  sel_data <- prepped_data$costs

  if (is.double(offset)) {
    ret <- map(
      sel_data,
      function(x, sel_param, offset) {
        out <- x |>
          mutate(
            cost = case_when(
              cost_item == sel_param ~ map(cost, ~ .x * offset),
              .default = cost
            )
          )
        return(out)
      },
      sel_param,
      offset
    )
  } else if (offset %in% c("low", "high")) {
    sel_data_prob <- prepped_data_prob$costs
    ret <- map2(
      sel_data,
      sel_data_prob,
      function(x, x_prob, sel_param, offset) {
        vec <- x_prob |>
          filter(cost_item == sel_param) |>
          pull(cost) |>
          unlist()
        new_value <- stats::quantile(vec, if_else(offset == "high", .975, .025))

        out <- x |>
          mutate(
            cost = case_when(
              cost_item == sel_param ~ as.list(new_value),
              .default = cost
            )
          )

        return(out)
      },
      sel_param,
      offset
    )
  } else {
    stop("input for offset not correct, should be a double or low or high")
  }

  prepped_data$costs <- ret
  return(prepped_data)
}

calc_dsa_outc <- function(
  sel_param,
  outc_cat,
  offset,
  prepped_data,
  prepped_data_prob = NA
) {
  sel_data <- prepped_data$outcomes

  if (is.double(offset)) {
    ret <- map(
      sel_data,
      function(x, sel_param, offset) {
        out <- x |>
          mutate(
            outc = case_when(
              item == sel_param & category == outc_cat ~
                map(outc, ~ .x * offset),
              .default = outc
            )
          )
        return(out)
      },
      sel_param,
      offset
    )
  } else if (offset %in% c("low", "high")) {
    sel_data_prob <- prepped_data_prob$outcomes
    ret <- map2(
      sel_data,
      sel_data_prob,
      function(x, x_prob, sel_param, offset) {
        vec <- x_prob |>
          filter(item == sel_param & category == outc_cat) |>
          pull(outc) |>
          unlist()
        new_value <- stats::quantile(vec, if_else(offset == "high", .975, .025))

        out <- x |>
          mutate(
            outc = case_when(
              item == sel_param & category == outc_cat ~ as.list(new_value),
              .default = outc
            )
          )

        return(out)
      },
      sel_param,
      offset
    )
  } else {
    stop("input for offset not correct, should be a double or low or high")
  }

  prepped_data$outcomes <- ret
  return(prepped_data)
}

calc_dsa_productivity <- function(sel_param, offset, prepped_data) {
  sel_data <- prepped_data$productivity
  ret <- map(
    sel_data,
    function(x, var_name, offset) {
      new_value <- x[[1, var_name]] * offset

      if (new_value > 1 & var_name == "participation") {
        new_value <- 1
      }

      x[[1, var_name]] <- new_value

      x <- x |>
        dplyr::mutate(
          mean_daily_prod_hours = participation * (duration / 7),
          mean_lifetime_prod_hours = mean_daily_prod_hours * friction_period
        )

      return(x)
    },
    sel_param,
    offset
  )

  prepped_data$productivity <- ret
  return(prepped_data)
}

recalc_le_nursing_dsa <- function(prep_obj, qol, iter, settings) {
  item_le <- .le_nursing_item

  vals <- prep_obj$outcomes |>
    map(function(x) x$outc[x$item == item_le])
  present <- lengths(vals) > 0L

  if (!any(present)) {
    stop(
      "recalc_le_nursing_dsa(): no `",
      item_le,
      "` row in the prepared outcomes. ",
      "prep$nursing_qale() calculates le_nursing from that row, so without it le_nursing ",
      "cannot be recalculated and a DSA on this outcome would report zero."
    )
  }

  le_outc <- vals[present][[1]]
  if (!all(vapply(vals[present], identical, logical(1), le_outc))) {
    stop(
      "recalc_le_nursing_dsa(): `",
      item_le,
      "` differs between ages in the prepared outcomes. le_nursing is a single value at a ",
      "fixed age of 80 and cannot hold a nursing-home life expectancy that varies by age."
    )
  }

  prep_obj |>
    mutate(le_nursing = prep$nursing_qale(le_outc, qol, iter, settings))
}

.le_nursing_item <- "life expectancy nursing homes (years)"

.recalc_le_if_needed <- function(prep_obj, param, qol, iter, settings) {
  if (!identical(param, .le_nursing_item)) {
    return(prep_obj)
  }
  recalc_le_nursing_dsa(prep_obj, qol, iter, settings)
}

.dsa_prod_derived <- c("mean_daily_prod_hours", "mean_lifetime_prod_hours")

.shared_cost_items <- function(flu_costs, covid_costs) {
  keep <- c("cost_item", "start_age", "end_age", "mean", "sd", "distribution")
  missing_cols <- setdiff(
    keep,
    intersect(colnames(flu_costs), colnames(covid_costs))
  )
  if (length(missing_cols) > 0L) {
    stop(
      ".shared_cost_items(): the cost tables have no column(s) ",
      paste(missing_cols, collapse = ", "),
      ". Without them the function cannot tell whether a cost is the same in both diseases, ",
      "and treating every cost as shared would merge different prices into one input."
    )
  }
  f <- flu_costs |> select(all_of(keep)) |> distinct()
  cv <- covid_costs |> select(all_of(keep)) |> distinct()
  inner_join(f, cv, by = keep) |>
    count(cost_item, name = "n_both") |>
    inner_join(count(f, cost_item, name = "n_flu"), by = "cost_item") |>
    inner_join(count(cv, cost_item, name = "n_covid"), by = "cost_item") |>
    filter(n_both == n_flu, n_both == n_covid) |>
    pull(cost_item)
}

.shared_outcome_items <- function(flu_outcomes, covid_outcomes) {
  keep <- c(
    "category",
    "item",
    "start_age",
    "end_age",
    "mean",
    "sd",
    "distribution"
  )
  missing_cols <- setdiff(
    keep,
    intersect(colnames(flu_outcomes), colnames(covid_outcomes))
  )
  if (length(missing_cols) > 0L) {
    stop(
      ".shared_outcome_items(): the outcome tables have no column(s) ",
      paste(missing_cols, collapse = ", "),
      ". Without them 'the same value in both diseases' cannot be decided."
    )
  }
  f <- flu_outcomes |> select(all_of(keep)) |> distinct()
  cv <- covid_outcomes |> select(all_of(keep)) |> distinct()
  same <- inner_join(f, cv, by = keep) |>
    count(category, item, name = "n_both") |>
    inner_join(
      count(f, category, item, name = "n_flu"),
      by = c("category", "item")
    ) |>
    inner_join(
      count(cv, category, item, name = "n_covid"),
      by = c("category", "item")
    ) |>
    filter(n_both == n_flu, n_both == n_covid)
  f |>
    distinct(category, item) |>
    semi_join(same, by = c("category", "item"))
}

.dsa_bound_rows <- function(params, cri_params, pm_offsets, pm_label) {
  params <- unique(params)
  .dsa_bound_expand(
    tibble::tibble(param = params),
    params %in% cri_params,
    pm_offsets,
    pm_label
  )
}

.dsa_bound_expand <- function(items_df, use_cri, pm_offsets, pm_label) {
  if (length(pm_offsets) != 2L || !is.numeric(pm_offsets)) {
    stop(
      ".dsa_bound_expand(): `pm_offsets` must be two numbers (low, high), not ",
      paste(pm_offsets, collapse = ", "),
      ". Any other length would change how many scenarios each input gets."
    )
  }
  n <- nrow(items_df)
  if (!is.logical(use_cri) || length(use_cri) != n) {
    stop(
      ".dsa_bound_expand(): `use_cri` must hold one TRUE or FALSE per input row, but it has ",
      length(use_cri),
      " values for ",
      n,
      " rows. A flag of the wrong length would give some inputs the wrong bound."
    )
  }
  if (n == 0L) {
    return(
      tibble::as_tibble(items_df) |>
        mutate(
          offset = list(),
          variation = character(0),
          direction = character(0)
        )
    )
  }
  bind_cols(
    tibble::as_tibble(items_df)[rep(seq_len(n), each = 2L), , drop = FALSE],
    tibble::tibble(
      offset = unlist(
        lapply(use_cri, function(u) {
          if (u) list("low", "high") else list(pm_offsets[1], pm_offsets[2])
        }),
        recursive = FALSE
      ),
      variation = rep(if_else(use_cri, "CrI", pm_label), each = 2L),
      direction = rep(c("low", "high"), times = n)
    )
  )
}

.rows_in <- function(items_df, key_df) {
  if (nrow(items_df) == 0L) {
    return(logical(0))
  }
  if (nrow(key_df) == 0L) {
    return(rep(FALSE, nrow(items_df)))
  }
  cols <- colnames(key_df)
  missing_cols <- setdiff(cols, colnames(items_df))
  if (length(missing_cols) > 0L) {
    stop(
      ".rows_in(): the table of inputs has no column(s) ",
      paste(missing_cols, collapse = ", "),
      ", so its rows cannot be matched."
    )
  }
  flat <- function(d) {
    do.call(
      paste,
      c(lapply(cols, function(k) as.character(d[[k]])), sep = "\r")
    )
  }
  flat(items_df) %in% flat(key_df)
}

.dsa_prod_params <- function(productivity) {
  nms <- colnames(productivity)

  absent <- setdiff(.dsa_prod_derived, nms)
  if (length(absent) > 0L) {
    stop(
      ".dsa_prod_params(): the calculated productivity column(s) ",
      paste0("`", absent, "`", collapse = ", "),
      " are missing from the output of prep$prep_data_productivity(). They are not varied ",
      "in the DSA because calc_dsa_productivity() recalculates them. If they were renamed, ",
      "update .dsa_prod_derived and calc_dsa_productivity() together; otherwise the renamed ",
      "column becomes a scenario row with no effect on the result."
    )
  }

  setdiff(nms, .dsa_prod_derived)
}

.drop_zero_outcomes <- function(outcomes, arm) {
  zero <- outcomes$mean == 0 & !is.na(outcomes$mean)
  if (any(zero)) {
    message(
      arm,
      ": not varying ",
      sum(zero),
      " outcome item(s) whose base value is 0, because x0.8 and x1.2 both leave them at 0: ",
      paste0(
        "`",
        unique(stringr::str_c(
          outcomes$category[zero],
          " | ",
          outcomes$item[zero]
        )),
        "`",
        collapse = ", "
      )
    )
  }
  outcomes[!zero, , drop = FALSE]
}

.dsa_cost_params <- function(costs, ae_spec, arm) {
  linked <- calc$link_costs(costs, ae_spec)
  flag_cols <- grep("^linked_", names(linked), value = TRUE)
  any_link <- Reduce(`|`, unname(as.list(linked[flag_cols])))

  keep <- any_link | linked$cost_item %in% calc$prod_volume_cost_item
  dropped <- unique(linked$cost_item[!keep])

  if (length(dropped) > 0L) {
    message(
      arm,
      ": not varying ",
      length(dropped),
      " cost item(s) that no event uses, so their cost is price x 0 whatever the ",
      "price: ",
      paste0("`", dropped, "`", collapse = ", ")
    )
  }

  unique(linked$cost_item[keep])
}

.dsa_probs_params <- function(prep_obj, params, arm) {
  all_zero <- vapply(
    params,
    function(p) {
      seen <- FALSE
      for (tbl in prep_obj$probs) {
        v <- unlist(tbl$prob[tbl$param == p], use.names = FALSE)
        if (length(v) == 0L) {
          next
        }
        seen <- TRUE
        if (any(is.na(v)) || any(v != 0)) {
          return(FALSE)
        }
      }
      seen
    },
    logical(1)
  )

  if (any(all_zero)) {
    message(
      arm,
      ": not varying ",
      sum(all_zero),
      " probability(ies) whose value is 0 at every age, because neither a ",
      "multiplicative change nor a percentile of all-zero samples can move them: ",
      paste0("`", unique(params[all_zero]), "`", collapse = ", ")
    )
  }

  params[!all_zero]
}

#' Drop VE scenarios for a vaccine the arm's cohort does not use
#'
#' @param prepped_dsa scenario table from `prep_dsa()`
#' @param population the arm's cohort, carrying `<disease>_name` columns
#' @param arm label naming the caller, used in the message
#' @param vaccines `NULL`, or a list of vaccine catalogues by disease
#'   (`settings[[d]]$vaccines`): a vaccine any kept vaccine chains onto through
#'   `reference_vaccine`, transitively, is kept too
#' @param calibration vaccines the model's no-vaccination calibration reads in every run (a
#'   DSA model's `calibration_vaccines`); always kept
#' @returns `prepped_dsa` without the unusable VE rows
#' @export
drop_absent_vac_rows <- function(
  prepped_dsa,
  population,
  arm,
  vaccines = NULL,
  calibration = character(0)
) {
  is_ve <- prepped_dsa$category == "vaccine effectiveness"
  if (!any(is_ve)) {
    return(prepped_dsa)
  }

  mult_cols <- grep("(^|_)multiplier_vac$", names(prepped_dsa), value = TRUE)
  if (length(mult_cols) == 0L) {
    stop(
      "dsa$drop_absent_vac_rows(): the scenario table has no *multiplier_vac column, ",
      "so its vaccine-effectiveness rows cannot be linked to a vaccine."
    )
  }

  name_cols <- intersect(
    c(paste0(sub("_?multiplier_vac$", "", mult_cols), "_name"), "strategy"),
    names(population)
  )
  present <- unique(unlist(population[name_cols], use.names = FALSE))
  present <- as.character(present[!is.na(present)])
  present <- .vac_reference_closure(unique(c(present, calibration)), vaccines)

  named <- Reduce(
    `|`,
    lapply(mult_cols, function(cl) {
      v <- as.character(prepped_dsa[[cl]])
      !is.na(v) & v %in% present
    })
  )

  drop <- is_ve & !named
  if (any(drop)) {
    dropped_vac <- unique(unlist(
      lapply(mult_cols, function(cl) {
        v <- as.character(prepped_dsa[[cl]])
        v[drop & !is.na(v)]
      }),
      use.names = FALSE
    ))
    message(
      arm,
      ": not varying ",
      sum(drop),
      " vaccine-effectiveness scenario(s) for vaccine(s) that no cohort row uses, so they ",
      "cannot change the result of this comparison: ",
      paste0("`", dropped_vac, "`", collapse = ", ")
    )
  }

  prepped_dsa[!drop, , drop = FALSE]
}

.vac_reference_closure <- function(kept, vaccines) {
  if (is.null(vaccines)) {
    return(kept)
  }
  refs <- unlist(
    lapply(vaccines, function(catalogue) {
      vapply(
        catalogue,
        function(v) {
          r <- v$reference_vaccine
          if (is.null(r) || length(r) != 1L || is.na(r)) NA_character_ else r
        },
        character(1)
      )
    }),
    use.names = FALSE
  )
  names(refs) <- unlist(lapply(vaccines, names), use.names = FALSE)
  repeat {
    add <- setdiff(
      refs[names(refs) %in% kept],
      c(kept, NA_character_, "no_vaccine")
    )
    if (length(add) == 0L) {
      return(kept)
    }
    kept <- c(kept, add)
  }
}

.dsa_id_cols <- c("category", "disease", "param", "offset", "variation")

.dsa_inert_tol <- 1e-10

.dsa_value_inert <- function(scenario_value, base_value) {
  a <- unlist(scenario_value)
  b <- unlist(base_value)
  if (length(a) != length(b)) {
    return(FALSE)
  }
  if (any(is.na(a) != is.na(b))) {
    return(FALSE)
  }
  ok <- !is.na(a)
  if (!any(ok)) {
    return(TRUE)
  }
  scale <- abs(b[ok])
  scale[scale == 0] <- 1
  all(abs(a[ok] - b[ok]) / scale <= .dsa_inert_tol)
}

#' Scenario rows whose results are identical to the base case
#'
#' @param dsa_run output of `run_dsa()`
#' @returns a tibble of the inert rows (category, disease, param, offset, variation), or a
#'   0-row tibble when every parameter moved something. Empty also when the input carries no
#'   `base_case` row to compare against. "Moved something" means by more than
#'   `.dsa_inert_tol` RELATIVE to the base case -- not bit equality; see the block above the
#'   constant for the structural cancellation that forced the change.
#' @export
dsa_inert_rows <- function(dsa_run) {
  cols <- c("icer", "incremental_costs", "incremental_qalys")
  if (!all(cols %in% names(dsa_run)) || !"category" %in% names(dsa_run)) {
    return(dsa_run[0, intersect(names(dsa_run), .dsa_id_cols), drop = FALSE])
  }

  base <- dsa_run |> filter(category == "base_case")
  scenarios <- dsa_run |> filter(category != "base_case")

  if (nrow(base) != 1L || nrow(scenarios) == 0L) {
    return(scenarios[
      0,
      intersect(names(scenarios), .dsa_id_cols),
      drop = FALSE
    ])
  }

  inert <- vapply(
    seq_len(nrow(scenarios)),
    function(i) {
      all(vapply(
        cols,
        function(cl) .dsa_value_inert(scenarios[[cl]][[i]], base[[cl]][[1]]),
        logical(1)
      ))
    },
    logical(1)
  )

  scenarios[inert, intersect(names(scenarios), .dsa_id_cols), drop = FALSE]
}

.warn_inert_dsa_rows <- function(dsa_run, arm) {
  if (
    "category" %in%
      names(dsa_run) &&
      sum(dsa_run$category == "base_case") != 1L &&
      any(dsa_run$category != "base_case")
  ) {
    message(
      arm,
      ": the check for scenarios that change nothing was skipped. This call has ",
      sum(dsa_run$category == "base_case"),
      " base_case rows and needs exactly 1, so zero-length tornado bars were not ",
      "looked for. Pass the whole scenario table, including the base_case row, in one call, or ",
      "run dsa$dsa_inert_rows() on the combined result."
    )
    return(dsa_run)
  }

  inert <- dsa_inert_rows(dsa_run)
  if (nrow(inert) == 0L) {
    return(dsa_run)
  }

  lines <- stringr::str_c(
    "  - ",
    inert$category,
    if (!is.null(inert$disease)) {
      stringr::str_c(" [", inert$disease, "]")
    } else {
      ""
    },
    " ",
    inert$param,
    " @ offset ",
    inert$offset
  )

  warning(
    arm,
    ": ",
    nrow(inert),
    " of ",
    nrow(dsa_run) - 1L,
    " DSA scenarios gave the same results as the base case, so their tornado bars ",
    "have length zero:\n",
    paste(lines, collapse = "\n"),
    "\nEach of these has one of three causes: the change never reaches the value the model ",
    "reads, the input cannot affect the result (remove it from the scenario table), or the ",
    "change was capped. Check this before reporting; dsa$dsa_inert_rows() returns this table.",
    call. = FALSE
  )

  dsa_run
}

calc_vac_cri_offsets <- function(vac_settings, outcomes) {
  pairs <- .vac_varied_pairs(vac_settings, outcomes)
  if (!is.list(pairs$point)) {
    return(
      pairs |>
        transmute(
          vac_name,
          outcome,
          multiplier_low = low / point,
          multiplier_high = high / point
        )
    )
  }
  band_ratio <- function(bound, point) {
    r <- bound / point
    r[point == 0] <- 1
    r
  }
  pairs |>
    transmute(
      vac_name,
      outcome,
      multiplier_low = purrr::map2(low, point, band_ratio),
      multiplier_high = purrr::map2(high, point, band_ratio)
    )
}

.as_list_multipliers <- function(x) {
  if (!"multiplier_low" %in% names(x)) {
    return(x)
  }
  mutate(
    x,
    multiplier_low = as.list(multiplier_low),
    multiplier_high = as.list(multiplier_high)
  )
}

.simplify_multiplier <- function(x) {
  if (
    is.list(x) &&
      all(lengths(x) == 1L) &&
      all(vapply(x, function(e) is.null(names(e)), logical(1)))
  ) {
    return(unlist(x, use.names = FALSE))
  }
  x
}

.vac_offset_chr <- function(m) {
  vapply(
    m,
    function(e) {
      if (length(e) == 1L && is.null(names(e))) {
        as.character(e)
      } else {
        paste0(names(e), ": ", signif(e, 4), collapse = " | ")
      }
    },
    character(1)
  )
}

.vac_varied_pairs <- function(vac_settings, outcomes) {
  non_ref_vacs <- names(vac_settings)[-1]

  pairs <- purrr::map_dfr(non_ref_vacs, function(vac_name) {
    settings_file <- vac_settings[[vac_name]]$settings_file
    input <- yaml::read_yaml(
      stringr::str_c("II.Data/vaccines/", settings_file, ".yaml")
    )

    purrr::map_dfr(outcomes, function(outcome) {
      eff_dat <- input$effect[[outcome]]
      if (is.null(eff_dat)) {
        return(tibble::tibble())
      }

      bands <- vaccine$read_ve_initial(eff_dat, outcome, settings_file)

      if (all(bands$point == 0)) {
        return(tibble::tibble())
      }

      banded <- !identical(bands$band, "all")
      as_cell <- function(x) {
        list(if (banded) stats::setNames(x, bands$band) else x)
      }
      tibble::tibble(
        vac_name = vac_name,
        outcome = outcome,
        point = as_cell(bands$point),
        low = as_cell(bands$low),
        high = as_cell(bands$high)
      )
    })
  })

  if (nrow(pairs) == 0L) {
    return(pairs)
  }
  pairs |>
    mutate(
      point = .simplify_multiplier(point),
      low = .simplify_multiplier(low),
      high = .simplify_multiplier(high)
    )
}
