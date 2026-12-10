box::use(dplyr[...])
box::use(purrr[...])
box::use(future[...])
box::use(furrr[...])
box::use(foreach[...])
box::use(IV.Functions / draws)
box::use(IV.Functions / utilities)
box::use(IV.Functions / vaccine)

#' Prepare data for analysis
#'
#' @param data data created with load_data()
#' @param settings settings list
#' @param probabilistic TRUE/FALSE for probabilistic
#' @param iter number of iterations, only used if probabilistic == TRUE
#' @return a tibble with one row per `age` and the nested tables probs, costs, outcomes, le,
#'   productivity and le_nursing, ready to join to the population by age
#' @export
prep_data <- function(data, settings, probabilistic = FALSE, iter = 1000) {
  if (probabilistic == FALSE) {
    iter <- 1
  }

  qol <- utilities$prep_qol(data$qol, probabilistic, iter)

  le <- future(
    {
      utilities$calculate_qale(data$le, qol, settings$discount_rate$health) |>
        tidyr::nest(.by = "age", .key = "le")
    },
    seed = TRUE
  )

  le_nursing <- future(
    {
      prep_data_nursing_mort(data, qol, probabilistic, iter, settings)
    },
    seed = TRUE
  )

  probs <- prep_data_prob(data, settings, probabilistic, iter) |>
    tidyr::nest(.by = "age", .key = "probs")

  costs <- prep_data_costs(data, settings, probabilistic, iter) |>
    tidyr::nest(.by = "age", .key = "costs")

  productivity <- prep_data_productivity(data, settings) |>
    tidyr::nest(.by = "age", .key = "productivity")

  outcomes <- prep_data_outcomes(data, settings, probabilistic, iter) |>
    tidyr::nest(.by = "age", .key = "outcomes")

  ret <- probs |>
    left_join(costs, by = "age") |>
    left_join(outcomes, by = "age") |>
    left_join(value(le), by = "age") |>
    left_join(productivity, by = "age") |>
    mutate(le_nursing = value(le_nursing))

  return(ret)
}

.prep_stack_spec <- list(
  probs = "leaf",
  costs = "leaf",
  outcomes = "leaf",
  le = "invariant",
  productivity = "rowwise",
  le_nursing = c("leaf", "recycled")
)

.stack_leaf_tbl <- function(tbls, comp, where) {
  base_tbl <- tbls[[1L]]
  n <- length(tbls)
  is_val <- vapply(base_tbl, is.list, logical(1))

  for (j in seq_len(n)[-1]) {
    if (!identical(dim(tbls[[j]]), dim(base_tbl))) {
      stop(
        "prep$stack_preps(): `",
        comp,
        "` ",
        where,
        " has dimensions ",
        paste(dim(tbls[[j]]), collapse = "x"),
        " in input set ",
        j,
        " and ",
        paste(dim(base_tbl), collapse = "x"),
        " in the first. The input sets do not have the same layout."
      )
    }
    if (!identical(tbls[[j]][!is_val], base_tbl[!is_val])) {
      stop(
        "prep$stack_preps(): `",
        comp,
        "` ",
        where,
        " has different identifying columns in input set ",
        j,
        ". Only the values per simulation run may differ between the input sets."
      )
    }
  }

  varies <- FALSE
  for (vc in names(base_tbl)[is_val]) {
    stacked <- draws$transpose_cells(
      lapply(tbls, function(t) t[[vc]]),
      n,
      arg = paste0(comp, "$", vc)
    )
    varies <- varies || any(attr(stacked, "varies"))
    base_tbl[[vc]] <- stacked
  }
  list(tbl = base_tbl, varies = varies)
}

#' Combine several deterministic input sets into one
#'
#' @param preps a list of `n` outputs of `prep_data(probabilistic = FALSE)` made with the same
#'   settings, differing only in the offset values
#' @param arg name of the caller's argument, used in error messages
#' @return one input set in the same layout, with the attributes `stack_n` (the number of
#'   input sets, `n`) and `stack_varies` (a tibble with `component` and `n_cells_varying`)
#' @export
stack_preps <- function(preps, arg = "preps") {
  if (!is.list(preps) || length(preps) == 0L) {
    stop(
      "prep$stack_preps(): `",
      arg,
      "` must be a non-empty list of outputs from prep_data()."
    )
  }
  n <- length(preps)
  base <- preps[[1L]]

  expected <- c("age", names(.prep_stack_spec))
  if (!identical(sort(names(base)), sort(expected))) {
    stop(
      "prep$stack_preps(): an input set has components ",
      paste(sort(names(base)), collapse = ", "),
      " but this function expects ",
      paste(sort(expected), collapse = ", "),
      ". Add the new component to .prep_stack_spec. Otherwise every variant ",
      "would get the value of the first input set for it."
    )
  }

  for (j in seq_len(n)[-1]) {
    if (!identical(names(preps[[j]]), names(base))) {
      stop(
        "prep$stack_preps(): input set ",
        j,
        " of `",
        arg,
        "` has different components from the first."
      )
    }
    if (!identical(preps[[j]]$age, base$age)) {
      stop(
        "prep$stack_preps(): input set ",
        j,
        " of `",
        arg,
        "` is keyed by different ages from the first."
      )
    }
  }

  out <- base
  varies <- integer(0)

  for (comp in names(.prep_stack_spec)) {
    mode <- .prep_stack_spec[[comp]]
    n_var <- 0L

    if (identical(mode[[1]], "invariant")) {
      for (j in seq_len(n)[-1]) {
        if (!identical(preps[[j]][[comp]], base[[comp]])) {
          stop(
            "prep$stack_preps(): `",
            comp,
            "` differs in input set ",
            j,
            ", but it should be identical in all input sets. Either the variants ",
            "now change it, in which case .prep_stack_spec must say how to combine it, ",
            "or the input sets do not belong together."
          )
        }
      }
    } else if (identical(mode[[1]], "rowwise")) {
      out[[comp]] <- lapply(seq_along(base$age), function(a) {
        parts <- lapply(preps, function(p) p[[comp]][[a]])
        for (j in seq_len(n)) {
          if (nrow(parts[[j]]) != 1L) {
            stop(
              "prep$stack_preps(): `",
              comp,
              "` for age ",
              base$age[[a]],
              " has ",
              nrow(parts[[j]]),
              " rows in input set ",
              j,
              "; a single input set must have exactly 1. Combining input sets that were ",
              "already combined is not supported."
            )
          }
          if (!identical(names(parts[[j]]), names(parts[[1L]]))) {
            stop(
              "prep$stack_preps(): `",
              comp,
              "` for age ",
              base$age[[a]],
              " has different columns in input set ",
              j,
              " and the first."
            )
          }
        }
        stacked <- dplyr::bind_rows(parts)
        n_var <<- n_var +
          sum(vapply(
            stacked,
            function(v) length(unique(v)) > 1L,
            logical(1)
          ))
        stacked
      })
    } else {
      recycled <- "recycled" %in% mode
      idx <- if (recycled) 1L else seq_along(base$age)

      if (recycled) {
        for (j in seq_len(n)) {
          same <- vapply(
            preps[[j]][[comp]],
            function(e) identical(e, preps[[j]][[comp]][[1L]]),
            logical(1)
          )
          if (!all(same)) {
            stop(
              "prep$stack_preps(): `",
              comp,
              "` should be the same for every age but differs ",
              "between ages within input set ",
              j,
              "."
            )
          }
        }
      }

      stacked_els <- lapply(idx, function(a) {
        r <- .stack_leaf_tbl(
          lapply(preps, function(p) p[[comp]][[a]]),
          comp,
          paste0("for age ", base$age[[a]])
        )
        n_var <<- n_var + as.integer(r$varies)
        r$tbl
      })

      out[[comp]] <- if (recycled) {
        rep(stacked_els, length(base$age))
      } else {
        stacked_els
      }
    }

    varies <- c(varies, stats::setNames(n_var, comp))
  }

  attr(out, "stack_n") <- as.integer(n)
  attr(out, "stack_varies") <- tibble::tibble(
    component = names(varies),
    n_cells_varying = as.integer(varies)
  )
  out
}

#' Take variant j back out of a combined input set
#'
#' @param stacked output of [stack_preps()]
#' @param j which variant to extract, 1-based
#' @return an input set in the original layout, without the attributes added by stack_preps()
#' @export
slice_prep <- function(stacked, j) {
  n <- attr(stacked, "stack_n")
  if (is.null(n)) {
    stop("prep$slice_prep(): `stacked` was not made by prep$stack_preps().")
  }
  if (length(j) != 1L || is.na(j) || j < 1L || j > n) {
    stop(
      "prep$slice_prep(): `j` must be a single index in 1..",
      n,
      ", got ",
      j,
      "."
    )
  }

  out <- stacked
  for (comp in names(.prep_stack_spec)) {
    mode <- .prep_stack_spec[[comp]]
    if (identical(mode[[1]], "invariant")) {
      next
    }
    if (identical(mode[[1]], "rowwise")) {
      out[[comp]] <- lapply(stacked[[comp]], function(x) x[j, , drop = FALSE])
      next
    }
    out[[comp]] <- lapply(stacked[[comp]], function(tbl) {
      for (vc in names(tbl)[vapply(tbl, is.list, logical(1))]) {
        tbl[[vc]] <- lapply(tbl[[vc]], function(cell) cell[[j]])
      }
      tbl
    })
  }

  attr(out, "stack_n") <- NULL
  attr(out, "stack_varies") <- NULL
  out
}

prep_data_prob <- function(data, settings, probabilistic, iter) {
  known_dist <- c("beta", "gamma", "pert", "truncnorm", "uniform", "none")
  named_rows <- !is.na(data$probs$param) & data$probs$param != ""
  unknown_dist <- setdiff(
    unique(data$probs$distribution[named_rows]),
    known_dist
  )
  if (length(unknown_dist) > 0) {
    stop(
      "prep$prep_data_prob(): unknown distribution(s) ",
      paste0("'", unknown_dist, "'", collapse = ", "),
      " in the probabilities table. Supported: ",
      paste(known_dist, collapse = ", "),
      "."
    )
  }
  if (probabilistic == TRUE) {
    probs_beta <- data$probs |>
      filter(distribution == "beta") |>
      mutate(
        prob = map2(
          nom,
          denom,
          ~ stats::rbeta(iter, shape1 = .x, shape2 = .y - .x)
        )
      )

    probs_gamma <- data$probs |>
      filter(distribution == "gamma") |>
      mutate(
        prob = map2(
          nom,
          denom,
          ~ stats::rgamma(iter, shape = .x, rate = 1) / .y
        )
      )

    probs_pert <- data$probs |>
      filter(distribution == "pert")
    if (nrow(probs_pert) > 0) {
      probs_pert <- probs_pert |>
        mutate(
          fr = nom / denom,
          min = min / denom,
          max = max / denom,
          mode = (6 * fr - min - max) / 4,
          prob = pmap(
            list(min, mode, max),
            function(min, mode, max) {
              mc2d::rpert(iter, min = min, mode = mode, max = max)
            }
          )
        ) |>
        select(-fr, -mode)
    }

    probs_trunc <- data$probs |>
      filter(distribution == "truncnorm")
    if (nrow(probs_trunc) > 0) {
      probs_trunc <- probs_trunc |>
        mutate(
          fr = nom / denom,
          prob = pmap(
            list(fr, se),
            function(fr, se) {
              truncnorm::rtruncnorm(iter, a = 0, b = 1, mean = fr, sd = se)
            }
          )
        ) |>
        select(-fr)
    }

    probs_unif <- data$probs |>
      filter(distribution == "uniform")
    if (nrow(probs_unif) > 0) {
      bad <- with(
        probs_unif,
        is.na(min) | is.na(max) | min > max | min < 0 | max > denom
      )
      if (any(bad)) {
        stop(
          "prep$prep_data_prob(): uniform parameter(s) ",
          paste(unique(probs_unif$param[bad]), collapse = ", "),
          " need min <= max within [0, denom]."
        )
      }
      probs_unif <- probs_unif |>
        mutate(
          prob = pmap(
            list(min / denom, max / denom),
            function(lo, hi) stats::runif(iter, min = lo, max = hi)
          )
        )
    }

    probs_none <- data$probs |>
      filter(distribution == "none") |>
      mutate(prob = as.list(nom / denom))

    probs_cont <- bind_rows(
      Filter(
        function(x) nrow(x) > 0,
        list(
          probs_beta,
          probs_gamma,
          probs_pert,
          probs_trunc,
          probs_unif,
          probs_none
        )
      )
    )
  } else if (probabilistic == FALSE) {
    probs_cont <- data$probs |>
      mutate(prob = as.list(nom / denom)) |>
      filter(!is.na(prob))
  } else {
    stop("`probabilistic` must be TRUE or FALSE.")
  }

  prob_byage <- probs_cont |>
    mutate(age = map2(age_start, age_end, ~ as.list(.x:.y))) |>
    tidyr::unnest(age) |>
    filter(
      age >= settings$min_age,
      age <= settings$max_age + (settings$n_years - 1)
    ) |>
    mutate(age = as.integer(age)) |>
    select(age, param, prob)

  .require_one_row_per_param_age(prob_byage, settings)

  return(prob_byage)
}

.require_one_row_per_param_age <- function(prob_byage, settings) {
  dup <- prob_byage |>
    count(param, age, name = "n_rows") |>
    filter(n_rows > 1L)

  if (nrow(dup) > 0L) {
    offenders <- dup |>
      summarise(
        ages = paste0(min(age), "-", max(age)),
        .by = param
      ) |>
      mutate(txt = paste0("`", param, "` at ages ", ages)) |>
      pull(txt)
    stop(
      "prep_data_prob(): age groups overlap: ",
      paste(offenders, collapse = "; "),
      ". run_tree() uses the first row when a parameter appears twice. One of these ",
      "rows would be dropped after it was sampled, and the model would use a value ",
      "chosen by the order of the CSV rows. ",
      "Correct the age_start and age_end columns in II.Data/<disease>/probabilities/."
    )
  }

  invisible(prob_byage)
}

.require_positive_gamma <- function(rows, label, where) {
  bad <- !is.finite(rows$mean) |
    !is.finite(rows$sd) |
    rows$mean <= 0 |
    rows$sd <= 0
  if (any(bad)) {
    stop(
      "prep$",
      where,
      "(): the gamma distribution is set from the mean and sd, which must both be ",
      "positive and finite. These rows are not: ",
      paste0(
        "'",
        label[bad],
        "' (mean = ",
        rows$mean[bad],
        ", sd = ",
        rows$sd[bad],
        ")",
        collapse = ", "
      ),
      ". The shape (mean^2/sd^2) and scale (sd^2/mean) would not be finite, and ",
      "stats::rgamma() returns NaN instead of an error, so invalid values would enter the results."
    )
  }
  invisible(NULL)
}

prep_data_costs <- function(data, settings, probabilistic, iter) {
  if (probabilistic == TRUE) {
    costs_gamma <- data$costs |>
      filter(distribution == "gamma")
    .require_positive_gamma(
      costs_gamma,
      paste0(costs_gamma$cost_category, " / ", costs_gamma$cost_item),
      "prep_data_costs"
    )
    costs_gamma <- costs_gamma |>
      mutate(
        cost = map2(mean, sd, function(mean, sd) {
          stats::rgamma(iter, shape = (mean^2) / (sd^2), scale = (sd^2) / mean)
        })
      )

    costs_none <- data$costs |>
      filter(distribution == "none") |>
      mutate(cost = map(mean, ~.x))

    costs_cont <- bind_rows(costs_gamma, costs_none)
  } else if (probabilistic == FALSE) {
    costs_cont <- data$costs |>
      mutate(cost = as.list(mean))
  } else {
    stop("`probabilistic` must be TRUE or FALSE.")
  }

  costs_byage <- costs_cont |>
    mutate(age = map2(start_age, end_age, ~ as.list(.x:.y))) |>
    tidyr::unnest(age) |>
    filter(
      age >= settings$min_age,
      age <= settings$max_age + (settings$n_years - 1)
    ) |>
    mutate(age = as.integer(age)) |>
    select(age, cost_category, cost_item, cost, perspective_hc, perspective_soc)

  .require_cost_item_age_cover(costs_byage, settings)

  return(costs_byage)
}

.require_cost_item_age_cover <- function(costs_byage, settings) {
  needed <- seq.int(
    settings$min_age,
    settings$max_age + (settings$n_years - 1)
  )

  gaps <- costs_byage |>
    summarise(
      missing = list(setdiff(needed, age)),
      .by = c(cost_category, cost_item)
    ) |>
    filter(lengths(missing) > 0L)

  if (nrow(gaps) > 0L) {
    txt <- gaps |>
      mutate(
        txt = paste0(
          "`",
          cost_item,
          "` (",
          cost_category,
          ") missing ages ",
          purrr::map_chr(missing, ~ paste0(min(.x), "-", max(.x)))
        )
      ) |>
      pull(txt)
    stop(
      "prep_data_costs(): cost item(s) do not cover the modelled age range ",
      min(needed),
      "-",
      max(needed),
      ": ",
      paste(txt, collapse = "; "),
      ". calc$costs() sums only the rows that exist for an age group, so a missing row ",
      "counts as zero cost: the item adds nothing and those age groups are costed as if ",
      "the event were free. Correct start_age and end_age in ",
      "II.Data/<disease>/costs/."
    )
  }

  invisible(costs_byage)
}

prep_data_outcomes <- function(data, settings, probabilistic, iter) {
  if (probabilistic == TRUE) {
    outc_gamma <- data$outcomes |>
      filter(distribution == "gamma")
    .require_positive_gamma(
      outc_gamma,
      paste0(outc_gamma$category, " / ", outc_gamma$item),
      "prep_data_outcomes"
    )
    outc_gamma <- outc_gamma |>
      mutate(
        outc = map2(mean, sd, function(mean, sd) {
          stats::rgamma(iter, shape = (mean^2) / (sd^2), scale = (sd^2) / mean)
        })
      )

    outc_none <- data$outcomes |>
      filter(distribution == "none") |>
      mutate(outc = map(mean, ~.x))

    outc_cont <- bind_rows(outc_gamma, outc_none)
  } else if (probabilistic == FALSE) {
    outc_cont <- data$outcomes |>
      mutate(outc = map(mean, ~.x))
  } else {
    stop("`probabilistic` must be TRUE or FALSE.")
  }

  dur_outp <- outc_cont |>
    filter(item == "gp-attended care", category == "duration") |>
    pull(outc)

  outc_hosp <- outc_cont |>
    filter(item == "hospitalization") |>
    mutate(outc = map2(outc, dur_outp, ~ .x + .y))

  outc_total <- outc_cont |>
    filter(item != "hospitalization") |>
    add_row(outc_hosp)

  out_byage <- outc_total |>
    mutate(age = map2(start_age, end_age, ~ as.list(.x:.y))) |>
    tidyr::unnest(age) |>
    filter(
      age <= settings$max_age + (settings$n_years - 1),
      age >= settings$min_age
    ) |>
    mutate(age = as.integer(age)) |>
    select(age, category, item, outc)

  return(out_byage)
}

prep_data_productivity <- function(data, settings) {
  method <- settings$productivity_method
  if (method != "friction") {
    stop("Only the friction cost method is implemented.")
  }

  labour_byage <- data$labour |>
    mutate(age = map2(min_age, max_age, ~ as.list(.x:.y))) |>
    tidyr::unnest(age) |>
    filter(
      age >= settings$min_age,
      age <= settings$max_age + (settings$n_years - 1)
    ) |>
    mutate(age = as.integer(age)) |>
    select(age, indicator, value) |>
    tidyr::pivot_wider(names_from = "indicator", values_from = value) |>
    mutate(
      mean_daily_prod_hours = participation * (duration / 7),
      mean_lifetime_prod_hours = mean_daily_prod_hours * friction_period
    )

  return(labour_byage)
}

prep_data_nursing_mort <- function(data, qol, probabilistic, iter, settings) {
  outcomes <- data$outcomes |>
    filter(stringr::str_detect(item, "nursing"))

  if (probabilistic == TRUE) {
    outc_gamma <- outcomes |>
      filter(distribution == "gamma") |>
      mutate(
        outc = map2(mean, sd, function(mean, sd) {
          stats::rgamma(iter, shape = (mean^2) / (sd^2), scale = (sd^2) / mean)
        })
      )

    outc_none <- outcomes |>
      filter(distribution == "none") |>
      mutate(outc = map(mean, ~.x))

    outc_cont <- bind_rows(outc_gamma, outc_none)
  } else if (probabilistic == FALSE) {
    outc_cont <- outcomes |>
      mutate(outc = map(mean, ~.x))
  } else {
    stop("`probabilistic` must be TRUE or FALSE.")
  }

  le_outc <- outc_cont |>
    filter(item == "life expectancy nursing homes (years)") |>
    pull(outc)

  return(nursing_qale(le_outc, qol, iter, settings))
}

.nursing_age <- 80

#' Calculate nursing-home (quality-adjusted) life expectancy from one life expectancy value
#'
#' @param le_outc length-1 list whose element is the nursing-home life expectancy in years
#'   (a length-`iter` numeric), i.e. the `outc` cell of that outcome row
#' @param qol prepared QoL data (output of `utilities$prep_qol()`)
#' @param iter number of iterations
#' @param settings settings list (uses n_years and discount_rate$health; not
#'   min_age/max_age)
#' @return a list of length 1 whose one element is a tibble with a row per analysis year
#'   (`year` plus le, disc_le, qale and disc_qale). prep_data() assigns it directly into
#'   `mutate(le_nursing = ...)`, where length 1 makes it repeat for every age.
#'   `calc$results()` keeps the row for `year == selected_year` before calling `calc$mort()`,
#'   as it does for hospital mortality. `calc$mort()` stops if it gets more than one row, so a
#'   caller that skips this step gets an error.
#' @export
nursing_qale <- function(le_outc, qol, iter, settings) {
  qol_periter <- qol |>
    filter(age == .nursing_age) |>
    mutate(qol = map(qol, ~ tibble(iter = 1:iter, qol = .x))) |>
    tidyr::unnest(qol)

  if (nrow(qol_periter) == 0L) {
    stop(
      "prep$nursing_qale(): the prepared quality-of-life table has no row for the nursing-home age (",
      .nursing_age,
      "), so the quality weight for nursing-home life expectancy is missing and ",
      "qale and disc_qale would be NA. utilities$prep_qol() expands the utility norms ",
      "across minage:maxage; check that II.Data/uti/base_utilities.RDS covers age ",
      .nursing_age,
      "."
    )
  }

  le_nursing <- tibble(
    item = "life expectancy nursing homes (years)",
    outc = le_outc
  ) |>
    mutate(
      le = map(outc, ~ tibble(iter = 1:iter, le = .x)),
      age = .nursing_age
    ) |>
    select(age, item, le) |>
    tidyr::unnest(le) |>
    utilities$calculate_discounted_le(
      settings$discount_rate$health,
      n_years = settings$n_years
    )
  qale_nursing <- le_nursing |>
    left_join(qol_periter, by = c("age", "iter")) |>
    group_by(iter) |>
    mutate(age2 = age) |>
    tidyr::nest(le_data = c("age", "le", "year", "disc_le")) |>
    mutate(
      qol_data = map2(qol, age2, ~ tibble(age = .y, qol = list(.x))),
      qale = map2(
        le_data,
        qol_data,
        ~ utilities$calculate_qale(.x, .y, settings$discount_rate$health)
      )
    ) |>
    select(iter, qale) |>
    tidyr::unnest(qale) |>
    arrange(year, iter) |>
    group_by(year) |>
    summarise(
      le = list(le),
      disc_le = list(disc_le),
      qale = list(unlist(qale)),
      disc_qale = list(unlist(disc_qale)),
      .groups = "drop"
    )

  return(list(qale_nursing))
}
