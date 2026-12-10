box::use(dplyr[...])
box::use(IV.Functions / draws)

#' Combine n deterministic vaccine inputs into one set with n values per effectiveness
#'
#' @param vac_list a list of `n` results from one `prep_data_vac()`, all deterministic
#' @param nested_col name of the nested column (`"flu_vac"`, `"covid_vac"`, `"vac_data"`)
#' @param value_col name of the column inside it that holds the effectiveness values
#' @param arg name of the caller's argument, used in error messages
#' @return one result of the same shape, with `stack_n` and `stack_varies` attributes
#' @export
stack_effectiveness <- function(
  vac_list,
  nested_col,
  value_col = "effectiveness",
  arg = "vac_list"
) {
  if (!is.list(vac_list) || length(vac_list) == 0L) {
    stop(
      "vaccine$stack_effectiveness(): `",
      arg,
      "` must be a non-empty list."
    )
  }
  n <- length(vac_list)
  base <- vac_list[[1L]]

  if (!nested_col %in% names(base)) {
    stop(
      "vaccine$stack_effectiveness(): `",
      nested_col,
      "` not found; the input has the columns ",
      paste(names(base), collapse = ", "),
      "."
    )
  }

  keys <- setdiff(names(base), nested_col)
  for (j in seq_len(n)[-1]) {
    if (!identical(names(vac_list[[j]]), names(base))) {
      stop(
        "vaccine$stack_effectiveness(): item ",
        j,
        " of `",
        arg,
        "` has different columns from item 1."
      )
    }
    if (!identical(vac_list[[j]][keys], base[keys])) {
      stop(
        "vaccine$stack_effectiveness(): item ",
        j,
        " of `",
        arg,
        "` differs from item 1 in the columns ",
        paste(keys, collapse = ", "),
        ". Only effectiveness may differ between the items being combined."
      )
    }
  }

  nested <- lapply(vac_list, function(o) o[[nested_col]])
  n_rows <- length(nested[[1L]])
  n_var <- 0L

  out_nested <- vector("list", n_rows)
  for (i in seq_len(n_rows)) {
    tbls <- lapply(nested, function(x) x[[i]])
    inner_keys <- setdiff(names(tbls[[1L]]), value_col)
    for (j in seq_len(n)[-1]) {
      if (!identical(tbls[[j]][inner_keys], tbls[[1L]][inner_keys])) {
        stop(
          "vaccine$stack_effectiveness(): nested row ",
          i,
          " of item ",
          j,
          " differs from item 1 in `",
          paste(inner_keys, collapse = ", "),
          "`."
        )
      }
    }
    stacked <- draws$transpose_cells(
      lapply(tbls, function(t) t[[value_col]]),
      n,
      arg = paste0(nested_col, "[[", i, "]]$", value_col)
    )
    n_var <- n_var + sum(attr(stacked, "varies"))
    tbl <- tbls[[1L]]
    tbl[[value_col]] <- stacked
    out_nested[[i]] <- tbl
  }

  out <- base
  out[[nested_col]] <- out_nested
  attr(out, "stack_n") <- as.integer(n)
  attr(out, "stack_varies") <- as.integer(n_var)
  out
}

#' Lower a vaccine's effectiveness using the relative effect of a reference vaccine
#'
#' @param vac_dat a `prep_data_vac()` result: one row per vaccine, year and month, with a
#'   nested table with outcome, month, year, effectiveness and other columns
#' @param nested_col name of the nested column (`"flu_vac"`, `"covid_vac"`)
#' @param lower named character vector: the names are the `vac_name`s to lower, the values
#'   the `vac_name` of the reference entry for each; every name and reference must be in `vac_dat`
#' @param value_col name of the column that holds the effectiveness values
#' @return `vac_dat` with the effectiveness of the target vaccines replaced; rows, order
#'   and all other columns stay the same
#' @export
lower_effectiveness_by_donor <- function(
  vac_dat,
  nested_col,
  lower,
  value_col = "effectiveness"
) {
  if (!is.character(lower) || length(lower) == 0L || is.null(names(lower))) {
    stop(
      "vaccine$lower_effectiveness_by_donor(): `lower` must be a non-empty named ",
      "character vector (target = reference vaccine)."
    )
  }
  if (!all(c("vac_name", "year", "month", nested_col) %in% names(vac_dat))) {
    stop(
      "vaccine$lower_effectiveness_by_donor(): `vac_dat` needs columns vac_name, year, ",
      "month and `",
      nested_col,
      "`."
    )
  }
  absent <- setdiff(c(names(lower), unname(lower)), vac_dat$vac_name)
  if (length(absent) > 0L) {
    stop(
      "vaccine$lower_effectiveness_by_donor(): not in `vac_dat`: ",
      paste(absent, collapse = ", "),
      ". The reference vaccines must be in the vaccine list and built before this step."
    )
  }

  vac_dat <- ungroup(vac_dat)
  for (target in names(lower)) {
    donor <- lower[[target]]
    for (i in which(vac_dat$vac_name == target)) {
      j <- which(
        vac_dat$vac_name == donor &
          vac_dat$year == vac_dat$year[[i]] &
          (vac_dat$month == vac_dat$month[[i]] |
            (is.na(vac_dat$month) & is.na(vac_dat$month[[i]])))
      )
      if (length(j) != 1L) {
        stop(
          "vaccine$lower_effectiveness_by_donor(): expected exactly one '",
          donor,
          "' row for year ",
          vac_dat$year[[i]],
          ", found ",
          length(j),
          "."
        )
      }
      tgt <- vac_dat[[nested_col]][[i]]
      don <- vac_dat[[nested_col]][[j]]
      inner_keys <- setdiff(names(tgt), value_col)
      if (!identical(tgt[inner_keys], don[inner_keys])) {
        stop(
          "vaccine$lower_effectiveness_by_donor(): '",
          donor,
          "' and '",
          target,
          "' have different outcome, month, year or age group rows, so their effectiveness ",
          "cannot be matched row by row."
        )
      }
      tgt[[value_col]] <- Map(
        function(ve, ve_donor) {
          out <- 1 - ((1 - ve)^2) / (1 - ve_donor)
          out[ve == ve_donor] <- ve[ve == ve_donor]
          if (any(!is.finite(out))) {
            stop(
              "vaccine$lower_effectiveness_by_donor(): non-finite effectiveness for '",
              target,
              "'; the reference effectiveness may be 1."
            )
          }
          out
        },
        tgt[[value_col]],
        don[[value_col]]
      )
      vac_dat[[nested_col]][[i]] <- tgt
    }
  }
  vac_dat
}

#' Extract one variant from combined vaccine inputs
#'
#' @param stacked a result returned by [stack_effectiveness()]
#' @param j which variant to extract, counting from 1
#' @param nested_col name of the nested column
#' @param value_col name of the column inside it that holds the effectiveness values
#' @return a result in the original single-variant shape, without the `stack_n` and `stack_varies` attributes
#' @export
slice_effectiveness <- function(
  stacked,
  j,
  nested_col,
  value_col = "effectiveness"
) {
  n <- attr(stacked, "stack_n")
  if (is.null(n)) {
    stop(
      "vaccine$slice_effectiveness(): `stacked` was not produced by ",
      "vaccine$stack_effectiveness(); run that function first."
    )
  }
  if (length(j) != 1L || is.na(j) || j < 1L || j > n) {
    stop(
      "vaccine$slice_effectiveness(): `j` must be a single index in 1..",
      n,
      ", got ",
      j,
      "."
    )
  }

  out <- stacked
  out[[nested_col]] <- lapply(stacked[[nested_col]], function(tbl) {
    tbl[[value_col]] <- lapply(tbl[[value_col]], function(cell) cell[[j]])
    tbl
  })
  attr(out, "stack_n") <- NULL
  attr(out, "stack_varies") <- NULL
  out
}

#' Read a coverage scenario CSV
#'
#' @param coverage coverage scenario name, read from II.Data/coverage/<coverage>.csv
#' @return the raw coverage table (age_start, age_end, risk.group, coverage)
#' @export
read_coverage <- function(coverage) {
  tibble::as_tibble(utils::read.csv(
    stringr::str_c("II.Data/coverage/", coverage, ".csv"),
    fileEncoding = "latin1"
  ))
}

#' Expand a coverage table from age bands to single years of age
#'
#' @param x a raw coverage table, or several tables bound together
#' @param settings settings (uses min_age, max_age, n_years)
#' @return `x` with one row per single year of age, `age` as an integer, and `risk_group` renamed
#' @export
expand_coverage_ages <- function(x, settings) {
  if (is.null(settings$n_years) || length(settings$n_years) != 1L) {
    stop(
      "expand_coverage_ages(): settings$n_years must be a single value; got ",
      if (is.null(settings$n_years)) "NULL" else deparse(settings$n_years),
      ". Without it the upper age is numeric(0), every row is dropped, and all coverage ",
      "values become NA, which then pass into the costs and QALYs."
    )
  }
  age_ceiling <- settings$max_age + settings$n_years - 1

  out <- x |>
    mutate(age = purrr::map2(age_start, age_end, ~ as.list(.x:.y))) |>
    tidyr::unnest(age) |>
    filter(
      age >= settings$min_age,
      age <= age_ceiling
    ) |>
    mutate(age = as.integer(age)) |>
    rename(risk_group = risk.group)

  absent <- setdiff(seq.int(settings$min_age, age_ceiling), out$age)
  if (length(absent) > 0L) {
    stop(
      "expand_coverage_ages(): the coverage bands do not cover age(s) ",
      paste(absent, collapse = ", "),
      ", which the model needs (min_age ",
      settings$min_age,
      " to max_age + n_years - 1 = ",
      age_ceiling,
      "). The later steps join coverage onto a table that does contain those ages, so a gap ",
      "would give NA coverage and NA population instead of an error. Extend the age_end of the ",
      "last band in the coverage CSV, or lower max_age or n_years."
    )
  }

  out
}

#' A coverage CSV expanded to individual ages
#'
#' @param file coverage file name in II.Data/coverage/, without extension
#' @param settings settings list (gives the minimum and maximum age and `n_years`)
#' @return table with age, risk_group and coverage
#' @export
read_coverage_ages <- function(file, settings) {
  read_coverage(file) |>
    expand_coverage_ages(settings) |>
    select(age, risk_group, coverage)
}

#' Collapse monthly vaccine effectiveness to one annual figure
#'
#' @param effectiveness the monthly effectiveness table of the vaccine (outcome, month, year,
#'   `effectiveness` holding one value per simulation run)
#' @param seasonality the seasonality table of the disease, with `month` and `prop_cases`
#' @param settings settings (uses start_month)
#' @param annual_month value written to the `month` column of the result; see above
#' @return table with outcome, month, effectiveness and year, one row per outcome per season
#' @export
collapse_ve_annual <- function(
  effectiveness,
  seasonality,
  settings,
  annual_month
) {
  effectiveness |>
    left_join(
      select(seasonality, month, prop_cases),
      by = "month"
    ) |>
    mutate(
      eff_year = case_when(
        month >= settings$start_month ~ year + 1,
        month < settings$start_month ~ year
      ),
      weighed_eff = purrr::map2(
        effectiveness,
        prop_cases,
        ~ tibble::tibble(iter = 1:length(.x), effectiveness = .x * .y)
      )
    ) |>
    select(-effectiveness) |>
    tidyr::unnest(weighed_eff) |>
    group_by(iter, eff_year, outcome, across(any_of(.ve_band_cols))) |>
    summarise(
      effectiveness = sum(effectiveness),
      month = annual_month,
      .groups = "drop"
    ) |>
    group_by(outcome, across(any_of(.ve_band_cols)), month, eff_year) |>
    tidyr::nest() |>
    mutate(effectiveness = purrr::map(data, ~ .x$effectiveness)) |>
    ungroup() |>
    select(
      outcome,
      any_of(.ve_band_cols),
      month,
      effectiveness,
      year = eff_year
    )
}

.ve_band_cols <- c("age_min", "age_max", "band")

#' Import a vaccine
#'
#' @param vaccine name of the vaccine
#' @param vaccine_settings_file file in "II.Data/vaccines/" (without extension)
#' @param administration interval (in years) between administrations; 1 = annual
#' @param year_start first year of vaccination, used to date the effectiveness curve
#' @param waning waning method: "linear", "sigmoid" or "none"
#' @param n_years time horizon in years
#' @param probabilistic TRUE or FALSE
#' @param iter number of simulation runs in the probabilistic sensitivity analysis (used when probabilistic == TRUE)
#' @param settings settings list (uses start_month)
#' @param types adverse-event types to sample (see calculate_ae_probs()). Defaults to the four
#'   standard types; `character(0)` samples no adverse events
#' @param ve_draws optional: the entry for this file from [draw_ve()], a named list of
#'   outcome -> `numeric(iter)`. The same entry is used for every vaccine, age group, risk
#'   group and offer year that reads from the same YAML. `NULL` (the default) samples here, and is
#'   what every deterministic run gets. For an outcome that differs by age group the entry is
#'   `list(bands, draws)`, with one sample per age group.
#' @return a list with information on the vaccine: name, effectiveness (a table by
#'   outcome, month and year, with one value per simulation run and, when the file has age-group
#'   specific effectiveness (see [ve_file_banded()]), `age_min`/`age_max`/`band` columns for every age group),
#'   adverse_events (the calculate_ae_probs() output; all zeros for YAMLs without an
#'   `adverse_events` block) and vaccination_month. The result has no cost or price
#' @export
import_vaccine <- function(
  vaccine,
  vaccine_settings_file,
  administration,
  year_start,
  waning,
  n_years,
  probabilistic,
  iter,
  settings,
  types = ae_types(),
  ve_draws = NULL
) {
  input <- yaml::read_yaml(stringr::str_c(
    "II.Data/vaccines/",
    vaccine_settings_file,
    ".yaml"
  ))
  band_cols <- ve_file_banded(input)
  effectiveness <- purrr::map2(
    names(input$effect),
    input$effect,
    ~ calc_vaccine_effect(
      name = .x,
      dat = .y,
      administration = administration,
      waning = waning,
      n_years = n_years,
      probabilistic = probabilistic,
      iter = iter,
      ve_draw = .ve_draw_for(ve_draws, .x, vaccine_settings_file, iter),
      band_cols = band_cols,
      file = vaccine_settings_file
    )
  ) |>
    purrr::list_rbind() |>
    mutate(
      date = lubridate::as_date(stringr::str_c(
        year_start,
        "-",
        settings$start_month,
        "-01"
      )) +
        base::months(month - 1),
      month = lubridate::month(date),
      year = lubridate::year(date)
    ) |>
    select(-date)

  adverse_events <- calculate_ae_probs(
    input$adverse_events,
    probabilistic,
    iter,
    types = types
  )

  vaccine_obj <- list(
    name = input$name,
    effectiveness = effectiveness,
    adverse_events = adverse_events,
    vaccination_month = settings$start_month
  )

  return(vaccine_obj)
}

#' The standard adverse-event types
#'
#' @return character vector of AE type names
#' @export
ae_types <- function() {
  c("grade3_local", "grade3_systemic", "grade4_local", "grade4_systemic")
}

.ae_beta_shapes <- function(x, type = "") {
  point <- x$nom / x$denom
  se <- if (!is.null(x$se)) x$se else 0

  if (!is.finite(se) || se <= 0) {
    return(c(shape1 = x$nom, shape2 = x$denom - x$nom))
  }

  nu <- point * (1 - point) / se^2 - 1
  if (!is.finite(nu) || nu <= 0) {
    stop(
      "vaccine$calculate_ae_probs(): the adverse-event entry",
      if (nzchar(type)) paste0(" `", type, "`") else "",
      " asks for a beta distribution with mean ",
      format(point),
      " and se ",
      format(se),
      ", but a beta distribution cannot have that spread at that mean. It needs ",
      "se^2 < mean * (1 - mean), so se must be below ",
      format(sqrt(point * (1 - point))),
      ". Check the se and the nom/denom in the YAML file."
    )
  }

  c(shape1 = point * nu, shape2 = (1 - point) * nu)
}

#' Sample adverse-event probabilities per vaccine
#'
#' @param ae_input the `adverse_events` list from the YAML (may be NULL)
#' @param probabilistic TRUE or FALSE for probabilistic mode
#' @param iter number of simulation runs, only used if probabilistic == TRUE
#' @param types character vector of adverse-event types to sample, in order. Defaults to the four
#'   standard types (see ae_types()). Pass `character(0)` to sample none
#' @return named list of adverse-event probabilities, one element per entry of `types`
#' @export
calculate_ae_probs <- function(
  ae_input,
  probabilistic,
  iter,
  types = ae_types()
) {
  draw_one <- function(x, type = "") {
    if (is.null(x) || is.null(x$denom) || x$denom == 0 || is.null(x$nom)) {
      point <- 0
    } else {
      point <- x$nom / x$denom
    }
    dist <- if (!is.null(x$distribution)) x$distribution else "none"

    if (probabilistic) {
      if (
        dist == "beta" &&
          !is.null(x$nom) &&
          x$nom > 0 &&
          !is.null(x$denom) &&
          x$denom > x$nom
      ) {
        shp <- .ae_beta_shapes(x, type)
        stats::rbeta(iter, shape1 = shp[["shape1"]], shape2 = shp[["shape2"]])
      } else if (dist == "truncnorm") {
        se <- if (!is.null(x$se)) x$se else 0
        truncnorm::rtruncnorm(iter, a = 0, b = 1, mean = point, sd = se)
      } else {
        rep(point, iter)
      }
    } else {
      point
    }
  }

  stats::setNames(lapply(types, function(t) draw_one(ae_input[[t]], t)), types)
}

#' Import flu vaccine
#'
#' @param vaccine name of the vaccine
#' @param vaccine_settings_file file in "II.Data/vaccines/" (without extension)
#' @param administration interval (in years) between administrations; 1 = annual
#' @param year_start first year of vaccination, used to date the effectiveness curve
#' @param waning waning method: "linear", "sigmoid" or "none"
#' @param n_years time horizon in years
#' @param probabilistic TRUE or FALSE
#' @param iter number of simulation runs in the probabilistic sensitivity analysis (used when probabilistic == TRUE)
#' @param settings settings list (uses start_month)
#' @param ve_draws optional effectiveness values sampled beforehand for this file; see
#'   [import_vaccine()] and [draw_ve()].
#' @return a list with information on the vaccine (see import_vaccine())
#' @export
import_flu_vaccine <- function(
  vaccine,
  vaccine_settings_file,
  administration,
  year_start,
  waning,
  n_years,
  probabilistic,
  iter,
  settings,
  ve_draws = NULL
) {
  if (administration != 1 | n_years != 1) {
    warning(
      "The flu vaccine is not given once per year over one year; check this is intended."
    )
  }

  flu_vaccine <- import_vaccine(
    vaccine = vaccine,
    vaccine_settings_file = vaccine_settings_file,
    administration = administration,
    year_start = year_start,
    waning = waning,
    n_years = n_years,
    probabilistic = probabilistic,
    iter = iter,
    settings = settings,
    ve_draws = ve_draws
  )

  return(flu_vaccine)
}

calc_vaccine_effect <- function(
  name,
  dat,
  administration,
  waning,
  n_years,
  probabilistic = FALSE,
  iter,
  ve_draw = NULL,
  band_cols = FALSE,
  file = ""
) {
  bands <- read_ve_initial(dat, name, file)

  curve_for <- function(i) {
    point <- bands$point[[i]]
    if (probabilistic == TRUE & point != 0) {
      lower <- bands$low[[i]]
      upper <- bands$high[[i]]
    } else {
      lower <- upper <- NA
    }
    initial <- point
    draw <- .ve_band_draw(ve_draw, bands$band[[i]], name, file)

    if (waning == "linear") {
      calculate_waning_linear(
        initial,
        dat$linear_waning_stable,
        dat$linear_waning_zero,
        lower = lower,
        upper = upper,
        iter = iter,
        draw = draw
      )
    } else if (waning == "sigmoid") {
      calculate_waning_sigmoid(
        initial,
        dat$sigmoid_waning_stable,
        dat$sigmoid_waning_zero,
        lower = lower,
        upper = upper,
        iter = iter,
        draw = draw
      )
    } else if (waning == "none") {
      calculate_waning_linear(
        initial,
        n_years * 12,
        (n_years * 12) + 24,
        lower = lower,
        upper = upper,
        iter = iter,
        draw = draw
      )
    } else {
      stop("waning type not supported")
    }
  }

  analysis_months <- rep(
    1:(administration * 12),
    ceiling(n_years / administration)
  )[1:(n_years * 12)]

  one_band <- function(i) {
    curve_for(i) |>
      slice(analysis_months) |>
      mutate(outcome = name, month = dplyr::row_number()) |>
      select(outcome, month, effectiveness)
  }

  if (!band_cols) {
    return(one_band(1L))
  }
  return(
    purrr::map(seq_len(nrow(bands)), function(i) {
      one_band(i) |>
        mutate(
          age_min = bands$age_min[[i]],
          age_max = bands$age_max[[i]],
          band = bands$band[[i]],
          .after = outcome
        )
    }) |>
      purrr::list_rbind()
  )
}

calculate_sigmoid_fun <- function(x, L, x0, k) {
  L / (1 + exp(k * (x - x0)))
}

calculate_waning_sigmoid <- function(
  effectiveness,
  months_stable,
  months_zero,
  lower,
  upper,
  iter,
  draw = NULL
) {
  x <- 0:(months_zero - 1)
  x0 <- (months_stable + (0.5 * (months_zero - months_stable)))
  k <- months_stable / months_zero

  if (!is.null(draw)) {
    effectiveness_start <- draw
  } else if (!is.na(lower) & !is.na(upper)) {
    effectiveness_start <- calculate_prob_ve(effectiveness, lower, upper, iter)
  } else {
    effectiveness_start <- effectiveness
  }

  denom <- 1 + exp(k * (x - x0))
  n_iter <- length(effectiveness_start)

  eff <- rep(effectiveness_start, times = months_zero) /
    rep(denom, each = n_iter)
  dim(eff) <- c(n_iter, months_zero)

  ret <- tibble(
    month = seq_len(months_zero),
    effectiveness = lapply(seq_len(months_zero), function(m) eff[, m])
  )

  return(ret)
}

calculate_waning_linear <- function(
  effectiveness,
  months_stable,
  months_zero,
  lower,
  upper,
  iter,
  draw = NULL
) {
  if (effectiveness == 0) {
    effectiveness_start <- effectiveness
  } else if (!is.null(draw)) {
    effectiveness_start <- draw
  } else if (!is.na(lower) & !is.na(upper)) {
    effectiveness_start <- calculate_prob_ve(effectiveness, lower, upper, iter)
  } else {
    effectiveness_start <- effectiveness
  }

  n_months_decline <- months_zero - months_stable
  monthly_decline <- effectiveness_start / n_months_decline

  n_iter <- length(effectiveness_start)

  eff <- matrix(NA_real_, nrow = n_iter, ncol = months_zero)

  if (months_stable > 0L) {
    eff[, seq_len(months_stable)] <- effectiveness_start
  }

  if (n_months_decline > 0L) {
    dec <- rep(effectiveness_start, times = n_months_decline) -
      (rep(seq_len(n_months_decline), each = n_iter) *
        rep(monthly_decline, times = n_months_decline))
    dim(dec) <- c(n_iter, n_months_decline)
    eff[, months_stable + seq_len(n_months_decline)] <- dec
  }

  ret <- tibble(
    month = seq_len(months_zero),
    effectiveness = lapply(seq_len(months_zero), function(m) eff[, m])
  )

  return(ret)
}

#' Calculate probabilistic vaccine efficacy
#'
#' @param point point estimate (mean)
#' @param lower lower estimate of the CI
#' @param upper upper estimate of the CI
#' @param iter number of simulation runs
#' @return numeric vector of length `iter`: random samples of the vaccine efficacy
#' @export
calculate_prob_ve <- function(point, lower, upper, iter = 1) {
  upper <- 1 - upper
  lower <- 1 - lower
  point <- 1 - point

  log_sd <- (log(lower) - log(upper)) / (2 * 1.96)
  log_mean <- log(point)

  pre <- stats::rnorm(iter, mean = log_mean, sd = log_sd)

  ve <- 1 - exp(pre)

  return(ve)
}

#' Read the initial effectiveness of one outcome, in either YAML format
#'
#' @param dat the entry of one outcome from a parsed vaccine YAML (`input$effect[[outcome]]`)
#' @param outcome the outcome name, for error messages
#' @param file the name of the vaccine settings file, for error messages
#' @return table with age_min, age_max, band, point, low, high and ref, one row per age group
#' @export
read_ve_initial <- function(dat, outcome = "", file = "") {
  where <- paste0("vaccine file '", file, "', outcome '", outcome, "'")
  init <- dat$initial
  if (is.null(init)) {
    stop(
      "vaccine$read_ve_initial(): ",
      where,
      " has no `initial:` entry. A missing entry used to be read as zero effectiveness; ",
      "write `point: 0` if zero is what you mean."
    )
  }

  if (!is.null(names(init))) {
    if (is.null(init$point)) {
      stop(
        "vaccine$read_ve_initial(): ",
        where,
        " has no `point` in `initial:`."
      )
    }
    return(tibble::tibble(
      age_min = 0,
      age_max = Inf,
      band = "all",
      point = init$point,
      low = if (is.null(init$low)) NA_real_ else init$low,
      high = if (is.null(init$high)) NA_real_ else init$high,
      ref = if (is.null(init$ref)) NA_character_ else as.character(init$ref)
    ))
  }

  if (length(init) == 0L) {
    stop(
      "vaccine$read_ve_initial(): ",
      where,
      " has an empty list of age groups."
    )
  }
  rows <- lapply(seq_along(init), function(i) {
    b <- init[[i]]
    if (!is.list(b) || is.null(names(b))) {
      stop(
        "vaccine$read_ve_initial(): ",
        where,
        " age group ",
        i,
        " must list min_age, max_age, point, low, high and ref."
      )
    }
    for (nm in c("min_age", "max_age", "point")) {
      if (is.null(b[[nm]])) {
        stop(
          "vaccine$read_ve_initial(): ",
          where,
          " age group ",
          i,
          " has no `",
          nm,
          "`."
        )
      }
    }
    tibble::tibble(
      age_min = as.numeric(b$min_age),
      age_max = as.numeric(b$max_age),
      point = as.numeric(b$point),
      low = if (is.null(b$low)) NA_real_ else as.numeric(b$low),
      high = if (is.null(b$high)) NA_real_ else as.numeric(b$high),
      ref = if (is.null(b$ref)) NA_character_ else as.character(b$ref)
    )
  })
  out <- dplyr::bind_rows(rows)

  whole <- function(x) is.infinite(x) | x == floor(x)
  if (!all(whole(out$age_min) & whole(out$age_max))) {
    stop(
      "vaccine$read_ve_initial(): ",
      where,
      " age group limits must be whole years."
    )
  }
  if (any(out$age_max < out$age_min)) {
    stop(
      "vaccine$read_ve_initial(): ",
      where,
      " has an age group with max_age below min_age."
    )
  }
  if (is.unsorted(out$age_min, strictly = TRUE)) {
    stop(
      "vaccine$read_ve_initial(): ",
      where,
      " age groups must be listed by increasing min_age."
    )
  }
  n <- nrow(out)
  if (n > 1L) {
    nxt <- out$age_min[-1]
    prv <- out$age_max[-n]
    if (any(nxt <= prv)) {
      i <- which(nxt <= prv)[1]
      stop(
        "vaccine$read_ve_initial(): ",
        where,
        " age groups overlap: age ",
        nxt[i],
        " is in two age groups."
      )
    }
    if (any(nxt > prv + 1)) {
      i <- which(nxt > prv + 1)[1]
      stop(
        "vaccine$read_ve_initial(): ",
        where,
        " has a gap between age groups: ages ",
        prv[i] + 1,
        "-",
        nxt[i] - 1,
        " have no effectiveness."
      )
    }
  }

  out |>
    mutate(band = paste0(age_min, "-", age_max), .after = age_max)
}

#' Does a parsed vaccine YAML have effectiveness by age group?
#'
#' @param input a parsed vaccine YAML (`yaml::read_yaml()` result)
#' @return TRUE when `initial:` is a list of age groups for at least one outcome
#' @export
ve_file_banded <- function(input) {
  any(vapply(
    input$effect,
    function(dat) !is.null(dat$initial) && is.null(names(dat$initial)),
    logical(1)
  ))
}

#' Keep the effectiveness rows that apply at one age
#'
#' @param effectiveness table with `outcome`, `effectiveness` and optionally
#'   `age_min`/`age_max`/`band`
#' @param age the age at vaccination (a single number)
#' @param caller name used in error messages
#' @return `effectiveness`, reduced to one row per outcome
#' @export
select_ve_age <- function(effectiveness, age, caller = "select_ve_age()") {
  if (!"age_min" %in% names(effectiveness)) {
    return(effectiveness)
  }
  if (length(age) != 1L || is.na(age)) {
    stop(
      caller,
      ": the effectiveness of this vaccine differs by age group, so a single non-missing ",
      "`age` is needed to choose the age group."
    )
  }
  keep <- effectiveness$age_min <= age & effectiveness$age_max >= age
  out <- effectiveness[keep, , drop = FALSE]
  outcomes <- unique(effectiveness$outcome)
  counts <- tabulate(match(out$outcome, outcomes), nbins = length(outcomes))
  if (any(counts != 1L)) {
    bad <- outcomes[counts != 1L]
    stop(
      caller,
      ": age ",
      age,
      " matches ",
      paste0(counts[counts != 1L], collapse = "/"),
      " effectiveness age group(s) for outcome(s) ",
      paste(bad, collapse = ", "),
      "; it needs exactly one. The age groups do not cover this age."
    )
  }
  out
}

#' Check that the age groups cover the modelled age range
#'
#' @param effectiveness table with `outcome` and optionally `age_min`/`age_max`
#' @param lo,hi the youngest and oldest modelled age
#' @param where description used in the error message
#' @return `effectiveness`, invisibly
#' @export
require_ve_band_coverage <- function(effectiveness, lo, hi, where) {
  if (!"age_min" %in% names(effectiveness)) {
    return(invisible(effectiveness))
  }
  rng <- effectiveness |>
    distinct(outcome, age_min, age_max) |>
    summarise(lo_b = min(age_min), hi_b = max(age_max), .by = outcome) |>
    filter(lo_b > lo | hi_b < hi)
  if (nrow(rng) > 0L) {
    stop(
      "vaccine: the effectiveness by age group for ",
      where,
      " does not cover the modelled ages ",
      lo,
      "-",
      hi,
      ": ",
      paste0(rng$outcome, " covers ", rng$lo_b, "-", rng$hi_b, collapse = "; "),
      ". Extend the age groups in the vaccine YAML."
    )
  }
  invisible(effectiveness)
}

#' Apply a one-way sensitivity multiplier by age group
#'
#' @param effectiveness table with `outcome`, `band` and a column `effectiveness` with the values
#' @param outcomes the outcome(s) to scale
#' @param multiplier named numeric vector, names = age group labels
#' @param caller name used in error messages
#' @return `effectiveness` with the targeted values scaled
#' @export
apply_ve_band_multiplier <- function(
  effectiveness,
  outcomes,
  multiplier,
  caller
) {
  if (is.null(names(multiplier)) || anyNA(names(multiplier))) {
    stop(
      caller,
      ": a sensitivity analysis multiplier of length ",
      length(multiplier),
      " must be named by age group."
    )
  }
  if (!"band" %in% names(effectiveness)) {
    stop(
      caller,
      ": a multiplier by age group was supplied for a vaccine whose effectiveness ",
      "does not differ by age group."
    )
  }
  sel <- effectiveness$outcome %in% outcomes
  bands_sel <- effectiveness$band[sel]
  missing_m <- setdiff(unique(bands_sel), names(multiplier))
  unused_m <- setdiff(names(multiplier), unique(bands_sel))
  if (length(missing_m) > 0L || length(unused_m) > 0L) {
    stop(
      caller,
      ": the age groups of the sensitivity analysis multiplier (",
      paste(names(multiplier), collapse = ", "),
      ") do not match the effectiveness age groups (",
      paste(unique(bands_sel), collapse = ", "),
      ") of outcome(s) ",
      paste(outcomes, collapse = ", "),
      "."
    )
  }
  effectiveness$effectiveness[sel] <- purrr::map2(
    effectiveness$effectiveness[sel],
    unname(multiplier[bands_sel]),
    ~ .x * .y
  )
  effectiveness
}

#' The distinct vaccine settings files that a vaccine list refers to
#'
#' @param catalogue a vaccine list, e.g. `settings$flu$vaccines`, or a list of such lists
#' @return character vector of distinct settings file names, sorted
#' @export
ve_draw_files <- function(catalogue) {
  files <- unlist(
    lapply(catalogue, function(v) {
      if (is.list(v) && !is.null(v$settings_file)) {
        as.character(v$settings_file)
      } else if (is.list(v)) {
        ve_draw_files(v)
      } else {
        character(0)
      }
    }),
    use.names = FALSE
  )
  sort(unique(files))
}

#' Sample vaccine effectiveness once per YAML file per simulation run
#'
#' @param settings_files character vector of settings file names, e.g. from [ve_draw_files()]
#' @param probabilistic if FALSE, returns `NULL` and uses no random numbers
#' @param iter number of simulation runs
#' @return `NULL` when deterministic; otherwise a named list: file, then outcome, then
#'   `numeric(iter)` or `NULL`
#' @export
draw_ve <- function(settings_files, probabilistic, iter) {
  if (!isTRUE(probabilistic)) {
    return(NULL)
  }
  files <- sort(unique(as.character(settings_files)))
  if (length(files) == 0L) {
    return(stats::setNames(list(), character(0)))
  }
  out <- lapply(files, function(f) {
    path <- stringr::str_c("II.Data/vaccines/", f, ".yaml")
    if (!file.exists(path)) {
      stop(
        "vaccine$draw_ve(): no vaccine file at '",
        path,
        "'. The vaccine list names a settings_file that does not exist."
      )
    }
    input <- yaml::read_yaml(path)
    draw_one <- function(point, lower, upper) {
      if (is.null(point) || is.na(point) || point == 0) {
        return(NULL)
      }
      if (is.null(lower) || is.null(upper) || is.na(lower) || is.na(upper)) {
        return(NULL)
      }
      calculate_prob_ve(point, lower, upper, iter)
    }
    lapply(stats::setNames(nm = names(input$effect)), function(outcome) {
      bands <- read_ve_initial(input$effect[[outcome]], outcome, f)
      if (identical(bands$band, "all")) {
        return(draw_one(bands$point, bands$low, bands$high))
      }
      band_draws <- lapply(seq_len(nrow(bands)), function(i) {
        draw_one(bands$point[[i]], bands$low[[i]], bands$high[[i]])
      })
      names(band_draws) <- bands$band
      if (all(vapply(band_draws, is.null, logical(1)))) {
        return(NULL)
      }
      list(bands = bands[c("age_min", "age_max", "band")], draws = band_draws)
    })
  })
  stats::setNames(out, files)
}

#' Take the entry of one file from a [draw_ve()] result
#'
#' @param ve_draws a [draw_ve()] result, or `NULL` for a deterministic run
#' @param settings_file the settings file name of the vaccine
#' @param caller name used in the error message
#' @return the samples per outcome for the file, or `NULL` when `ve_draws` is `NULL`
#' @export
file_ve_draws <- function(ve_draws, settings_file, caller) {
  if (is.null(ve_draws)) {
    return(NULL)
  }
  file <- as.character(settings_file)
  if (!file %in% names(ve_draws)) {
    stop(
      caller,
      "$prep_data_vac(): the supplied ve_draws does not cover vaccine file '",
      file,
      "'. It holds: ",
      paste(names(ve_draws), collapse = ", "),
      ". Build it from all vaccine lists that this run uses. Samples built for one list and ",
      "reused for another would leave this vaccine at its point estimate inside a ",
      "probabilistic run, without a message."
    )
  }
  ve_draws[[file]]
}

.ve_draw_for <- function(file_draws, outcome, file, iter) {
  if (is.null(file_draws)) {
    return(NULL)
  }
  if (!outcome %in% names(file_draws)) {
    stop(
      "vaccine$import_vaccine(): the supplied ve_draws for '",
      file,
      "' has no entry for outcome '",
      outcome,
      "'. A missing outcome would fall back to the point estimate, which is a fixed ",
      "effectiveness inside a probabilistic run. Rebuild the samples with vaccine$draw_ve() ",
      "for the same files that the vaccine list names."
    )
  }
  draw <- file_draws[[outcome]]
  cells <- if (is.list(draw)) draw$draws else list(draw)
  for (cell in cells) {
    if (!is.null(cell) && length(cell) != iter) {
      stop(
        "vaccine$import_vaccine(): the supplied ve_draws for '",
        file,
        "' outcome '",
        outcome,
        "' holds ",
        length(cell),
        " values but iter is ",
        iter,
        ". The number of values must equal iter."
      )
    }
  }
  draw
}

.ve_band_draw <- function(ve_draw, band, outcome, file) {
  if (is.null(ve_draw)) {
    return(NULL)
  }
  banded_draw <- is.list(ve_draw)
  if (banded_draw != !identical(band, "all")) {
    stop(
      "vaccine$import_vaccine(): the supplied ve_draws for '",
      file,
      "' outcome '",
      outcome,
      if (banded_draw) {
        "' has age groups but the outcome in the vaccine file does not."
      } else {
        "' has no age groups but the outcome in the vaccine file does."
      },
      " Rebuild the samples with vaccine$draw_ve() from the current YAML."
    )
  }
  if (!banded_draw) {
    return(ve_draw)
  }
  if (!band %in% names(ve_draw$draws)) {
    stop(
      "vaccine$import_vaccine(): the supplied ve_draws for '",
      file,
      "' outcome '",
      outcome,
      "' has no age group '",
      band,
      "' (it holds ",
      paste(names(ve_draw$draws), collapse = ", "),
      "). Rebuild the samples with vaccine$draw_ve() from the current YAML."
    )
  }
  ve_draw$draws[[band]]
}

.zero_admin <- function(costs) {
  i <- which(costs$cost_item == "administration costs")
  if (length(i)) {
    costs$cost[i] <- list(0)
  }
  costs
}

.add_vaccine_row <- function(costs, price) {
  newvals <- list(
    cost_category = "vaccination",
    cost_item = "vaccine",
    cost = list(price),
    perspective_hc = TRUE,
    perspective_soc = TRUE
  )
  cols <- lapply(names(costs), function(nm) {
    col <- costs[[nm]]
    if (nm %in% names(newvals)) {
      c(col, newvals[[nm]])
    } else if (is.list(col)) {
      c(col, list(NULL))
    } else {
      c(col, col[NA_integer_][1L])
    }
  })
  tibble::new_tibble(
    stats::setNames(cols, names(costs)),
    nrow = nrow(costs) + 1L
  )
}

#' Add the vaccine cost row to a prepared cost table, optionally setting administration costs to zero
#'
#' @param costs prepared cost table for one disease (already has one "administration costs"
#'   row and no "vaccine" row)
#' @param price vaccine price, a single number (0 for no vaccine)
#' @param charge_admin logical; `TRUE` keeps the administration cost, `FALSE` sets it to zero
#' @return `costs` with one extra "vaccine" row, and its "administration costs" rows set to 0
#'   when `charge_admin` is `FALSE`
#' @export
add_vaccine_costs <- function(costs, price, charge_admin) {
  out <- .add_vaccine_row(costs, price)
  if (!charge_admin) {
    out <- .zero_admin(out)
  }
  out
}
