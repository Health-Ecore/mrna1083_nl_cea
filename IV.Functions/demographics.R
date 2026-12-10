box::use(dplyr[...])

#' Create the starting population from CBS data
#'
#' @param settings settings with the population and the time period of the analysis
#' @param time_interval only "year" (the default) is accepted; "month" gives an error
#' @param years `"start"` (default) for the starting year only, or `"horizon"` for all
#'   years in `settings$n_years`
#' @return a table (year, month, age, population); month is always NA.
#'   One row per age in `"start"` mode; one row per analysis year and age in `"horizon"` mode
#' @export
initialize_population <- function(
  settings,
  time_interval = "year",
  years = "start"
) {
  if (time_interval == "month") {
    stop(
      'initialize_population(): time_interval = "month" is not supported. The probabilities ',
      "have no month dimension; only yearly time steps are possible."
    )
  }
  if (!(length(years) == 1L && years %in% c("start", "horizon"))) {
    stop(
      'initialize_population(): `years` must be "start" (the starting year only) or ',
      '"horizon" (all analysis years).'
    )
  }
  if (years == "horizon" && !(settings$cohort_type %in% c("closed", "open"))) {
    stop(
      'initialize_population(): cohort_type must be "closed" or "open", not "',
      settings$cohort_type,
      '". Without it the age range per analysis year is not defined.'
    )
  }
  if (settings$max_age + (settings$n_years - 1) > 98) {
    stop("The maximum age in the analysis exceeds 98, which is not supported.")
  }

  pop_data <- create_popdata(settings = settings)

  if (years == "start") {
    analysis_ages <- settings$min_age:settings$max_age
    pop_init <- tibble(
      year = settings$start_year + 1,
      starting_age = analysis_ages
    )
  } else {
    analysis_years <- (settings$start_year + 1):(settings$start_year +
      settings$n_years)

    pop_init <- purrr::map2(
      analysis_years,
      seq_along(analysis_years),
      function(analysis_year, i) {
        starting_age <- if (settings$cohort_type == "closed") {
          (settings$min_age + (i - 1)):(settings$max_age + (i - 1))
        } else {
          settings$min_age:(settings$max_age + (i - 1))
        }
        tibble(year = analysis_year, starting_age = starting_age)
      }
    ) |>
      purrr::list_rbind()
  }

  pop_ret <- pop_init |>
    left_join(pop_data$pop_size, by = c("year", "starting_age" = "age")) |>
    mutate(month = NA) |>
    arrange(year, month) |>
    select(year, month, age = starting_age, population)

  return(pop_ret)
}

#' Add nursing home data
#'
#' @param x population created with initialize_population()
#' @return `x` with a `prop_nursing` column (proportion of the age group living in a
#'   nursing home); ages 95 and older get the value for age 95
#' @export
add_nursinghomes <- function(x) {
  data_import <- arrow::open_dataset("II.Data/demographics/nursing_home") |>
    collect() |>
    select(min_age, prop_nursing)

  ret <- x |>
    mutate(
      min_age = case_when(
        age >= 95 ~ as.integer(95),
        age < 95 ~ as.integer(age)
      )
    ) |>
    left_join(data_import, by = "min_age") |>
    select(-min_age)

  return(ret)
}

#' Add risk stratification
#'
#' @param x population table
#' @param settings settings
#' @return `x` with a `risk_group` column. When settings$risk_stratification is TRUE the
#'   population is split into "high" and "low" risk rows, scaled by the high-risk
#'   proportion; otherwise everyone is in one "average" group
#' @export
add_highrisk <- function(x, settings) {
  if (settings$risk_stratification == TRUE) {
    data_import <- arrow::open_dataset(
      "II.Data/demographics/high_risk_population"
    ) |>
      collect() |>
      mutate(age = purrr::map2(min_age, max_age, ~ .x:.y)) |>
      select(age, prop) |>
      tidyr::unnest(age)

    scale_pop <- function(d, label, share_of_prop) {
      share <- share_of_prop(d$prop)
      d$risk_group <- label
      d$population <- d$population * share
      if ("population_iter" %in% names(d)) {
        d$population_iter <- purrr::map2(d$population_iter, share, ~ .x * .y)
      }
      select(d, -prop)
    }

    joined <- left_join(x, data_import, by = "age")
    pop_high <- scale_pop(joined, "high", function(p) p)
    pop_low <- scale_pop(joined, "low", function(p) 1 - p)

    ret <- bind_rows(
      pop_high,
      pop_low
    ) |>
      arrange(year, month, age, risk_group)
  } else {
    ret <- x |>
      mutate(risk_group = "average")
  }

  return(ret)
}

#' Load population data
#'
#' @param settings settings (uses min_age, start_year, n_years)
#' @return a named list with `pop_size` (population by year and age over the
#'   time horizon) and `mort_prob` (survival and mortality probabilities by age)
#' @export
create_popdata <- function(settings) {
  ret <- list(
    pop_size = arrow::open_dataset(
      "II.Data/demographics/demographics_saved"
    ) |>
      collect() |>
      filter(
        age >= settings$min_age,
        year %in%
          (settings$start_year):(settings$start_year + settings$n_years + 1)
      ) |>
      group_by(year, age) |>
      summarise(population = sum(population), .groups = "drop"),
    mort_prob = arrow::open_dataset(
      "II.Data/demographics/prob_survival"
    ) |>
      collect()
  )

  return(ret)
}

#' Drop empty age groups and add age category, date and season
#'
#' @param pop the combined population table
#' @param settings settings (`start_month` sets where the season starts)
#' @return `pop` without rows of zero population, with age_cat, date, season and strategy as a factor
#' @export
finalize_population <- function(pop, settings) {
  if (any(pop$age < 50)) {
    stop(
      "demographics$finalize_population(): `pop` has ages below 50 (minimum ",
      min(pop$age),
      "), but the age categories (50-59, 60-69, 70-79, 80+) are for people aged 50 and ",
      "older. An analysis with younger ages needs its own categories; otherwise they ",
      "would be labelled \"50-59\"."
    )
  }

  pop |>
    filter(population != 0) |>
    mutate(
      age_cat = case_when(
        age < 60 ~ "50-59",
        age < 70 ~ "60-69",
        age < 80 ~ "70-79",
        age >= 80 ~ "80+"
      ),
      date = case_when(
        is.na(month) ~
          lubridate::as_date(stringr::str_c(year, "-", "01", "-", "01")),
        !(is.na(month)) ~
          lubridate::as_date(stringr::str_c(year, "-", month, "-", "01"))
      ),
      season = case_when(
        is.na(month) ~
          stringr::str_c(
            lubridate::year(date) - 1,
            " - ",
            lubridate::year(date)
          ),
        lubridate::month(date) >= settings$start_month ~
          stringr::str_c(
            lubridate::year(date),
            " - ",
            lubridate::year(date) + 1
          ),
        lubridate::month(date) < settings$start_month ~
          stringr::str_c(
            lubridate::year(date) - 1,
            " - ",
            lubridate::year(date)
          )
      ),
      season = as.factor(season),
      strategy = as.factor(strategy)
    )
}
