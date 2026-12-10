box::use(dplyr[...])
box::use(IV.Functions / currency_cbs)
box::use(IV.Functions / cbs_demography)
box::use(IV.Functions / discounting)

#' Import PAID unrelated future medical costs
#'
#' @param currency_year price year to convert the PAID values (in 2017 euros) to
#' @return a table (age, category, sex, value) of unrelated medical costs, where
#'   category is "Last year" or "Other years" of life, in prices of `currency_year`
#' @export
import <- function(currency_year) {
  paid_currency_year <- 2017

  import <- readxl::read_excel(
    path = "II.Data/PAID/PAID__Future costs.xlsx",
    sheet = "Unrelated costs"
  ) |>
    rename(
      age = Age,
      men_lastyear = Last.year.of.life.men,
      women_lastyear = Last.year.of.life.women,
      men_otheryears = Other.years.of.life.men,
      women_otheryears = Other.years.of.life.women
    ) |>
    tidyr::pivot_longer(
      cols = 2:5,
      values_to = "value",
      names_to = "colname"
    ) |>
    mutate(
      sex = if_else(stringr::str_sub(colname, 1, 1) == "m", "men", "women"),
      category = if_else(
        stringr::str_sub(colname, -1, -1) == "s",
        "Other years",
        "Last year"
      ),
      value = currency_cbs$convert_cpi(
        value,
        year_in = paid_currency_year,
        year_out = currency_year
      )
    ) |>
    select(age, category, sex, value)

  return(import)
}

#' Nursing-home life expectancy from the outcomes tables
#'
#' @param settings the settings
#' @param diseases the diseases to read, e.g. `c("flu", "covid")`
#' @return a single number: the largest nursing-home life expectancy across `diseases`
#' @export
nursing_le_for <- function(settings, diseases) {
  item <- "life expectancy nursing homes (years)"
  vals <- vapply(
    diseases,
    function(d) {
      name <- settings[[d]]$outcomes
      if (is.null(name)) {
        stop(
          "paid$nursing_le_for(): settings$",
          d,
          "$outcomes is missing, so the nursing-home life expectancy cannot be read."
        )
      }
      path <- stringr::str_c("II.Data/", d, "/outcomes/", name, ".csv")
      tbl <- utils::read.csv(path, fileEncoding = "latin1")
      v <- unique(tbl$mean[tbl$item == item])
      if (length(v) != 1L || is.na(v)) {
        stop(
          "paid$nursing_le_for(): expected exactly one `",
          item,
          "` value in ",
          path,
          ", found ",
          length(v),
          "."
        )
      }
      as.numeric(v)
    },
    numeric(1)
  )
  max(vals)
}

#' Unrelated medical cost averted by preventing a nursing-home death
#'
#' @param age age at death
#' @param le remaining life expectancy of a nursing-home resident, in years
#' @param data_paid PAID costs with `Other years` and `Last year` columns by age
#' @param d_rate discount rate
#' @return a single number: the unrelated medical cost averted per death
#' @export
nursing_paid <- function(age, le, data_paid, d_rate) {
  last_year <- data_paid$`Last year`[
    match(as.character(min(age, 98)), as.character(data_paid$age))
  ]
  if (length(last_year) != 1L || is.na(last_year)) {
    stop(
      "paid$nursing_paid(): no `Last year` cost for age ",
      age,
      " in the PAID table."
    )
  }
  if (le <= 1) {
    return(0)
  }
  calc_disc_paid(age, le, data_paid, d_rate) - last_year
}

#' Prepare discounted unrelated medical costs by age
#'
#' @param indirect_medical PAID costs (output of import())
#' @param le life expectancy (table with age, le, year, disc_le)
#' @param min_age minimum age in the analysis
#' @param year starting year in the analysis (used to pick the sex distribution)
#' @param d_rate discount rate
#' @param nursing_le remaining life expectancy of a nursing-home resident, in years,
#'   from the disease's outcomes table (`life expectancy nursing homes (years)`). There is
#'   no default because it differs by disease: 0.128 for influenza, 0.165 for COVID-19
#' @return a table by age with `indirect_medical_costs` (discounted lifetime cost of
#'   unrelated care in the years gained, minus the cost of the year of death) and a
#'   `discounted` flag
#' @export
prep_paid <- function(indirect_medical, le, min_age, year, d_rate, nursing_le) {
  if (
    !is.numeric(nursing_le) || length(nursing_le) != 1L || is.na(nursing_le)
  ) {
    stop("prep_paid(): `nursing_le` must be a single number, in years.")
  }
  if (nursing_le > 1) {
    stop(
      "prep_paid(): nursing_le is ",
      nursing_le,
      ", above one year. The unrelated medical costs are shared across diseases whose ",
      "nursing-home life expectancies differ, and above one year the offset is no longer 0 ",
      "for all of them, so one shared column is no longer correct. Make the costs ",
      "specific to each disease before using the result."
    )
  }
  sex_distr <- cbs_demography$sex_distribution(
    data_year = year,
    start_age = min_age
  )

  corr_indirect_medical <- indirect_medical |>
    filter(age >= min_age) |>
    left_join(sex_distr, by = "age") |>
    mutate(
      value = case_when(
        sex == "men" ~ value * prop_male,
        sex == "women" ~ value * (1 - prop_male)
      )
    ) |>
    group_by(age, category) |>
    summarise(value = sum(value), .groups = "drop") |>
    tidyr::pivot_wider(names_from = "category", values_from = "value")

  ret <- le |>
    select(-disc_le) |>
    filter(year == 1) |>
    filter(age >= min_age) |>
    mutate(
      indirect_medical_costs_longterm = purrr::map2_dbl(
        age,
        le,
        ~ calc_disc_paid(.x, .y, corr_indirect_medical, d_rate)
      ),
      mortality_currentyear = purrr::map_dbl(
        age,
        ~ filter(corr_indirect_medical, age == .x) |> pull(`Last year`)
      ),
      indirect_medical_costs = indirect_medical_costs_longterm -
        mortality_currentyear,
      indirect_medical_costs_nursing = purrr::map_dbl(
        age,
        ~ nursing_paid(.x, nursing_le, corr_indirect_medical, d_rate)
      ),
      discounted = if_else(d_rate > 0, TRUE, FALSE)
    ) |>
    select(-le, -year, -indirect_medical_costs_longterm, -mortality_currentyear)

  return(ret)
}

calc_disc_paid <- function(age, le, data_paid, d_rate) {
  other_by_age <- stats::setNames(
    data_paid$`Other years`,
    as.character(data_paid$age)
  )
  last_by_age <- stats::setNames(
    data_paid$`Last year`,
    as.character(data_paid$age)
  )

  if (le <= 1) {
    stop(
      "paid$calc_disc_paid(): remaining life expectancy of ",
      le,
      " at age ",
      age,
      " is not above 1 year. This function charges `le - 1` years of the `Other years` cost ",
      "plus one whole `Last year` cost, which does not apply below one year. The ",
      "II.Data/demographics/le table included here has a lowest value of 2.32 years (age 98), ",
      "so the cause is the life expectancy input, not an age the model should handle."
    )
  }

  a <- age
  i <- le
  y <- 0
  c <- 0

  while (i > 1) {
    v <- discounting$discount_value(1, y, d_rate)

    c_y <- other_by_age[[as.character(min(a, 98))]]

    c <- c + v * c_y

    a <- a + 1
    y <- y + 1

    i <- i - 1
  }

  y_last <- y - 1
  a_last <- a - 1
  c_corr_last <- discounting$discount_value(1, y_last, d_rate) *
    other_by_age[[as.character(min(a_last, 98))]] *
    (1 - i)

  v <- discounting$discount_value(1, y, d_rate)

  c_y <- last_by_age[[as.character(min(a, 98))]]

  c <- c + v * c_y - c_corr_last

  return(c)
}
