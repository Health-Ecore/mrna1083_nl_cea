box::use(dplyr[...])
box::use(IV.Functions / discounting)

#' Import population utility values for quality of life
#'
#' @param geo country, as a lower-case iso2c code
#' @param value_set either "TTO" (default), "VAS" or "EUVAS"
#' @param sex either "total" (default), "male" or "female"
#' @return a table with utility values (sex, minage, maxage, mean, se) for the selection
#' @export
import_qol <- function(geo, value_set = "TTO", sex = "total") {
  selected_geo <- geo
  selected_value_set <- value_set
  selected_sex <- sex
  import <- readRDS("II.Data/uti/base_utilities.RDS") |>
    dplyr::filter(
      geo == selected_geo,
      value_set == selected_value_set,
      sex == selected_sex
    ) |>
    dplyr::select(sex, minage, maxage, mean, se)

  return(import)
}

#' Import population life expectancy
#'
#' @return a table with life expectancy by age (columns include age, le), returned invisibly
#' @export
import_le <- function() {
  data <- arrow::open_dataset("II.Data/demographics/le") |>
    collect()
}

#' Prepare quality-of-life data
#'
#' @param data output of import_qol()
#' @param probabilistic TRUE or FALSE, whether to sample the values for a PSA
#' @param iter number of simulation runs to sample per age when probabilistic = TRUE
#' @return a table (age, qol) with one row per year of age; `qol` holds `iter` sampled
#'   values per age when probabilistic, and a single value otherwise
#' @export
prep_qol <- function(data, probabilistic = FALSE, iter = 1000) {
  if (probabilistic == TRUE) {
    qol_cont <- data |>
      mutate(
        age = purrr::map2(minage, maxage, ~ as.list(.x:.y)),
        qol = purrr::map2(
          mean,
          se,
          ~ truncnorm::rtruncnorm(iter, a = 0, b = 1, mean = .x, sd = .y)
        )
      )
  } else if (probabilistic == FALSE) {
    qol_cont <- data |>
      mutate(age = purrr::map2(minage, maxage, ~ as.list(.x:.y)), qol = mean)
  }

  qol_byage <- qol_cont |>
    tidyr::unnest(age) |>
    mutate(age = as.integer(age)) |>
    select(age, qol)

  return(qol_byage)
}

#' Calculate discounted life expectancy
#'
#' @param data table with age and le
#' @param d_rate discount rate
#' @param n_years number of analysis years; `data` is repeated for each year (1 to n_years)
#' @return `data` repeated for each year (column `year`) with a `disc_le` column with the
#'   discounted remaining life expectancy for each age and year
#' @export
calculate_discounted_le <- function(data, d_rate, n_years) {
  le_comb <- purrr::list_rbind(
    purrr::map(seq_len(n_years), \(i) mutate(data, year = i))
  )

  v_disc_le <- purrr::pmap_dbl(
    list(le_comb$age, le_comb$le, le_comb$year),
    calc_disc_qale_by_age,
    d_rate = d_rate,
    qol_adj = FALSE
  )

  le_comb |>
    mutate(disc_le = v_disc_le)
}

#' Calculate (discounted) quality-adjusted life expectancy
#'
#' @param le_data table with age, le and year (e.g. output of calculate_discounted_le())
#' @param qol_data output of prep_qol()
#' @param d_rate discount rate
#' @param n_years number of analysis years (not used; kept so existing calls still work)
#' @return `le_data` with columns `qale` (undiscounted) and `disc_qale` (discounted)
#'   holding the quality-adjusted life expectancy per age and year; each cell holds one
#'   value per simulation run when the quality-of-life data are probabilistic
#' @export
calculate_qale <- function(le_data, qol_data, d_rate, n_years) {
  v_qale <- purrr::pmap(
    list(le_data$age, le_data$le, le_data$year),
    calc_disc_qale_by_age,
    d_rate = 0,
    qol_adj = TRUE,
    qol_data
  )

  v_disc_qale <- purrr::pmap(
    list(le_data$age, le_data$le, le_data$year),
    calc_disc_qale_by_age,
    d_rate = d_rate,
    qol_adj = TRUE,
    qol_data
  )

  assert_qale_finite(le_data, v_qale, v_disc_qale)

  le_data |>
    mutate(qale = v_qale, disc_qale = v_disc_qale)
}

assert_qale_finite <- function(le_data, v_qale, v_disc_qale) {
  adult <- which(le_data$age >= 18)
  if (length(adult) == 0L) {
    return(invisible(NULL))
  }

  bad_cell <- function(v) {
    vapply(v[adult], function(x) !all(is.finite(x)), logical(1))
  }
  bad <- bad_cell(v_qale) | bad_cell(v_disc_qale)
  if (!any(bad)) {
    return(invisible(NULL))
  }

  rows <- le_data[adult[bad], ]
  shown <- utils::head(unique(paste0("age ", rows$age, " year ", rows$year)), 5)
  stop(
    "utilities$calculate_qale(): QALE is missing or infinite for ",
    sum(bad),
    " of ",
    length(adult),
    " age/year rows (",
    paste(shown, collapse = "; "),
    if (sum(bad) > length(shown)) "; ..." else "",
    "). The usual cause is a `qol_data` that does not cover those ages: ",
    "calc_disc_qale_by_age() takes the quality weight by position and returns NA when it ",
    "runs past the last age. The NA would be stored in the prepared `le` and `le_nursing` ",
    "columns and would only show up later, as a quantile() error in the ",
    "cost-effectiveness summary."
  )
}

calc_disc_qale_by_age <- function(
  age,
  le,
  current_year,
  d_rate,
  qol_adj = FALSE,
  qol_data = NA
) {
  if (d_rate >= 1) {
    stop("The discount rate must be below 1.")
  }

  if (age < 18 & qol_adj == TRUE) {
    return(NA)
  }

  a <- age
  i <- le
  y_d <- as.integer(current_year) - 1
  y_le <- 0
  t <- 0

  if (qol_adj == TRUE) {
    qol <- qol_data |>
      dplyr::filter(age >= a)

    qol_last <- qol_data |>
      dplyr::slice(rep(n(), 30))

    qol <- dplyr::bind_rows(qol, qol_last)
  } else {
    qol <- tibble::tibble(
      age = 0:200,
      qol = 1
    )
  }
  qol_vals <- qol$qol
  while (i > 1) {
    v <- discounting$discount_value(1, y_d, d_rate)
    y_le <- y_le + 1
    y_d <- y_d + 1

    t <- t + v * qol_vals[[y_le]]

    a <- a + 1

    i <- i - 1
  }

  v <- discounting$discount_value(1, y_d, d_rate)
  y_le <- y_le + 1
  y_d <- y_d + 1

  t <- t + v * qol_vals[[y_le]] * i

  return(t)
}
