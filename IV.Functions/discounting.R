box::use(lubridate[...])
box::use(dplyr[...])

#' Discount value
#'
#' @param x a value or vector of values
#' @param n_years Number of years to discount
#' @param rate discount rate
#' @return the discounted value(s), same length as `x`
#' @export
discount_value <- function(x, n_years, rate) {
  if (rate >= 1 | rate < 0) {
    stop("The discount rate must be at least 0 and below 1.")
  }

  x * (1 / ((1 + rate)^n_years))
}

#' Apply discounting to a table
#'
#' @param x a table of values and dates
#' @param ref_date reference date from which values are discounted
#' @param rate discount rate
#' @param col_value column with the values to discount
#' @param col_date column with the dates to compare with the reference date
#' @return the table `x` with `col_value` replaced by its discounted value and a
#'   `discounted` column (TRUE) added.
#' @export
discount_table <- function(
  x,
  ref_date,
  rate,
  col_value = "value",
  col_date = "date"
) {
  ref_date <- as_date(ref_date)
  out <- x |>
    rename(
      discount_var = all_of(col_value),
      date_var = all_of(col_date)
    ) |>
    mutate(
      discount_n_years = floor(time_length(
        interval(ref_date, date_var),
        "year"
      )),
      "{col_value}" := discount_value(discount_var, discount_n_years, rate),
      "{col_date}" := date_var,
      discounted = TRUE
    ) |>
    select(-discount_var, -discount_n_years, -date_var)

  return(out)
}
