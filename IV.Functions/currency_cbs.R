cpi_data <- arrow::read_csv_arrow("II.Data/cpi/cpi_data.csv")

#' Currency convert using cpi
#'
#' @param x costs
#' @param year_in input year(s)
#' @param year_out output year(s)
#' @return the costs in `x` converted to prices of `year_out`
#' @export
convert_cpi <- function(x, year_in, year_out) {
  if (all(year_in %in% cpi_data$year) & all(year_out %in% cpi_data$year)) {
    cpi_in <- cpi_data$cpi[match(year_in, cpi_data$year)]
    cpi_out <- cpi_data$cpi[match(year_out, cpi_data$year)]

    return(x * (cpi_out / cpi_in))
  } else {
    msg <- stringr::str_c(
      "The requested years are not in the CPI data; year_in and year_out must be between ",
      min(cpi_data$year),
      " and ",
      max(cpi_data$year)
    )
    stop(msg)
  }
}
