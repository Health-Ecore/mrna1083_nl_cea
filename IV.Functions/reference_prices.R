box::use(IV.Functions / currency_cbs)

dataset <- readxl::read_excel(
  "II.Data/reference_prices/Kostenhandleiding_2024.xlsx"
)

#' Get value from Dutch reference prices
#'
#' @param item the item (the "Eenheid" column) to look up
#' @param currency_year_out price year of the output, for prices in euros only
#' @return the value listed for `item`; if `currency_year_out` is given, the value
#'   converted from 2022 to that year with the consumer price index
#' @export
get_value <- function(item, currency_year_out = NA) {
  data_row <- dplyr::filter(dataset, Eenheid == item)

  if (is.na(currency_year_out)) {
    return(data_row$`Standaard rekenwaarden en referentieprijzen`)
  } else if (data_row$Meeteenheid == "euro") {
    return(currency_cbs$convert_cpi(
      data_row$`Standaard rekenwaarden en referentieprijzen`,
      year_in = 2022,
      year_out = currency_year_out
    ))
  } else {
    stop(
      "currency_year_out can only be given for items that are prices in euros."
    )
  }
}
