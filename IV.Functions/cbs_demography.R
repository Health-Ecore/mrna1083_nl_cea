box::use(dplyr[...])

#' Get sex distribution
#'
#' @param data_year calendar year of the CBS population data
#' @param start_age youngest age to include
#' @return a table (age, prop_male) with the proportion male by single year of age
#' @export
sex_distribution <- function(data_year, start_age) {
  arrow::open_dataset("II.Data/demographics/demographics_saved") |>
    collect() |>
    filter(age >= start_age, year %in% data_year) |>
    tidyr::pivot_wider(names_from = "sex", values_from = population) |>
    mutate(prop_male = male / (male + female)) |>
    select(age, prop_male)
}
