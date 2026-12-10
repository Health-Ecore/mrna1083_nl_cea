box::use(cbsodataR[...])
box::use(dplyr[...])
box::use(stringr[...])

cbs_cpi_old <- cbs_get_data("83131NED")
cbs_cpi_old_meta <- cbs_get_meta("83131NED")

cbs_cpi <- cbs_get_data("86141NED")
cbs_cpi_meta <- cbs_get_meta("86141NED")

# Reference month for the CPI; available data are at https://opendata.cbs.nl/#/CBS/nl/dataset/83131NED/table
# Set to 0 to use the annual CPI.
ref_month <- 6

tidy_cpi_old <- cbs_cpi_old |>
  mutate(
    year = as.double(str_sub(Perioden, 1, 4)),
    month = as.double(str_sub(Perioden, 7, 8))
  ) |>
  filter(Bestedingscategorieen == "T001112  ", month == ref_month) |>
  select(year, cpi = CPI_1)


tidy_cpi <- cbs_cpi |>
  mutate(
    year = as.double(str_sub(Perioden, 1, 4)),
    month = as.double(str_sub(Perioden, 7, 8))
  ) |>
  filter(Bestedingscategorieen == "T001112  ", month == ref_month) |>
  select(year, cpi = CPI_1)

# Rescale the old series to the base of the new series.
tidy_cpi |> filter(year == 2025) |> pull(cpi) -> cpi_2025
tidy_cpi_old |> filter(year == 2025) |> pull(cpi) -> cpi_2025_old
conversion_factor <- cpi_2025 / cpi_2025_old
tidy_cpi_old <- tidy_cpi_old |>
  mutate(cpi = cpi * conversion_factor) |>
  filter(!(year %in% tidy_cpi$year))
tidy_cpi <- bind_rows(tidy_cpi_old, tidy_cpi)


arrow::write_csv_arrow(tidy_cpi, "II.Data/cpi/cpi_data.csv")
