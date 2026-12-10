box::use(dplyr[...])
box::use(purrr[...])
box::use(future[...])
box::use(furrr[...])
box::use(gt[...])
box::use(ggplot2[...])
box::use(stringr[...])

box::use(rbranding[...])

brand_set_ggplot("_brand.yml")

ggplot2::theme_update(
  panel.grid.major = ggplot2::element_line(color = "lightgrey"),
  panel.grid.minor = ggplot2::element_line(color = "lightgrey")
)

hec_colors <- c(
  blue = "#0091d3",
  green = "#82bb25",
  pink = "#ed1262",
  teal = "#01775f",
  brown = "#94372f",
  navy = "#005c87",
  "#4d6e16",
  "#99003a"
)

default_tablestyle <- function(x) {
  x |>
    tab_options(
      table.font.size = "7pt",
      column_labels.font.size = "7pt",
      table.border.top.width = px(0.5),
      table.border.bottom.width = px(0.5),
      column_labels.border.top.width = px(0.5),
      column_labels.border.bottom.width = px(0.5),
      table_body.border.top.width = px(0.5),
      table_body.border.bottom.width = px(0.5),
      summary_row.border.width = px(0.5),
      grand_summary_row.border.width = px(0.1),
      grand_summary_row.border.color = "black",
      row_group.border.top.width = px(0.5),
      row_group.border.bottom.width = px(0.5),
      row_group.border.right.width = px(0.5)
    )
}

flag_dev <- function(gt_tbl, data, dev_col = "deviation_pct", threshold = 1) {
  bad <- which(abs(data[[dev_col]]) > threshold)
  if (length(bad) > 0) {
    gt_tbl <- gt_tbl |>
      tab_style(
        style = list(cell_fill(color = "#fde0e0"), cell_text(weight = "bold")),
        locations = cells_body(rows = bad)
      )
  }
  gt_tbl
}

out_dir <- "VI. Tables and figures/combi_manuscript"
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

rds_dir <- "V. Output/combi_manuscript"
if (!dir.exists(rds_dir)) {
  dir.create(rds_dir, recursive = TRUE)
}

save_table <- function(gt_tbl, name) {
  gt::gtsave(gt_tbl, file.path(out_dir, paste0(name, ".html")))
  invisible(gt_tbl)
}

save_figure <- function(plot, name, width = 9, height = 6) {
  ggplot2::ggsave(
    file.path(out_dir, paste0(name, ".png")),
    plot,
    width = width,
    height = height,
    dpi = 300,
    scale = .67,
    bg = "white"
  )
  invisible(plot)
}

save_csv <- function(df, name) {
  utils::write.csv(
    df,
    file.path(rds_dir, paste0(name, ".csv")),
    row.names = FALSE
  )
  invisible(df)
}
options(box.path = getwd())
box::purge_cache()
box::use(IV.Functions / currency_cbs)
box::use(IV.Functions / demographics)
box::use(IV.Functions / reference_prices)
box::use(IV.Functions / vaccine)
box::use(IV.Functions / discounting)
box::use(IV.Functions / draws)
box::use(IV.Functions / utilities)
box::use(IV.Functions / productivity)
box::use(IV.Functions / paid)
box::use(IV.Functions / prep)
box::use(IV.Functions / combi_analysis)
box::use(IV.Functions / flu_dectree)
box::use(IV.Functions / covid_dectree)
box::use(IV.Functions / dsa)

run_date <- NULL
if (is.null(run_date)) {
  ctx_files <- list.files(
    rds_dir,
    pattern = "^context_[0-9]{4}-[0-9]{2}-[0-9]{2}[.]rds$"
  )
  if (length(ctx_files) == 0) {
    stop(
      "There is no context_*.rds in ",
      rds_dir,
      ". Run combi_manuscript_run.R first."
    )
  }
  run_date <- max(stringr::str_extract(ctx_files, "[0-9]{4}-[0-9]{2}-[0-9]{2}"))
}

load_rds <- function(name) {
  readRDS(file.path(rds_dir, paste0(name, "_", run_date, ".rds")))
}

context <- load_rds("context")

local({
  required <- c(
    "settings",
    "vaccines_flu",
    "vaccines_covid",
    "strategy_labels",
    "wtp_thresholds",
    "n_iter",
    "flu_dat",
    "covid_dat",
    "flu_vac_dat",
    "covid_vac_dat",
    "population",
    "productivity_import",
    "ref_prices",
    "scenario_levels"
  )
  missing <- setdiff(required, names(context))
  if (length(missing) > 0L) {
    stop(
      "context_",
      run_date,
      ".rds lacks these elements: ",
      paste(missing, collapse = ", "),
      ". It was written by a version of combi_manuscript_run.R that saved different `context` elements.",
      " Re-run that script, or set `run_date` to a set of saved results that matches this",
      " script."
    )
  }
})

local({
  if (is.null(context$git_sha) || is.na(context$git_sha)) {
    message(
      "context_",
      run_date,
      ".rds records no git commit (it was saved before commits were recorded). ",
      "It may not match the current code."
    )
    return(invisible(NULL))
  }
  head_sha <- tryCatch(
    suppressWarnings(system2(
      "git",
      c("rev-parse", "HEAD"),
      stdout = TRUE,
      stderr = FALSE
    )),
    error = function(e) character(0)
  )
  if (length(head_sha) != 1L) {
    return(invisible(NULL))
  }
  if (!identical(head_sha, context$git_sha)) {
    warning(
      "The saved results were made with commit ",
      substr(context$git_sha, 1, 12),
      ", but HEAD is ",
      substr(head_sha, 1, 12),
      ". The tables and figures below may not match the current code. Re-run ",
      "combi_manuscript_run.R first.",
      call. = FALSE
    )
  } else if (isTRUE(context$git_dirty)) {
    warning(
      "The saved results were made at commit ",
      substr(context$git_sha, 1, 12),
      " with uncommitted changes, so a matching commit does not show that they match the current code.",
      call. = FALSE
    )
  }
})

list2env(context, envir = environment())
if (!exists("price_covid_range")) {
  price_covid_range <- NULL
}

load_psa_draws <- function(name) {
  f_draws <- file.path(rds_dir, paste0(name, "_draws_", run_date, ".rds"))
  if (file.exists(f_draws)) {
    return(readRDS(f_draws))
  }
  f_long <- file.path(rds_dir, paste0(name, "_long_", run_date, ".rds"))
  if (!file.exists(f_long)) {
    stop(
      "Neither ",
      basename(f_draws),
      " nor ",
      basename(f_long),
      " exists in ",
      rds_dir,
      ". Run combi_manuscript_run.R first."
    )
  }
  message(
    "The saved ",
    name,
    "_draws results were not found for ",
    run_date,
    ", so the older long table is converted instead. This is slow and needs a lot of ",
    "memory; re-run combi_manuscript_run.R to save the compact form."
  )
  x <- readRDS(f_long)
  keycols <- setdiff(names(x), c("value", "iter"))
  keys <- x[x$iter == 1L, keycols, drop = FALSE]
  vm <- matrix(x$value, nrow = nrow(keys), ncol = n_iter, byrow = TRUE)
  rm(x)
  invisible(gc(verbose = FALSE))
  ret <- keys
  ret$value <- lapply(seq_len(nrow(keys)), function(i) vm[i, ])
  rm(vm)
  invisible(gc(verbose = FALSE))
  draws$build(ret, n_iter = n_iter)
}

events_draws <- load_psa_draws("events")
costs_draws <- load_psa_draws("costs")
health_draws <- load_psa_draws("health")

psa_reduce <- function(d, by, filter_expr = NULL, ...) {
  if (!is.null(filter_expr)) {
    d <- draws$filter_keys(
      d,
      rlang::eval_tidy(rlang::f_rhs(filter_expr), d$keys)
    )
  }
  if (...length() > 0L) {
    d <- draws$mutate_keys(d, ...)
  }
  draws$as_long(draws$sum_by(d, by = by))
}

with_age_cat <- function(d) {
  draws$join_keys(
    draws$mutate_keys(d, age_cat = NULL),
    age_cat_lookup,
    by = "age"
  )
}
ce_icer <- load_rds("ce_icer")
ce_ceac <- load_rds("ce_ceac")
bivariate_grid <- load_rds("bivariate_grid")
ejp_table <- load_rds("ejp_table")
dsa_run <- load_rds("dsa_run")
scenario_table_long <- load_rds("scenario_table_long")
scenario_bivariate_grid <- load_rds("scenario_bivariate_grid")

scenario_restricted_label <- "1c. Restrict eligibility to 70+ and high-risk 50+"
merge_restricted_scenarios <- function(x) {
  str_replace(
    x,
    "^1[cd][.] Restrict eligibility to 70\\+ and high-risk 50\\+.*$",
    scenario_restricted_label
  )
}
scenario_levels <- unique(merge_restricted_scenarios(scenario_levels))
scenario_table_long <- scenario_table_long |>
  mutate(scenario = merge_restricted_scenarios(as.character(scenario)))
scenario_bivariate_grid <- scenario_bivariate_grid |>
  mutate(
    scenario = merge_restricted_scenarios(as.character(scenario)),
    wtp_label = factor(wtp_label, levels = levels(bivariate_grid$wtp_label))
  )

message("Loaded combi_manuscript run outputs for ", run_date)

age_cat_lookup <- population |> distinct(age, age_cat)

aggregate_psa_by_agecat <- function(d, detail_vars) {
  group_cols <- c("strategy", "disease", "age_cat", detail_vars)

  d <- draws$join_keys(
    draws$mutate_keys(d, age_cat = NULL),
    age_cat_lookup,
    by = "age"
  )

  by_agecat <- draws$sum_by(d, by = group_cols)

  all_ages <- draws$mutate_keys(
    draws$sum_by(by_agecat, by = setdiff(group_cols, "age_cat")),
    age_cat = "All ages"
  )

  with_all_ages <- draws$bind(by_agecat, all_ages)

  total_disease <- draws$mutate_keys(
    draws$sum_by(with_all_ages, by = setdiff(group_cols, "disease")),
    disease = "Total"
  )

  draws$stats_by(draws$bind(with_all_ages, total_disease), by = group_cols)
}

agg_events <- events_draws |>
  aggregate_psa_by_agecat(detail_vars = "event")
save_csv(agg_events, "aggregated_events")

agg_costs <- costs_draws |>
  aggregate_psa_by_agecat(
    detail_vars = c(
      "item",
      "cost_category",
      "perspective_hc",
      "perspective_soc",
      "discounted"
    )
  )
save_csv(agg_costs, "aggregated_costs")

agg_outcomes <- health_draws |>
  aggregate_psa_by_agecat(detail_vars = c("item", "category", "discounted"))
save_csv(agg_outcomes, "aggregated_outcomes")

disc_health <- settings$discount_rate$health > 0

t1_item_levels <- c(
  "NMA episodes",
  "GP visits",
  "Hospitalizations (disease-specific)",
  "Hospitalizations (cardiorespiratory)",
  "Deaths",
  "Life years",
  "QALYs"
)

has_mort_split <- all(
  c("mortality (hospital, narrow)", "mortality (hospital, broad)") %in%
    events_draws$keys$event
)
if (!has_mort_split) {
  message(
    "events_draws has no narrow/broad mortality split, so Appendix Table A6 shows ",
    "combined hospital mortality. Re-run combi_manuscript_run.R to ",
    "get the split."
  )
}

t1_mort_labels <- if (has_mort_split) {
  c(
    "mortality (hospital, narrow)" = "Deaths (disease-specific hospitalization)",
    "mortality (hospital, broad)" = "Deaths (cardiorespiratory hospitalization)",
    "mortality (nursing homes)" = "Deaths (nursing home)"
  )
} else {
  c(
    "mortality (hospital)" = "Deaths (hospital)",
    "mortality (nursing homes)" = "Deaths (nursing home)"
  )
}

t1_item_levels_age <- c(
  "NMA episodes",
  "GP visits",
  "Hospitalizations (disease-specific)",
  "Hospitalizations (cardiorespiratory)",
  unname(t1_mort_labels),
  "Life years",
  "QALYs"
)

flu_only_items <- c(
  "Hospitalizations (cardiorespiratory)",
  "Deaths (cardiorespiratory hospitalization)"
)

flu_cr_note <- "* Note that cardiorespiratory outcomes are allocated to the influenza category."

strat1_note <- paste0(
  strategy_labels[["combi_flu"]],
  " = combination vaccine offered via the GP to the influenza-programme target (everyone 60+ and high-risk 50–59) at current influenza uptake; no separate COVID-19 vaccine."
)

t1_events <- psa_reduce(
  events_draws,
  by = c("strategy", "disease", "item"),
  filter_expr = ~ event %in%
    c(
      "non-medically attended cases",
      "gp visit",
      "hospitalization (narrow)",
      "hospitalization (broad)",
      "mortality (hospital)",
      "mortality (nursing homes)"
    ),
  item = case_when(
    event == "non-medically attended cases" ~ "NMA episodes",
    event == "gp visit" ~ "GP visits",
    event == "hospitalization (narrow)" ~ "Hospitalizations (disease-specific)",
    event == "hospitalization (broad)" ~ "Hospitalizations (cardiorespiratory)",
    stringr::str_starts(event, "mortality") ~ "Deaths"
  )
)

t1_ly <- psa_reduce(
  health_draws,
  by = c("strategy", "disease"),
  filter_expr = ~ category == "le" & discounted == disc_health
) |>
  mutate(item = "Life years")

t1_qaly <- psa_reduce(
  health_draws,
  by = c("strategy", "disease"),
  filter_expr = ~ (category == "qaly" & discounted == FALSE) |
    (category == "qale" & discounted == disc_health)
) |>
  mutate(item = "QALYs")

t1_disease <- bind_rows(t1_events, t1_ly, t1_qaly)

t1_total <- t1_disease |>
  group_by(strategy, item, iter) |>
  summarise(value = sum(value), .groups = "drop") |>
  mutate(disease = "Total")

t1_all <- bind_rows(t1_disease, t1_total) |>
  mutate(
    disease = factor(disease, levels = c("COVID-19", "Influenza", "Total")),
    item = factor(item, levels = t1_item_levels)
  )

t1_abs <- t1_all |>
  group_by(strategy, disease, item) |>
  summarise(
    mean = mean(value),
    low = quantile(value, .025),
    high = quantile(value, .975),
    .groups = "drop"
  )

t1_inc <- t1_all |>
  filter(strategy != "current") |>
  left_join(
    filter(t1_all, strategy == "current") |>
      select(disease, item, iter, current = value),
    by = c("disease", "item", "iter")
  ) |>
  mutate(diff = current - value) |>
  group_by(strategy, disease, item) |>
  summarise(
    mean = mean(diff),
    low = quantile(diff, .025),
    high = quantile(diff, .975),
    .groups = "drop"
  )

pivot_events <- function(dat, extra_id_cols = character(0)) {
  id_cols <- c("strategy_lab", extra_id_cols, "item")
  dat |>
    arrange(across(all_of(id_cols))) |>
    tidyr::pivot_wider(
      id_cols = all_of(id_cols),
      names_from = disease,
      values_from = c(mean, low, high)
    ) |>
    mutate(across(
      c(`mean_COVID-19`, `low_COVID-19`, `high_COVID-19`),
      ~ if_else(as.character(item) %in% flu_only_items, NA_real_, .x)
    ))
}

build_events_gt <- function(
  dat,
  footnote = NULL,
  group_cols = "strategy_lab",
  flu_label = "Influenza"
) {
  g <- dat |>
    group_by(across(all_of(group_cols))) |>
    gt(rowname_col = "item") |>
    fmt_number(decimals = 0) |>
    cols_merge(
      columns = c(`mean_COVID-19`, `low_COVID-19`, `high_COVID-19`),
      pattern = "{1}<< ({2} to {3})>>"
    ) |>
    cols_merge(
      columns = c(mean_Influenza, low_Influenza, high_Influenza),
      pattern = "{1}<< ({2} to {3})>>"
    ) |>
    cols_merge(
      columns = c(mean_Total, low_Total, high_Total),
      pattern = "{1}<< ({2} to {3})>>"
    ) |>
    cols_move_to_start(
      columns = c(`mean_COVID-19`, mean_Influenza, mean_Total)
    ) |>
    cols_label(
      `mean_COVID-19` = "COVID-19",
      mean_Influenza = flu_label,
      mean_Total = "Total"
    ) |>
    sub_missing(everything(), missing_text = "NA") |>
    default_tablestyle()
  if (!is.null(footnote)) {
    g <- g |> tab_source_note(footnote)
  }
  g
}

t1_current_data <- t1_abs |>
  filter(strategy == "current") |>
  mutate(strategy_lab = factor(strategy_labels[as.character(strategy)])) |>
  pivot_events()

levels(t1_current_data$item)[
  levels(t1_current_data$item) == "Life years"
] <- "Life years lost"
levels(t1_current_data$item)[
  levels(t1_current_data$item) == "QALYs"
] <- "QALYs lost"

table1 <- build_events_gt(
  t1_current_data,
  footnote = paste(
    "Current practice: absolute number of events per season (posterior mean, 95% credible interval).",
    "Hospitalizations are split into disease-specific (influenza- or COVID-coded) and other cardiorespiratory admissions; COVID-19 cardiorespiratory admissions are not modelled separately.",
    "Life-years and QALYs are discounted at 1.5%.",
    flu_cr_note
  ),
  flu_label = "Influenza*"
)
table1
save_table(table1, "main_table1_clinical_events")
t2_events_data <- t1_inc |>
  filter(strategy %in% c("combi_flu", "combi_covid")) |>
  mutate(
    strategy_lab = factor(
      strategy_labels[as.character(strategy)],
      levels = unname(strategy_labels[c("combi_flu", "combi_covid")])
    )
  )

t2_tbl_data <- t2_events_data |>
  pivot_events()
levels(t2_tbl_data$item)[levels(t2_tbl_data$item) == "Life years"] <-
  "Life years gained"
levels(t2_tbl_data$item)[levels(t2_tbl_data$item) == "QALYs"] <- "QALYs gained"

table2 <- build_events_gt(
  t2_tbl_data,
  footnote = paste(
    "Difference versus current practice; positive values indicate events averted and life-years or QALYs gained (i.e. health gained).",
    strat1_note,
    paste0(
      strategy_labels[["combi_covid"]],
      " = combination vaccine offered to the current COVID-19 target (everyone 60+ and high-risk 50+) via the GGD."
    ),
    "Hospitalizations are split into disease-specific (influenza- or COVID-coded) and other cardiorespiratory admissions; COVID-19 cardiorespiratory admissions are not modelled separately.",
    "Life-years and QALYs are discounted at 1.5%.",
    flu_cr_note
  ),
  flu_label = "Influenza*"
)
table2
save_table(table2, "main_table2_cases_averted")

doses_by_vaccine_data <- population |>
  filter(strategy %in% c("current", "combi_flu", "combi_covid")) |>
  group_by(strategy) |>
  summarise(
    `Combination vaccine (mRNA-1083)` = sum(
      population[
        vaccine_status == "vaccinated_flu_covid" &
          flu_name %in% c("flu_mrna_combi", "flu_mrna_combi_ggd")
      ]
    ),
    `Standard-dose influenza (SD-IIV)` = sum(
      population[
        vaccine_status %in%
          c("vaccinated_flu", "vaccinated_flu_covid") &
          flu_name == "flu_sd"
      ]
    ),
    `Current COVID-19 vaccine (BNT162b2)` = sum(
      population[
        vaccine_status == "vaccinated_flu_covid" & covid_name == "covid_current"
      ]
    ),
    .groups = "drop"
  ) |>
  mutate(
    strategy = factor(
      strategy_labels[as.character(strategy)],
      levels = unname(strategy_labels[c("current", "combi_flu", "combi_covid")])
    )
  ) |>
  arrange(strategy) |>
  tidyr::pivot_longer(
    -strategy,
    names_to = "vaccine",
    values_to = "doses"
  ) |>
  tidyr::pivot_wider(names_from = strategy, values_from = doses)

appendix_tableA5_doses_by_vaccine <- doses_by_vaccine_data |>
  gt(rowname_col = "vaccine") |>
  fmt_number(columns = where(is.numeric), decimals = 0) |>
  grand_summary_rows(
    columns = where(is.numeric),
    fns = list(`Total physical doses` = ~ sum(., na.rm = TRUE)),
    fmt = ~ fmt_number(., decimals = 0)
  ) |>
  sub_missing(everything(), missing_text = "-") |>
  tab_source_note(paste(
    "Number of physical vaccine doses administered per season by vaccine type (deterministic count from modelled coverage; no simulated uncertainty).",
    "Each dose is one physical injection: the combination vaccine (mRNA-1083) is counted once even though it protects against both influenza and COVID-19.",
    "Under current practice a fully vaccinated person receives two separate injections (standard-dose influenza and the current COVID-19 vaccine), so the total exceeds the number of vaccinated people.",
    strat1_note,
    paste0(
      strategy_labels[["combi_covid"]],
      " = combination vaccine for the current COVID-19 target (60+ and high-risk 50+, GGD)."
    )
  )) |>
  default_tablestyle()
appendix_tableA5_doses_by_vaccine
save_table(
  appendix_tableA5_doses_by_vaccine,
  "appendix_tableA5_doses_by_vaccine"
)

t1_events_age <- psa_reduce(
  with_age_cat(events_draws),
  by = c("strategy", "disease", "item", "age_cat"),
  filter_expr = ~ event %in%
    c(
      "non-medically attended cases",
      "gp visit",
      "hospitalization (narrow)",
      "hospitalization (broad)",
      names(t1_mort_labels)
    ),
  item = case_when(
    event == "non-medically attended cases" ~ "NMA episodes",
    event == "gp visit" ~ "GP visits",
    event == "hospitalization (narrow)" ~ "Hospitalizations (disease-specific)",
    event == "hospitalization (broad)" ~ "Hospitalizations (cardiorespiratory)",
    .default = unname(t1_mort_labels[event])
  )
)

t1_ly_age <- psa_reduce(
  with_age_cat(health_draws),
  by = c("strategy", "disease", "age_cat"),
  filter_expr = ~ category == "le" & discounted == disc_health
) |>
  mutate(item = "Life years")

t1_qaly_age <- psa_reduce(
  with_age_cat(health_draws),
  by = c("strategy", "disease", "age_cat"),
  filter_expr = ~ (category == "qaly" & discounted == FALSE) |
    (category == "qale" & discounted == disc_health)
) |>
  mutate(item = "QALYs")

t1_disease_age <- bind_rows(t1_events_age, t1_ly_age, t1_qaly_age)

t1_total_age <- t1_disease_age |>
  group_by(strategy, item, age_cat, iter) |>
  summarise(value = sum(value), .groups = "drop") |>
  mutate(disease = "Total")

t1_all_age <- bind_rows(t1_disease_age, t1_total_age) |>
  mutate(
    disease = factor(disease, levels = c("COVID-19", "Influenza", "Total")),
    item = factor(item, levels = t1_item_levels_age)
  )

t1_abs_age <- t1_all_age |>
  group_by(strategy, disease, age_cat, item) |>
  summarise(
    mean = mean(value),
    low = quantile(value, .025),
    high = quantile(value, .975),
    .groups = "drop"
  )

t1_app_data <- t1_abs_age |>
  filter(strategy != "no_vaccine") |>
  mutate(
    strategy_lab = droplevels(factor(
      strategy_labels[as.character(strategy)],
      levels = unname(strategy_labels)
    ))
  ) |>
  pivot_events(extra_id_cols = "age_cat") |>
  mutate(
    age_cat = gsub("(\\d)-(\\d)", "\\1\u2013\\2", as.character(age_cat)),
    age_cat = gsub("(\\d+)\\+", "\u2265\\1", age_cat)
  )

levels(t1_app_data$item)[
  levels(t1_app_data$item) == "Life years"
] <- "Life years lost"
levels(t1_app_data$item)[levels(t1_app_data$item) == "QALYs"] <- "QALYs lost"

table1_appendix <- build_events_gt(
  t1_app_data,
  footnote = paste(
    "Absolute number of events per season for all modelled strategies, stratified by age category (posterior mean, 95% credible interval).",
    "Life-years and QALYs are discounted at 1.5%; hospitalizations split into disease-specific and other cardiorespiratory admissions.",
    if (has_mort_split) {
      paste(
        "Mortality is reported separately for deaths following a disease-specific (narrow) admission, deaths following an other-cardiorespiratory (broad) admission, and nursing-home deaths;",
        "the three rows are mutually exclusive and sum to total mortality.",
        "Deaths after a narrow and a broad admission are derived with separate case-fatality inputs (see Appendix Tables A2 and A24).",
        "COVID-19 has no broad case definition, so no cardiorespiratory admissions or deaths are attributed to it."
      )
    } else {
      "Mortality is reported separately for hospital and nursing-home deaths."
    }
  ),
  group_cols = c("strategy_lab", "age_cat")
)
table1_appendix
save_table(table1_appendix, "appendix_tableA6_events_absolute")

costs_categorized <- costs_draws |>
  draws$mutate_keys(
    item = case_when(
      item == "administration costs" ~ "Vaccine administration",
      item == "vaccine" ~ "Vaccine",
      item == "gp visit" ~ "GP visits, including medication",
      item ==
        "medication following gp visit" ~ "GP visits, including medication",
      item == "emergency department visit" ~ "Hospital-related",
      str_detect(item, "hospit") ~ "Hospital-related",
      item == "non-medicaly attended costs" ~ "Non-medically attended",
      str_detect(item, "transport") ~ "Transport",
      str_detect(item, "adverse") ~ "Adverse events",
      str_detect(item, "productivity") ~ "Productivity",
      str_detect(item, "indirect") ~ "Indirect medical",
      TRUE ~ item
    ),
    item = factor(
      item,
      levels = c(
        "Vaccine administration",
        "Vaccine",
        "Adverse events",
        "Non-medically attended",
        "GP visits, including medication",
        "Hospital-related",
        "Productivity",
        "Transport",
        "Indirect medical"
      )
    )
  )

t2_item_levels <- c(
  "Adverse events",
  "GP visits, including medication",
  "Hospital-related",
  "Non-medically attended",
  "Productivity",
  "Transport",
  "Vaccine administration"
)

t4_data <- psa_reduce(
  costs_categorized,
  by = c("strategy", "item"),
  filter_expr = ~ !item %in% c("Vaccine", "Indirect medical"),
  strategy = as.character(strategy)
)

t4_by_category <- t4_data |>
  filter(strategy %in% c("combi_flu", "combi_covid")) |>
  left_join(
    filter(t4_data, strategy == "current") |>
      select(item, iter, current = value),
    by = c("item", "iter")
  ) |>
  mutate(diff = current - value) |>
  group_by(strategy, item) |>
  summarise(
    mean = mean(diff),
    low = quantile(diff, .025),
    high = quantile(diff, .975),
    .groups = "drop"
  )

t4_total <- t4_data |>
  filter(strategy %in% c("combi_flu", "combi_covid")) |>
  group_by(strategy, iter) |>
  summarise(value = sum(value), .groups = "drop") |>
  left_join(
    t4_data |>
      filter(strategy == "current") |>
      group_by(iter) |>
      summarise(current = sum(value), .groups = "drop"),
    by = "iter"
  ) |>
  mutate(diff = current - value) |>
  group_by(strategy) |>
  summarise(
    mean = mean(diff),
    low = quantile(diff, .025),
    high = quantile(diff, .975),
    .groups = "drop"
  ) |>
  mutate(item = "Total")

table4_data <- bind_rows(t4_by_category, t4_total) |>
  mutate(item = factor(item, levels = c(t2_item_levels, "Total"))) |>
  arrange(item, strategy) |>
  tidyr::pivot_wider(
    id_cols = item,
    names_from = strategy,
    values_from = c(mean, low, high)
  )

table4 <- table4_data |>
  gt(rowname_col = "item") |>
  fmt_currency(columns = where(is.numeric), currency = "EUR", decimals = 0) |>
  cols_merge(
    columns = c(mean_combi_flu, low_combi_flu, high_combi_flu),
    pattern = "{1} ({2} to {3})"
  ) |>
  cols_merge(
    columns = c(mean_combi_covid, low_combi_covid, high_combi_covid),
    pattern = "{1} ({2} to {3})"
  ) |>
  cols_move_to_start(columns = c(mean_combi_flu, mean_combi_covid)) |>
  cols_label(
    mean_combi_flu = strategy_labels[["combi_flu"]],
    mean_combi_covid = strategy_labels[["combi_covid"]]
  ) |>
  sub_missing(everything(), missing_text = "-") |>
  tab_source_note(paste0(
    "Societal-perspective cost averted versus current practice per season (posterior mean, 95% credible interval, EUR ",
    settings$currency_year,
    "). Positive values indicate a cost saving versus current practice. ",
    "Vaccine acquisition cost and indirect medical (future) costs are excluded; vaccine administration cost is included as its own category. ",
    "GP-attended care (GP consultation plus medication following the consultation) and non-medically attended care are reported as separate categories; travel costs for GP visits are reported under Transport, and emergency department visits, hospital admissions and travel to hospital under Hospital-related. ",
    "Total is computed from the per-iteration sum across categories, not the sum of the category-level credible intervals, since cost categories share PSA draws. ",
    strat1_note,
    " ",
    strategy_labels[["combi_covid"]],
    " = combination vaccine for the current COVID target (60+ and high-risk 50+, GGD)."
  )) |>
  default_tablestyle()
table4
save_table(table4, "main_table3_costs_averted")

costs_overview_data <- psa_reduce(
  costs_categorized,
  by = c("strategy", "item"),
  filter_expr = ~ strategy != "no_vaccine" &
    !item %in% c("Vaccine", "Indirect medical"),
  strategy = factor(
    strategy_labels[as.character(strategy)],
    levels = unname(strategy_labels[c("current", "combi_flu", "combi_covid")])
  )
) |>
  group_by(strategy, item) |>
  summarise(mean = mean(value), .groups = "drop")

fig_costs_overview <- costs_overview_data |>
  ggplot(aes(x = strategy, y = mean, fill = item)) +
  geom_col(width = 0.5) +
  scale_fill_manual(values = unname(hec_colors)) +
  scale_y_continuous(
    name = "Costs",
    labels = scales::label_currency(prefix = "€")
  ) +
  guides(fill = guide_legend(nrow = 3)) +
  theme(
    text = element_text(size = 22),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.spacing.x = unit(0.3, "cm"),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.text = element_text(size = rel(1), margin = margin(l = 2, r = 6)),
    panel.grid.major = element_line(color = "lightgrey"),
    panel.grid.minor = element_line(color = "lightgrey"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text = element_text(size = rel(1)),
    strip.text = element_text(size = rel(1)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )
fig_costs_overview
save_figure(fig_costs_overview, "main_fig1_costs_overview", width = 8)
ref_combi <- settings$flu$vaccines$flu_mrna_combi$price
ref_covid <- settings$covid$vaccines$covid_current$price

plot_data <- bivariate_grid

plot_bivariate_ce <- function(
  plot_data,
  title = NULL,
  subtitle = NULL,
  base_size = 30,
  price_covid_range = NULL
) {
  label_size <- base_size / .pt

  plot_data <- plot_data |>
    dplyr::filter(price_combi <= 100, price_covid <= 100) |>
    dplyr::mutate(
      panel_label = paste0(
        strategy,
        " \u2013 ",
        sub("^WTP: ", "WTP ", as.character(wtp_label))
      )
    )
  panel_levels <- plot_data |>
    dplyr::distinct(wtp_label, strategy, panel_label) |>
    dplyr::arrange(wtp_label, strategy) |>
    dplyr::pull(panel_label)
  plot_data <- plot_data |>
    dplyr::mutate(panel_label = factor(panel_label, levels = panel_levels))

  crossing <- function(level) {
    function(d) {
      dplyr::filter(
        d,
        min(prob_ce) < level & max(prob_ce) > level,
        .by = c(wtp_label, strategy)
      )
    }
  }

  p <- ggplot(plot_data, aes(x = price_combi, y = price_covid)) +
    geom_raster(aes(fill = prob_ce), interpolate = TRUE) +
    geom_contour(
      data = crossing(0.5),
      aes(z = prob_ce),
      breaks = 0.5,
      colour = unname(hec_colors["navy"]),
      linewidth = 0.6
    ) +
    geom_contour(
      data = crossing(0.95),
      aes(z = prob_ce),
      breaks = 0.95,
      colour = unname(hec_colors["navy"]),
      linewidth = 0.4,
      linetype = "dashed"
    ) +
    metR::geom_text_contour(
      data = crossing(0.5),
      aes(z = prob_ce, label = scales::percent(after_stat(level))),
      breaks = 0.5,
      colour = "white",
      skip = 0,
      size = label_size,
      stroke = 0.15,
      stroke.colour = unname(hec_colors["navy"]),
      label.placer = metR::label_placer_fraction(frac = 0.3)
    ) +
    metR::geom_text_contour(
      data = crossing(0.95),
      aes(z = prob_ce, label = scales::percent(after_stat(level))),
      breaks = 0.95,
      colour = "white",
      skip = 0,
      size = label_size,
      stroke = 0.15,
      stroke.colour = unname(hec_colors["navy"]),
      label.placer = metR::label_placer_fraction(frac = 0.7)
    )

  if (!is.null(price_covid_range)) {
    p <- p +
      geom_hline(
        yintercept = price_covid_range,
        colour = unname(hec_colors["pink"]),
        linewidth = 0.3,
        linetype = "dashed"
      )
  }

  p <- p +
    facet_wrap(
      vars(panel_label),
      nrow = dplyr::n_distinct(plot_data$wtp_label),
      axes = "all_x"
    ) +
    scale_fill_gradientn(
      colours = unname(c("#FFFFFF", "#CDE9F8", hec_colors["green"], "#2E8B3D")),
      values = c(0, 0.5, 0.9, 1),
      limits = c(0, 1),
      name = "Probability cost-effective",
      labels = scales::label_percent()
    ) +
    scale_x_continuous(
      name = "Price of mRNA-1083 (combination vaccine, \u20AC)",
      labels = scales::label_currency(prefix = "\u20AC"),
      expand = c(0, 0),
      breaks = seq(0, 100, 50)
    ) +
    scale_y_continuous(
      name = "Price of current COVID-19 vaccine (\u20AC)",
      labels = scales::label_currency(prefix = "\u20AC"),
      expand = c(0, 0),
      breaks = seq(0, 100, 50)
    ) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      legend.key.height = unit(1.07, "cm"),
      panel.spacing.x = unit(0.55, "in"),
      panel.spacing.y = unit(0.1, "in"),
      aspect.ratio = 1,
      text = element_text(colour = "black", family = "open_sans"),
      axis.title = element_text(size = rel(1.2)),
      axis.text = element_text(colour = "black", size = rel(1.0)),
      legend.text = element_text(size = rel(1.1)),
      strip.text = element_text(
        face = "italic",
        colour = "black",
        size = rel(1.1),
        margin = margin(t = 2, b = 4)
      )
    )

  if (!is.null(title) || !is.null(subtitle)) {
    p <- p +
      labs(title = title, subtitle = subtitle) +
      theme(
        plot.title = element_text(margin = margin(b = 2)),
        plot.subtitle = element_text(
          size = rel(1),
          margin = margin(t = 0, b = 4)
        )
      )
  }

  p
}

fig_bivariate <- plot_bivariate_ce(
  plot_data,
  price_covid_range = price_covid_range
)
fig_bivariate
save_figure(fig_bivariate, "main_fig2_bivariate", width = 13.3, height = 10.5)

wtp_nmb <- 50000

source("III.Scripts/dsa_param_labels.R", local = TRUE)

param_labels_ve <- dsa$ve_param_labels(
  list(settings$flu$vaccines, settings$covid$vaccines),
  ve_outcome_labels
)

param_labels <- bind_rows(param_labels_fixed, param_labels_ve)

dsa$check_param_labels(dsa_run, param_labels)

dsa_run_edit <- dsa_run |>
  dsa$label_directions() |>
  dsa$add_nmb(wtp_nmb) |>
  mutate(label = dsa$format_dsa_label(disease, param, variation, param_labels))

nmb_x_label <- paste0(
  "Net monetary benefit at €",
  format(wtp_nmb, big.mark = ",", scientific = FALSE),
  "/QALY (vaccine acquisition cost excluded)"
)

tornado_combi_flu <- dsa$create_tornado(
  filter(dsa_run_edit, comparison == "combi_flu"),
  settings,
  parameter = "nmb",
  cutoff = 15,
  x_label = nmb_x_label,
  param_labels = param_labels
)
tornado_x_scale <- scale_x_continuous(
  name = nmb_x_label,
  breaks = scales::breaks_width(1e8),
  labels = function(x) paste0("€", scales::comma(x / 1e6), "M")
)
tornado_combi_flu <- tornado_combi_flu +
  tornado_x_scale +
  theme(
    text = element_text(size = 22),
    axis.text = element_text(size = rel(1)),
    legend.text = element_text(size = rel(1))
  )
tornado_combi_flu
save_figure(
  tornado_combi_flu,
  "main_fig3_tornado_strategy1",
  width = 13.3,
  height = 7
)

tornado_combi_covid <- dsa$create_tornado(
  filter(dsa_run_edit, comparison == "combi_covid"),
  settings,
  parameter = "nmb",
  cutoff = 15,
  x_label = nmb_x_label,
  param_labels = param_labels
)
tornado_combi_covid <- tornado_combi_covid +
  tornado_x_scale +
  theme(
    text = element_text(size = 22),
    axis.text = element_text(size = rel(1)),
    legend.text = element_text(size = rel(1))
  )
tornado_combi_covid
save_figure(
  tornado_combi_covid,
  "main_fig4_tornado_strategy2",
  width = 13.3,
  height = 7
)

outcome_levels <- c(
  "Non-medically attended cases",
  "GP visits",
  "Hospitalizations",
  "Mortality",
  "Cost reduction vs current (excl. vaccine costs)",
  "QALYs gained vs current"
)
strategy_levels <- strategy_labels[c("combi_flu", "combi_covid")]

fmt_ci <- function(mean, low, high, is_cost) {
  f <- function(x) {
    scales::comma(
      round(x),
      prefix = if (is_cost) "€" else "",
      style_negative = "minus"
    )
  }
  paste0(f(mean), " (", f(low), " to ", f(high), ")")
}

table_scenarios <- scenario_table_long |>
  mutate(
    is_cost = outcome == "Cost reduction vs current (excl. vaccine costs)",
    cell = purrr::pmap_chr(
      list(mean, low, high, is_cost),
      fmt_ci
    ),
    strategy = factor(
      strategy_labels[strategy],
      levels = strategy_levels
    ),
    scenario = factor(scenario, levels = scenario_levels),
    outcome = factor(outcome, levels = outcome_levels)
  ) |>
  select(scenario, strategy, outcome, cell) |>
  arrange(scenario, strategy, outcome) |>
  tidyr::pivot_wider(names_from = outcome, values_from = cell) |>
  gt(groupname_col = "scenario", rowname_col = "strategy") |>
  cols_label(
    `Non-medically attended cases` = "NMA prevented",
    `GP visits` = "GP visits prevented",
    `Hospitalizations` = "Hosp. prevented*",
    `Mortality` = "Deaths prevented*",
    `Cost reduction vs current (excl. vaccine costs)` = "Cost reduction (excl. vaccine costs)",
    `QALYs gained vs current` = "QALYs gained"
  ) |>
  tab_source_note(
    paste(
      "Outcomes are versus the current strategy and based on PSA iterations. Prevented events and QALYs gained are positive when the strategy improves on current; cost reduction is positive when the strategy is cost-saving excluding vaccine acquisition costs (administration cost is included). The healthcare-perspective scenario excludes productivity costs from the cost reduction.",
      flu_cr_note,
      "In scenario 1c the combination vaccine is offered only to everyone aged 70 and over plus high-risk adults aged 50 and over; low-risk 60-69-year-olds keep the standard-dose influenza vaccine at existing influenza uptake and receive no COVID-19 vaccine. The comparator's COVID-19 programme is restricted to the same group, so withdrawing COVID-19 vaccination from low-risk 60-69-year-olds raises the modelled COVID-19 burden in both arms above the observed incidence; the no-vaccination incidence is back-calculated from the actual 60+ programme, as in every other scenario. Each strategy is restricted to, and run against, its own eligible cohort; the two runs are reported together as one scenario.",
      "Scenario 1d reproduces the assumption in van der Pol et al. (Vaccine 2024;42(15):3429-36), who gave standard-dose influenza vaccine a 28.5% (95% CI 10.0-42.3%) VE against cardiorespiratory hospitalisation versus no vaccination. That figure traces to a post-myocardial-infarction trial's cardiovascular-event outcome (IAMI, Frobert et al. 2021) and a cost-effectiveness model (Chit et al. 2015), not to a measurement of standard-dose influenza vaccine's effect on the broad, non-influenza-coded cardiorespiratory outcome used here; it is shown for comparability with that published precedent, not as an evidence-based base-case estimate."
    )
  ) |>
  default_tablestyle()
table_scenarios
save_table(table_scenarios, "main_table4_scenarios")

fmt_distribution <- function(
  distribution,
  nom = NA_real_,
  denom = NA_real_,
  se = NA_real_,
  min = NA_real_,
  max = NA_real_,
  mean = NA_real_,
  sd = NA_real_
) {
  distribution <- as.character(distribution)
  if (
    length(distribution) != 1 || is.na(distribution) || distribution == "none"
  ) {
    return("none")
  }
  if (distribution == "beta") {
    return(sprintf("Beta(%s, %s)", signif(nom, 3), signif(denom - nom, 3)))
  }
  if (distribution == "gamma") {
    if (!is.na(nom)) {
      return(sprintf("Gamma(%s, %s)", signif(nom, 3), signif(denom, 3)))
    }
    shape <- (mean^2) / (sd^2)
    scale <- (sd^2) / mean
    return(sprintf("Gamma(%s, %s)", signif(shape, 3), signif(scale, 3)))
  }
  if (distribution == "truncnorm") {
    m <- if (!is.na(mean)) mean else nom / denom
    return(sprintf("Truncnorm(%s, %s, 0, 1)", signif(m, 3), signif(se, 3)))
  }
  if (distribution == "pert") {
    fr <- nom / denom
    min_s <- min / denom
    max_s <- max / denom
    mode <- (6 * fr - min_s - max_s) / 4
    return(sprintf(
      "PERT(%s, %s, %s)",
      signif(min_s, 3),
      signif(mode, 3),
      signif(max_s, 3)
    ))
  }
  if (distribution == "uniform") {
    return(sprintf(
      "Uniform(%s, %s)",
      signif(min / denom, 3),
      signif(max / denom, 3)
    ))
  }
  as.character(distribution)
}

norm_cols <- function(df) {
  needed <- c("nom", "denom", "se", "min", "max", "mean", "sd")
  for (col in needed) {
    if (!col %in% names(df)) df[[col]] <- NA_real_
  }
  df
}

add_dist_fmt <- function(df) {
  df |>
    norm_cols() |>
    rowwise() |>
    mutate(
      distribution_fmt = fmt_distribution(
        distribution,
        nom,
        denom,
        se,
        min,
        max,
        mean,
        sd
      )
    ) |>
    ungroup()
}

fmt_num_input <- function(x, accuracy = 1) scales::comma(x, accuracy = accuracy)
fmt_pct_input <- function(x, accuracy = 0.1) {
  scales::percent(x, accuracy = accuracy)
}
fmt_eur_input <- function(x, accuracy = 0.01) {
  scales::dollar(x, prefix = "€", accuracy = accuracy)
}
agelabel <- function(lo, hi, cap = 90) {
  case_when(
    hi >= cap ~ paste0(lo, "+"),
    lo == hi ~ as.character(lo),
    TRUE ~ paste0(lo, "-", hi)
  )
}

input_label_map <- c(
  "Non-medicaly attended costs" = "Non-medically attended illness, cost per episode",
  "Transport costs gp visit" = "Transport, GP visit",
  "Medication following gp visit" = "Medication following GP visit",
  "Gp visit" = "GP visit",
  "Productivity loss factor, non-gp attended care" = "Productivity loss factor, non-medically attended illness",
  "Productivity loss factor, gp-attended care" = "Productivity loss factor, GP-attended illness",
  "Distance to hospital" = "Distance to hospital, km",
  "All ages" = "Total, 50 years and older"
)
relabel_input <- function(x) {
  x <- if_else(x %in% names(input_label_map), input_label_map[x], x)
  x <- gsub("(\\d)-(\\d)", "\\1\u2013\\2", x)
  gsub("(\\d+)\\+", "\u2265\\1", x)
}

build_input_gt <- function(dat, footnote) {
  dat |>
    select(category, input, base_case, distribution, source) |>
    mutate(input = relabel_input(input)) |>
    gt(groupname_col = "category", rowname_col = "input") |>
    cols_label(
      base_case = "Base case",
      distribution = "Distribution",
      source = "Source"
    ) |>
    cols_width(
      stub() ~ pct(34),
      base_case ~ pct(15),
      distribution ~ pct(21),
      source ~ pct(30)
    ) |>
    tab_source_note(footnote) |>
    default_tablestyle() |>
    tab_options(table.width = pct(100))
}

read_ve_inputs <- function(settings_file, outcomes, vaccine_label) {
  y <- yaml::read_yaml(stringr::str_c(
    "II.Data/vaccines/",
    settings_file,
    ".yaml"
  ))
  purrr::map_dfr(outcomes, function(oc) {
    eff <- vaccine$read_ve_initial(y$effect[[oc$key]], oc$key, settings_file)
    tibble(
      input = stringr::str_c(
        vaccine_label,
        ", ",
        oc$label,
        if_else(
          eff$band == "all",
          "",
          stringr::str_c(
            ", ages ",
            if_else(
              eff$age_max >= 100,
              stringr::str_c(eff$age_min, "+"),
              stringr::str_replace(eff$band, "-", "–")
            )
          )
        )
      ),
      base_case = gsub(
        "-",
        "−",
        sprintf(
          "%s%% (%s%% to %s%%)",
          signif(eff$point * 100, 3),
          signif(eff$low * 100, 3),
          signif(eff$high * 100, 3)
        ),
        fixed = TRUE
      ),
      distribution = "Log-normal (on relative risk), PSA",
      source = eff$ref
    )
  })
}

read_ae_inputs <- function(settings_file, vaccine_label) {
  y <- yaml::read_yaml(stringr::str_c(
    "II.Data/vaccines/",
    settings_file,
    ".yaml"
  ))
  ae <- y$adverse_events
  types <- tibble::tribble(
    ~key              , ~label                                 ,
    "grade3_local"    , "Probability, any Grade 3 local AE"    ,
    "grade3_systemic" , "Probability, any Grade 3 systemic AE" ,
    "grade4_local"    , "Probability, any Grade 4 local AE"    ,
    "grade4_systemic" , "Probability, any Grade 4 systemic AE"
  )
  purrr::map_dfr(seq_len(nrow(types)), function(i) {
    blk <- ae[[types$key[[i]]]]
    prob <- if (is.null(blk$denom) || blk$denom == 0) 0 else blk$nom / blk$denom
    tibble(
      category = "Vaccine safety (adverse events, per vaccine)",
      input = stringr::str_c(vaccine_label, " - ", types$label[[i]]),
      base_case = fmt_pct_input(prob),
      distribution = if (
        !is.null(blk$distribution) && blk$distribution == "beta"
      ) {
        "Beta, PSA"
      } else {
        "Fixed"
      },
      source = blk$ref
    )
  })
}

inputs_cohort <- tibble(
  category = "Cohort",
  input = "Cohort",
  base_case = sprintf(
    "Closed cohort, ages %d-%d, %d/%d vaccination season (single season, annual time step)",
    settings$min_age,
    settings$max_age,
    settings$start_year,
    (settings$start_year + 1) %% 100
  ),
  distribution = "none",
  source = "CBS StatLine (85721NED/85743NED population; 82887NED nursing home; 37360NED life expectancy)"
)

pop_by_agecat <- population |>
  filter(strategy == "no_vaccine") |>
  group_by(age_cat) |>
  summarise(pop = sum(population), .groups = "drop")

inputs_population <- pop_by_agecat |>
  bind_rows(tibble(age_cat = "All ages", pop = sum(pop_by_agecat$pop))) |>
  transmute(
    category = "Population size by age group",
    input = age_cat,
    base_case = fmt_num_input(pop, accuracy = 1),
    distribution = "none",
    source = "CBS StatLine (85721NED/85743NED)"
  )

high_risk_population <- collect(arrow::open_dataset(
  "II.Data/demographics/high_risk_population"
))

inputs_riskgroup <- high_risk_population |>
  filter(max_age >= settings$min_age) |>
  transmute(
    category = "Risk group size by age group",
    input = agelabel(min_age, max_age, cap = 90),
    base_case = fmt_pct_input(prop),
    distribution = "none",
    source = if_else(
      min_age == 50,
      "Nivel (placeholder value - see footnote)",
      "Nivel Monitor Vaccinatiegraad NPG 2023"
    )
  )

nursing_home_prop <- collect(arrow::open_dataset(
  "II.Data/demographics/nursing_home"
))
inputs_nursing_prop <- nursing_home_prop |>
  filter(min_age %in% c(50, 60, 70, 80, 90, 95)) |>
  transmute(
    category = "Nursing home residency and mortality",
    input = stringr::str_c(
      "Nursing home residency, age ",
      agelabel(min_age, max_age, cap = 95)
    ),
    base_case = fmt_pct_input(prop_nursing, accuracy = 0.01),
    distribution = "none",
    source = "CBS StatLine 82887NED"
  )

inputs_nursing_mort <- flu_dat$probs |>
  filter(param == "p_nurhom_mort") |>
  add_dist_fmt() |>
  transmute(
    category = "Nursing home residency and mortality",
    input = "Annual all-cause mortality rate in nursing homes",
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = "Manyam 2024"
  )

inputs_seasonality <- flu_dat$seasonality |>
  arrange(match(month, c(10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8, 9))) |>
  transmute(
    category = "Seasonality",
    input = month.name[month],
    base_case = fmt_pct_input(prop_cases),
    distribution = "none",
    source = "NIVEL 2024 - see footnote (applied identically to influenza and COVID-19 arms)"
  )

inputs_gp_visit <- flu_dat$probs |>
  filter(param == "p_gp_visit") |>
  add_dist_fmt() |>
  transmute(
    category = "Shared clinical probabilities",
    input = stringr::str_c(
      "Probability of GP visit given infection, age ",
      agelabel(age_start, age_end, cap = 65)
    ),
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

inputs_ed_hosp <- flu_dat$probs |>
  filter(param == "p_ed_hosp") |>
  add_dist_fmt() |>
  transmute(
    category = "Shared clinical probabilities",
    input = stringr::str_c(
      "ED visit leading to hospitalization, age ",
      agelabel(age_start, age_end, cap = 60)
    ),
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

inputs_hosp_costs <- flu_dat$costs |>
  filter(cost_category == "hospitalization", end_age >= settings$min_age) |>
  arrange(cost_item, start_age) |>
  add_dist_fmt() |>
  transmute(
    category = "Costs (shared)",
    input = stringr::str_c(
      if_else(
        cost_item == "hospitalization, general ward",
        "Hospitalization, general ward, age ",
        "Hospitalization, including ICU, age "
      ),
      agelabel(start_age, end_age, cap = 90)
    ),
    base_case = fmt_eur_input(mean),
    distribution = distribution_fmt,
    source = reference
  )

inputs_other_costs <- flu_dat$costs |>
  filter(
    cost_item %in%
      c(
        "gp visit",
        "emergency department visit",
        "non-medicaly attended costs",
        "transport costs gp visit",
        "medication following gp visit"
      )
  ) |>
  add_dist_fmt() |>
  transmute(
    category = "Costs (shared)",
    input = stringr::str_to_sentence(cost_item),
    base_case = fmt_eur_input(mean),
    distribution = distribution_fmt,
    source = reference
  )

ed_ambulance_share <- 0.3

inputs_transport <- tibble(
  category = "Costs (shared)",
  input = c(
    "Hospital, price per km",
    "Hospital, parking costs",
    "Distance to hospital",
    "Ambulance ride, emergency transport",
    "ED by ambulance, % of transports to hospital"
  ),
  base_case = c(
    fmt_eur_input(reference_prices$get_value(
      "Auto, kosten per kilometer",
      currency_year_out = settings$currency_year
    )),
    fmt_eur_input(reference_prices$get_value(
      "Auto, parkeerkosten per bezoek",
      currency_year_out = settings$currency_year
    )),
    fmt_num_input(
      reference_prices$get_value(
        "Gemiddelde afstand van huishouden tot ziekenhuis (excl. buitenpolikliniek)"
      ),
      accuracy = 0.1
    ),
    fmt_eur_input(reference_prices$get_value(
      "Ambulancerit, spoedvervoer",
      currency_year_out = settings$currency_year
    )),
    fmt_pct_input(ed_ambulance_share, accuracy = 1)
  ),
  distribution = "none",
  source = c(
    rep("Dutch costing manual 2024", 4),
    "Assumption based on Zeevat et al. 2025"
  )
)

inputs_indirect <- bind_rows(
  productivity_import |>
    filter(indicator == "participation", min_age >= 50, min_age < 75) |>
    transmute(
      category = "Indirect costs (shared)",
      input = stringr::str_c(
        "Percentage in labour force, age ",
        agelabel(min_age, max_age, cap = 999)
      ),
      base_case = fmt_pct_input(value),
      distribution = "none",
      source = reference
    ),
  tibble(
    category = "Indirect costs (shared)",
    input = "Percentage in labour force, age 75+",
    base_case = fmt_pct_input(0),
    distribution = "none",
    source = "assumption"
  ),
  flu_dat$outcomes |>
    filter(category == "productivity_factor") |>
    transmute(
      category = "Indirect costs (shared)",
      input = stringr::str_c("Productivity loss factor, ", item),
      base_case = fmt_pct_input(mean),
      distribution = "none",
      source = reference
    ),
  ref_prices |>
    filter(cost_category == "productivity") |>
    transmute(
      category = "Indirect costs (shared)",
      input = stringr::str_to_sentence(cost_item),
      base_case = fmt_eur_input(mean),
      distribution = "none",
      source = "Dutch costing manual 2024"
    ),
  productivity_import |>
    filter(indicator == "friction_period") |>
    transmute(
      category = "Indirect costs (shared)",
      input = "Friction period, days",
      base_case = fmt_num_input(value, accuracy = 0.1),
      distribution = "none",
      source = reference
    )
)

inputs_utility <- flu_dat$qol |>
  filter(maxage >= settings$min_age) |>
  transmute(
    category = "QALY inputs (shared)",
    input = stringr::str_c(
      "Baseline utility, age ",
      agelabel(minage, maxage, cap = 75)
    ),
    base_case = fmt_num_input(mean, accuracy = 0.001),
    distribution = sprintf(
      "Truncnorm(%s, %s, 0, 1)",
      signif(mean, 3),
      signif(se, 3)
    ),
    source = "Szende et al. 2014"
  )

inputs_decrement_duration <- flu_dat$outcomes |>
  filter(
    (category == "duration" &
      item %in% c("non-gp attended care", "gp-attended care")) |
      (category == "decrement" &
        item %in%
          c("utility decrement (average)", "utility decrement (mild)")) |
      (category == "qaly_loss" & item == "QALY loss following hospitalization")
  ) |>
  add_dist_fmt() |>
  transmute(
    input = case_when(
      category == "decrement" & item == "utility decrement (average)" ~
        "Utility decrement, symptomatic infection per day (GP-attended)",
      category == "decrement" & item == "utility decrement (mild)" ~
        "Utility decrement, symptomatic infection per day (non-medically attended)",
      category == "duration" & item == "non-gp attended care" ~
        "Duration, non-medically attended illness, days",
      category == "duration" & item == "gp-attended care" ~
        "Duration, GP-attended illness, days",
      item == "QALY loss following hospitalization" ~
        "QALY loss in year following hospitalization"
    ),
    category = "QALY inputs (shared)",
    base_case = fmt_num_input(mean, accuracy = 0.001),
    distribution = distribution_fmt,
    source = reference
  )

inputs_ae <- bind_rows(
  read_ae_inputs("flu_sd", "SD-IIV (current influenza)"),
  read_ae_inputs("flu_mrna", "Combination vaccine (mRNA-1083)"),
  read_ae_inputs("covid_current", "BNT162b2 (current COVID-19)"),
  flu_dat$costs |>
    filter(cost_item == "adverse event, grade 3") |>
    add_dist_fmt() |>
    transmute(
      category = "Vaccine safety (adverse events, shared)",
      input = "Cost, adverse event (per grade 3/4 event)",
      base_case = fmt_eur_input(mean),
      distribution = distribution_fmt,
      source = reference
    ),
  flu_dat$outcomes |>
    filter(
      item %in%
        c(
          "local adverse event",
          "systemic adverse event"
        ) &
        category == "qaly_loss"
    ) |>
    add_dist_fmt() |>
    mutate(
      ae_decrement = flu_dat$outcomes$mean[
        flu_dat$outcomes$item == "utility decrement (mild)"
      ],
      ae_days = mean * 365 / ae_decrement,
      all_ages = !is.na(start_age) &
        start_age <= settings$min_age &
        end_age >= settings$max_age
    ) |>
    transmute(
      category = "Vaccine safety (adverse events, shared)",
      input = stringr::str_c(
        "QALY loss, ",
        item,
        if_else(
          !is.na(start_age) & item == "systemic adverse event" & !all_ages,
          stringr::str_c(", age ", agelabel(start_age, end_age, cap = 65)),
          ""
        ),
        if_else(
          item == "systemic adverse event" & all_ages,
          stringr::str_c(
            " (utility decrement ",
            fmt_num_input(ae_decrement, accuracy = 0.001),
            " for ",
            format(round(ae_days, 1)),
            if_else(round(ae_days, 1) == 1, " day)", " days)")
          ),
          ""
        )
      ),
      base_case = fmt_num_input(mean, accuracy = 0.00001),
      distribution = distribution_fmt,
      source = reference
    )
)

inputs_flu_hosp <- flu_dat$probs |>
  filter(
    param %in%
      c(
        "p_hosp_inc_narrow",
        "p_hosp_inc_broad",
        "p_hosp_cfr_narrow",
        "p_hosp_cfr_broad"
      )
  ) |>
  arrange(
    match(
      param,
      c(
        "p_hosp_inc_narrow",
        "p_hosp_cfr_narrow",
        "p_hosp_inc_broad",
        "p_hosp_cfr_broad"
      )
    ),
    age_start
  ) |>
  add_dist_fmt() |>
  transmute(
    param,
    input = stringr::str_c(
      case_when(
        param ==
          "p_hosp_inc_narrow" ~ "Hospitalization incidence, narrow (influenza-coded), age ",
        param ==
          "p_hosp_inc_broad" ~ "Hospitalization incidence, broad (cardiorespiratory, excl. flu/COVID), age ",
        param ==
          "p_hosp_cfr_narrow" ~ "Hospital case-fatality rate, narrow, age ",
        param == "p_hosp_cfr_broad" ~ "Hospital case-fatality rate, broad, age "
      ),
      agegroup
    ),
    category = "Incidence (influenza-specific)",
    base_case = fmt_pct_input(prob, accuracy = 0.01),
    distribution = distribution_fmt,
    source = reference
  )

inputs_flu_icu <- flu_dat$probs |>
  filter(param == "p_hosp_icu", age_end >= settings$min_age) |>
  add_dist_fmt() |>
  transmute(
    category = "Incidence (influenza-specific)",
    input = stringr::str_c(
      "Probability ICU after hospitalization, age ",
      agelabel(age_start, age_end, cap = 98),
      " - see footnote on age labels"
    ),
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

inputs_flu_gp <- flu_dat$probs |>
  filter(param == "p_gp_flu") |>
  add_dist_fmt() |>
  transmute(
    category = "Incidence (influenza-specific)",
    input = stringr::str_c(
      "GP visits per population, age ",
      agelabel(age_start, age_end, cap = 65)
    ),
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

inputs_flu_nurshome <- flu_dat$probs |>
  filter(param == "p_nurhom_mort_flu") |>
  add_dist_fmt() |>
  transmute(
    category = "Incidence (influenza-specific)",
    input = "Nursing home mortality attributable to influenza, % of total",
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

flu_le_row <- flu_dat$outcomes |>
  filter(item == "life expectancy nursing homes (years)")
flu_le_ok <- nrow(flu_le_row) == 1 &&
  flu_le_row$distribution[1] %in% c("gamma", "none") &&
  !is.na(flu_le_row$mean[1])

inputs_flu_nursing_le <- if (flu_le_ok) {
  flu_le_row |>
    add_dist_fmt() |>
    transmute(
      category = "Incidence (influenza-specific)",
      input = "Remaining life expectancy in a nursing home after an averted influenza death, years",
      base_case = fmt_num_input(mean, accuracy = 0.001),
      distribution = distribution_fmt,
      source = reference
    )
} else {
  tibble(
    category = "Incidence (influenza-specific)",
    input = "Remaining life expectancy in a nursing home after an averted influenza death, years",
    base_case = "Data error (malformed row in source CSV)",
    distribution = "n/a",
    source = "II.Data/flu/outcomes/base_case.csv (row could not be read at build time)"
  )
}

inputs_flu_vacc_price <- tibble(
  category = "Vaccine characteristics (influenza)",
  input = c(
    "Vaccine acquisition cost, standard-dose",
    "Vaccine administration cost"
  ),
  base_case = c(
    fmt_eur_input(settings$flu$vaccines$flu_sd$price),
    fmt_eur_input(flu_dat$costs$mean[
      flu_dat$costs$cost_item == "administration costs"
    ])
  ),
  distribution = "none",
  source = c(
    "Van der Pol et al. 2024",
    flu_dat$costs$reference[flu_dat$costs$cost_item == "administration costs"]
  )
)

inputs_flu_uptake <- read.csv(
  "II.Data/coverage/flu.csv",
  fileEncoding = "latin1"
) |>
  filter(risk.group != "average") |>
  transmute(
    risk_group = risk.group,
    category = stringr::str_c(
      "Vaccine uptake, community (",
      stringr::str_to_title(risk.group),
      "-risk)"
    ),
    input = stringr::str_c("Age ", agelabel(age_start, age_end, cap = 90)),
    base_case = fmt_pct_input(coverage),
    distribution = "none",
    source = reference
  )

inputs_flu_ve <- bind_rows(
  read_ve_inputs(
    "flu_sd",
    list(
      list(
        key = "non_medical",
        label = "all endpoints (non-medically attended / GP-visit / hospitalization)"
      ),
      list(
        key = "hosp_broad",
        label = "hospitalization, broad/cardiorespiratory (vs no vaccine; base case -- see scenario 1d for the Van der Pol et al. alternative)"
      )
    ),
    "Standard-dose vs no vaccine"
  ) |>
    mutate(category = "Vaccine characteristics (influenza)"),
  read_ve_inputs(
    "flu_mrna",
    list(
      list(
        key = "non_medical",
        label = "non-medically attended, influenza-like illness (relative to standard-dose)"
      ),
      list(
        key = "out_lower",
        label = "GP-visit, outpatient visit (relative to standard-dose)"
      ),
      list(
        key = "hosp_narrow",
        label = "hospitalization, narrow/influenza-coded (relative to standard-dose)"
      ),
      list(
        key = "hosp_broad",
        label = "hospitalization, broad/cardiorespiratory (relative to standard-dose)"
      )
    ),
    "mRNA-combination component"
  ) |>
    mutate(category = "Vaccine characteristics (influenza)"),
  read_ve_inputs(
    "flu_sd_vdp",
    list(list(
      key = "hosp_broad",
      label = "hospitalization, broad/cardiorespiratory (vs no vaccine)"
    )),
    "Standard-dose (scenario 1d only)"
  ) |>
    mutate(category = "Vaccine characteristics (influenza)")
)

inputs_covid_hosp <- covid_dat$probs |>
  filter(
    param %in% c("p_hosp_inc_narrow", "p_hosp_cfr_narrow"),
    age_end >= settings$min_age
  ) |>
  arrange(
    match(param, c("p_hosp_inc_narrow", "p_hosp_cfr_narrow")),
    age_start
  ) |>
  add_dist_fmt() |>
  transmute(
    param,
    category = "Incidence (COVID-19-specific)",
    input = stringr::str_c(
      case_when(
        param ==
          "p_hosp_inc_narrow" ~ "Hospitalization incidence, narrow (COVID-specific), age ",
        param ==
          "p_hosp_cfr_narrow" ~ "Hospital case-fatality rate, narrow, age "
      ),
      agegroup
    ),
    base_case = fmt_pct_input(prob, accuracy = 0.001),
    distribution = distribution_fmt,
    source = reference
  )

inputs_covid_icu <- covid_dat$probs |>
  filter(param == "p_hosp_icu", nom > 0, age_end >= settings$min_age) |>
  add_dist_fmt() |>
  transmute(
    category = "Incidence (COVID-19-specific)",
    input = stringr::str_c(
      "Probability ICU after hospitalization, age ",
      agelabel(age_start, age_end, cap = 90)
    ),
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

inputs_covid_gp <- covid_dat$probs |>
  filter(param == "p_gp_covid") |>
  add_dist_fmt() |>
  transmute(
    category = "Incidence (COVID-19-specific)",
    input = stringr::str_c(
      "GP visits per population, age ",
      agelabel(age_start, age_end, cap = 65)
    ),
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = reference
  )

inputs_covid_nurshome <- covid_dat$probs |>
  filter(param == "p_nurhom_mort_covid") |>
  add_dist_fmt() |>
  transmute(
    category = "Incidence (COVID-19-specific)",
    input = "Nursing home mortality attributable to COVID-19, % of total",
    base_case = fmt_pct_input(prob),
    distribution = distribution_fmt,
    source = stringr::str_c(
      reference,
      " - see footnote (documentation mismatch vs aicontext/mrna1083.md)"
    )
  )

covid_le_row <- covid_dat$outcomes |>
  filter(item == "life expectancy nursing homes (years)")
covid_le_ok <- nrow(covid_le_row) == 1 &&
  covid_le_row$distribution[1] %in% c("gamma", "none") &&
  !is.na(covid_le_row$mean[1])

inputs_covid_nursing_le <- if (covid_le_ok) {
  covid_le_row |>
    add_dist_fmt() |>
    transmute(
      category = "Incidence (COVID-19-specific)",
      input = "Remaining life expectancy in a nursing home after an averted COVID-19 death, years",
      base_case = fmt_num_input(mean, accuracy = 0.001),
      distribution = distribution_fmt,
      source = reference
    )
} else {
  tibble(
    category = "Incidence (COVID-19-specific)",
    input = "Remaining life expectancy in a nursing home after an averted COVID-19 death, years",
    base_case = "Data error (malformed row in source CSV)",
    distribution = "n/a",
    source = "II.Data/covid/outcomes/base_case.csv (row could not be read at build time; influenza-arm equivalent is 0.333 years (Gamma) for comparison)"
  )
}

inputs_covid_vacc_price <- tibble(
  category = "Vaccine characteristics (COVID-19)",
  input = "Vaccine administration cost",
  base_case = fmt_eur_input(covid_dat$costs$mean[
    covid_dat$costs$cost_item == "administration costs"
  ]),
  distribution = "none",
  source = covid_dat$costs$reference[
    covid_dat$costs$cost_item == "administration costs"
  ]
)

inputs_covid_uptake <- read.csv(
  "II.Data/coverage/covid.csv",
  fileEncoding = "latin1"
) |>
  filter(risk.group == "average") |>
  transmute(
    category = "Vaccine uptake, by age",
    input = stringr::str_c("Age ", agelabel(age_start, age_end, cap = 90)),
    base_case = fmt_pct_input(coverage),
    distribution = "none",
    source = stringr::str_c(
      reference,
      if_else(
        age_start == 50,
        " - see footnote (high-risk 50-59 exception)",
        ""
      )
    )
  )

inputs_covid_ve <- bind_rows(
  read_ve_inputs(
    "covid_current",
    list(
      list(
        key = "non_medical",
        label = "non-medically attended / GP-visit (vs no vaccine)"
      ),
      list(
        key = "hosp_narrow",
        label = "hospitalization, COVID-specific (vs no vaccine)"
      )
    ),
    "Current vaccine vs no vaccine"
  ) |>
    mutate(category = "Vaccine characteristics (COVID-19)"),
  read_ve_inputs(
    "covid_1283_rwe",
    list(
      list(
        key = "non_medical",
        label = "non-medically attended (relative to current vaccine)"
      ),
      list(
        key = "out_lower",
        label = "GP-visit (relative to current vaccine)"
      ),
      list(
        key = "hosp_narrow",
        label = "hospitalization, COVID-specific (relative to current vaccine)"
      )
    ),
    "mRNA-1283 combination component"
  ) |>
    mutate(category = "Vaccine characteristics (COVID-19)")
)

table_inputs_a1_data <- bind_rows(
  inputs_cohort,
  inputs_population |> mutate(category = "Population size, by age group"),
  inputs_riskgroup |> mutate(category = "Risk-group size, by age group")
) |>
  mutate(category = factor(category, levels = unique(category)))

table_inputs_a1 <- build_input_gt(
  table_inputs_a1_data,
  "The age 50-59 risk-group headcount is an explicit placeholder in the underlying data-preparation script, not a Nivel estimate."
)
table_inputs_a1
save_table(table_inputs_a1, "appendix_tableA1_population")

gp_visits_flu <- inputs_flu_gp |>
  mutate(
    category = "GP visits per population",
    input = stringr::str_replace(
      input,
      "^GP visits per population, ",
      "Influenza, "
    )
  )
gp_visits_covid <- inputs_covid_gp |>
  mutate(
    category = "GP visits per population",
    input = stringr::str_replace(
      input,
      "^GP visits per population, ",
      "COVID-19, "
    )
  )

flu_hosp_inc_narrow_a2 <- inputs_flu_hosp |>
  filter(param == "p_hosp_inc_narrow") |>
  mutate(
    category = "Hospitalization incidence, influenza (narrow, influenza-coded)"
  )
flu_hosp_inc_broad_a2 <- inputs_flu_hosp |>
  filter(param == "p_hosp_inc_broad") |>
  mutate(
    category = "Hospitalization incidence, influenza (broad, cardiorespiratory excl. flu/COVID)"
  )
flu_hosp_season_a2 <- flu_dat$probs |>
  filter(param == "p_hosp_broad_season") |>
  mutate(prob = nom / denom) |>
  add_dist_fmt() |>
  transmute(
    param,
    input = "Share of broad admissions within the respiratory season (weeks 40-20)",
    category = "Hospitalization incidence, influenza (broad, cardiorespiratory excl. flu/COVID)",
    base_case = fmt_pct_input(prob, accuracy = 0.1),
    distribution = distribution_fmt,
    source = reference
  )
flu_hosp_cfr_narrow_a2 <- inputs_flu_hosp |>
  filter(param == "p_hosp_cfr_narrow") |>
  mutate(category = "Hospital case-fatality rate, influenza (narrow)")
flu_hosp_cfr_broad_a2 <- inputs_flu_hosp |>
  filter(param == "p_hosp_cfr_broad") |>
  mutate(category = "Hospital case-fatality rate, influenza (broad)")

covid_hosp_inc_narrow_a2 <- inputs_covid_hosp |>
  filter(param == "p_hosp_inc_narrow") |>
  mutate(
    category = "Hospitalization incidence, COVID-19 (narrow, COVID-specific)"
  )
covid_hosp_cfr_narrow_a2 <- inputs_covid_hosp |>
  filter(param == "p_hosp_cfr_narrow") |>
  mutate(category = "Hospital case-fatality rate, COVID-19 (narrow)")

flu_icu_a2 <- inputs_flu_icu |>
  mutate(
    category = "Probability of ICU after hospitalization, influenza¹",
    input = stringr::str_remove(input, " - see footnote on age labels")
  )
covid_icu_a2 <- inputs_covid_icu |>
  mutate(category = "Probability of ICU after hospitalization, COVID-19")

nursing_home_a2 <- bind_rows(
  inputs_nursing_prop |> mutate(category = "Nursing home"),
  inputs_nursing_mort |> mutate(category = "Nursing home"),
  inputs_flu_nurshome |> mutate(category = "Nursing home"),
  inputs_covid_nurshome |>
    mutate(
      category = "Nursing home",
      base_case = stringr::str_c(base_case, "²"),
      source = stringr::str_remove(
        source,
        " - see footnote \\(documentation mismatch vs aicontext/mrna1083\\.md\\)"
      )
    ),
  inputs_flu_nursing_le |> mutate(category = "Nursing home"),
  inputs_covid_nursing_le |> mutate(category = "Nursing home")
)

table_inputs_a2_data <- bind_rows(
  inputs_gp_visit |> mutate(category = "Care-seeking and ED referral (shared)"),
  inputs_ed_hosp |> mutate(category = "Care-seeking and ED referral (shared)"),
  gp_visits_flu,
  gp_visits_covid,
  flu_hosp_inc_narrow_a2,
  flu_hosp_inc_broad_a2,
  flu_hosp_season_a2,
  covid_hosp_inc_narrow_a2,
  flu_hosp_cfr_narrow_a2,
  flu_hosp_cfr_broad_a2,
  covid_hosp_cfr_narrow_a2,
  flu_icu_a2,
  covid_icu_a2,
  nursing_home_a2
) |>
  mutate(category = factor(category, levels = unique(category)))

table_inputs_a2 <- build_input_gt(
  table_inputs_a2_data,
  paste0(
    "¹ Age-band labels for influenza ICU probability in the underlying data file do not match their own age_start/age_end columns; the numeric bounds shown here are those used in the model. ",
    "² The COVID-19 nursing-home mortality fraction does not match the ~2.8% derivation documented in the underlying analysis script; unresolved at the time of writing."
  )
)
table_inputs_a2
save_table(table_inputs_a2, "appendix_tableA2_incidence")

hosp_dx <- collect(arrow::open_dataset("II.Data/hospitalization/probs")) |>
  select(icd, nl_descr, icd_code, starts_with("cat_")) |>
  distinct()

hosp_dx_keys <- c(
  "lower respiratory infections" = "A025637",
  "influenza" = "A025640",
  "covid-19" = "A050879",
  "tia" = "A025632",
  "ischaemic heart disease" = "A025619",
  "cerebrovascular diseases" = "A025633",
  "heart failure" = "A025624"
)

hosp_dx_english <- c(
  "influenza" = "Influenza",
  "covid-19" = "COVID-19",
  "lower respiratory infections" = "Lower respiratory tract infections",
  "ischaemic heart disease" = "Ischaemic heart disease",
  "heart failure" = "Heart failure",
  "cerebrovascular diseases" = "Cerebrovascular disease (other stroke)",
  "tia" = "Transient ischaemic attack (TIA)"
)

hosp_dx_order <- names(hosp_dx_english)

hosp_dx_labels <- hosp_dx |>
  transmute(
    icd,
    vtv = stringr::str_squish(nl_descr),
    icd10 = stringr::str_squish(
      stringr::str_replace(icd_code, "(?s)^.*ICD10-code:\\s*", "")
    )
  )

hosp_def_members <- function(outcome, exclude) {
  if (length(outcome) != 1 || is.na(outcome)) {
    return(character(0))
  }
  keep <- hosp_dx[[stringr::str_c("cat_", outcome)]]
  for (ex in exclude[!is.na(exclude)]) {
    keep <- keep & !hosp_dx[[stringr::str_c("cat_", ex)]]
  }
  hosp_dx$icd[keep]
}

hosp_definitions <- tibble(
  group = c(
    "Influenza: narrow (disease-specific)",
    "Influenza: broad (other cardiorespiratory)",
    "COVID-19: narrow (disease-specific)",
    "COVID-19: broad (other cardiorespiratory)"
  ),
  outcome = c(
    settings$flu$hospitalization_narrow,
    settings$flu$hospitalization_broad,
    settings$covid$hospitalization_narrow,
    settings$covid$hospitalization_broad
  ),
  exclude = list(
    settings$flu$hospitalization_narrow_exclude,
    settings$flu$hospitalization_broad_exclude,
    settings$covid$hospitalization_narrow_exclude,
    settings$covid$hospitalization_broad_exclude
  )
)

appendix_tableA24_hosp_definitions_data <- hosp_definitions |>
  mutate(icd = purrr::map2(outcome, exclude, hosp_def_members)) |>
  tidyr::unnest_longer(icd, keep_empty = TRUE) |>
  left_join(hosp_dx_labels, by = "icd") |>
  mutate(
    group = factor(group, levels = hosp_definitions$group),
    dx_order = match(icd, hosp_dx_order),
    diagnosis = if_else(
      is.na(icd),
      "Not modelled - no broad case definition",
      unname(hosp_dx_english[icd])
    ),
    vtv_key = unname(hosp_dx_keys[icd])
  ) |>
  arrange(group, dx_order) |>
  select(group, diagnosis, vtv, vtv_key, icd10)

appendix_tableA24_hosp_definitions <- appendix_tableA24_hosp_definitions_data |>
  gt(groupname_col = "group", rowname_col = "diagnosis") |>
  cols_label(
    vtv = "VTV category (CBS StatLine)",
    vtv_key = "VTV key",
    icd10 = "ICD-10 codes"
  ) |>
  sub_missing(everything(), missing_text = "-") |>
  tab_header(
    title = "Hospitalization case definitions: VTV categories and ICD-10 codes",
    subtitle = "Diagnosis groups included in the narrow and broad hospitalization definitions"
  ) |>
  tab_source_note(paste0(
    "Admissions and in-hospital deaths were taken from CBS StatLine table 84522NED ",
    "('Ziekenhuisopnamen; sterfte, urgentie, diagnose-indelingen CCS en VTV'), ",
    "provisional figures for calendar year ",
    settings$hospitalization_year,
    ", assumed to correspond to the ",
    settings$start_year,
    "/",
    (settings$start_year + 1) %% 100,
    " respiratory season; all urgency categories combined. ",
    "CBS classifies discharge diagnoses by VTV category (Volksgezondheid Toekomst Verkenning); ",
    "the VTV key is the StatLine dimension code used to pull the extract and the ICD-10 codes are those CBS maps to that category. ",
    "The narrow definition counts admissions coded to the disease itself. ",
    "The broad definition counts the remaining cardiorespiratory admissions and explicitly excludes the influenza- and COVID-19-coded categories, so narrow and broad are mutually exclusive and can be summed. ",
    "No broad case definition is modelled for COVID-19, so COVID-19 contributes disease-specific admissions only. ",
    "Case-fatality rates are applied separately to narrow and broad admissions (Table A2); the resulting deaths are reported separately in Table A6."
  )) |>
  default_tablestyle()
appendix_tableA24_hosp_definitions
save_table(
  appendix_tableA24_hosp_definitions,
  "appendix_tableA24_hospitalization_definitions"
)

table_inputs_a3_data <- bind_rows(
  inputs_flu_ve |> mutate(category = "Vaccine effectiveness, influenza"),
  inputs_covid_ve |> mutate(category = "Vaccine effectiveness, COVID-19"),
  inputs_flu_uptake |>
    mutate(
      category = if_else(
        risk_group == "low",
        "Vaccine uptake, influenza, low-risk",
        "Vaccine uptake, influenza, high-risk"
      )
    ),
  inputs_covid_uptake |> mutate(category = "Vaccine uptake, COVID-19, by age")
) |>
  mutate(category = factor(category, levels = unique(category)))

table_inputs_a3 <- build_input_gt(
  table_inputs_a3_data,
  paste0(
    "Source: Supplementary Appendix Tables A2-A3. Detailed uptake is shown in addition to the headline coverage figures in Table 1 of the main text, which are used in the no-vaccination back-calculation. ",
    "Influenza uptake is taken from the Monitor Vaccinatiegraad Nationaal Programma Grieppreventie (NPG) 2023 for every age band - a single monitor year, not a multi-year aggregate; the age 50-59 low-risk value is an explicit placeholder and the age 50-59 high-risk value comes from RIVM influenza coverage figures. ",
    "COVID-19 uptake is shown for the 'average' risk group; 'low' risk-group coverage is numerically identical at every age band, and 'high' risk-group coverage differs only at age 50-59 (11.6% vs 0%)."
  )
)
table_inputs_a3
save_table(table_inputs_a3, "appendix_tableA3_vaccine_effectiveness_uptake")

vacc_costs_a4 <- bind_rows(
  inputs_flu_vacc_price |>
    mutate(
      category = "Vaccine acquisition and administration costs",
      input = recode(
        input,
        "Vaccine acquisition cost, standard-dose" = "Vaccine acquisition cost, influenza (standard-dose)",
        "Vaccine administration cost" = "Vaccine administration cost, influenza"
      )
    ),
  inputs_covid_vacc_price |>
    mutate(
      category = "Vaccine acquisition and administration costs",
      input = recode(
        input,
        "Vaccine administration cost" = "Vaccine administration cost, COVID-19"
      )
    )
)

ae_probabilities_a4 <- inputs_ae |>
  filter(category == "Vaccine safety (adverse events, per vaccine)") |>
  mutate(category = "Adverse event probabilities, by vaccine")
ae_costs_qaly_a4 <- inputs_ae |>
  filter(category == "Vaccine safety (adverse events, shared)") |>
  mutate(category = "Adverse events, costs and QALY loss")

inputs_indirect_extra <- bind_rows(
  flu_dat$outcomes |>
    filter(category == "duration", item == "hospitalization") |>
    add_dist_fmt() |>
    transmute(
      category = "Indirect costs",
      input = stringr::str_c(
        "Length of hospital stay, age ",
        agelabel(start_age, end_age, cap = 85),
        ", days"
      ),
      base_case = fmt_num_input(mean, accuracy = 0.01),
      distribution = distribution_fmt,
      source = reference
    ),
  productivity_import |>
    filter(indicator == "duration", max_age >= settings$min_age) |>
    transmute(
      category = "Indirect costs",
      input = stringr::str_c(
        "Working hours per week, age ",
        agelabel(min_age, max_age, cap = 75)
      ),
      base_case = fmt_num_input(value, accuracy = 0.1),
      distribution = "none",
      source = "CBS StatLine 85275NED"
    ),
  tibble(
    category = "Indirect costs",
    input = "Productivity loss factor, hospitalization",
    base_case = fmt_pct_input(1, accuracy = 1),
    distribution = "none",
    source = "Assumption"
  )
)

vacc_costs_covid_ref_a4 <- tibble(
  category = "Vaccine acquisition and administration costs",
  input = "Vaccine acquisition cost, COVID-19 (reference)",
  base_case = fmt_eur_input(settings$covid$vaccines$covid_current$price),
  distribution = if (is.null(price_covid_range)) {
    "none"
  } else {
    paste0(
      "Range ",
      fmt_eur_input(price_covid_range[1]),
      "–",
      fmt_eur_input(price_covid_range[2]),
      " (price analysis)"
    )
  },
  source = "Assumption"
)

table_inputs_a4_data <- bind_rows(
  inputs_hosp_costs |> mutate(category = "Healthcare costs"),
  inputs_other_costs |> mutate(category = "Healthcare costs"),
  inputs_transport |> mutate(category = "Healthcare costs"),
  inputs_indirect |> mutate(category = "Indirect costs"),
  inputs_indirect_extra,
  vacc_costs_a4,
  vacc_costs_covid_ref_a4,
  inputs_utility |> mutate(category = "QALY inputs"),
  inputs_decrement_duration |> mutate(category = "QALY inputs"),
  ae_probabilities_a4,
  ae_costs_qaly_a4
) |>
  mutate(category = factor(category, levels = unique(category)))

table_inputs_a4 <- build_input_gt(
  table_inputs_a4_data,
  "Source: Supplementary Appendix Table A1 (plus vaccine acquisition/administration costs from Tables A2-A3). Per-vaccine AE probabilities are shown here at the precision reported in the appendix; the (now superseded) Table 2 previously shown in the main text reported these at higher display precision (e.g. mRNA-1083 Grade 3 local 3.12%, SD-IIV Grade 3 local 0.13%, BNT162b2 Grade 3 local 2.14%)."
)
table_inputs_a4
save_table(table_inputs_a4, "appendix_tableA4_costs_qalys_ae")

raw_ce <- ce_icer
raw_ce |>
  mutate(intervention = strategy_labels[intervention]) |>
  select(
    intervention,
    incremental_costs_mean,
    incremental_costs_cri_low,
    incremental_costs_cri_high,
    incremental_qalys_mean,
    incremental_qalys_cri_low,
    incremental_qalys_cri_high,
    icer
  ) |>
  gt::gt(rowname_col = "intervention") |>
  cols_merge(starts_with("incremental_costs"), pattern = "{1} ({2} to {3})") |>
  cols_merge(starts_with("incremental_qalys"), pattern = "{1} ({2} to {3})") |>
  gt::fmt_currency(
    columns = c(2, 3, 4, 8),
    currency = settings$currency,
    decimals = 0
  ) |>
  gt::fmt_number(columns = c(5, 6, 7), decimals = 0) |>
  cols_label(
    incremental_costs_mean = "Incremental costs (95% CrI)",
    incremental_qalys_mean = "Incremental QALYs (95% CrI)",
    icer = "ICER (EUR/QALY)"
  ) |>
  gt::tab_source_note(
    "ICER: incremental cost-effectiveness ratio; QALY: quality-adjusted life year; CrI: credible interval"
  ) |>
  default_tablestyle()

ceac_data_raw <- ce_ceac
ceac_data_relabeled <- ceac_data_raw |>
  mutate(intervention = strategy_labels[intervention])

combi_analysis$create_ceac(
  ceac_data_relabeled,
  colors = hec_colors
)

gt_dsa_variations <- function(dat, arm_label) {
  dat |>
    gt(rowname_col = "parameter") |>
    fmt_currency(
      columns = c(nmb_low, nmb_high),
      currency = "EUR",
      decimals = 0
    ) |>
    fmt_percent(columns = c(perc_nmb_low, perc_nmb_high), decimals = 1) |>
    cols_label(
      nmb_low = "NMB (low)",
      nmb_high = "NMB (high)",
      perc_nmb_low = "Δ NMB (low)",
      perc_nmb_high = "Δ NMB (high)"
    ) |>
    sub_missing(everything(), missing_text = "-") |>
    tab_source_note(paste0(
      "Base-case reference: current practice vs ",
      arm_label,
      ". Net monetary benefit at €",
      format(wtp_nmb, big.mark = ",", scientific = FALSE),
      "/QALY, with vaccine acquisition cost excluded. Every model parameter is varied: over its 95% credible interval where the input carries a distribution (marked *), and by ±20% where it does not (marked ^). An age-specific vaccine effectiveness is varied as one parameter, every age band moving to the bound of its own credible interval at once. Ordered by NMB range."
    )) |>
    default_tablestyle()
}

appendix_tableA18_dsa_variations_strategy1 <- gt_dsa_variations(
  dsa$dsa_variations(filter(dsa_run_edit, comparison == "combi_flu")),
  strategy_labels[["combi_flu"]]
)
appendix_tableA18_dsa_variations_strategy1
save_table(
  appendix_tableA18_dsa_variations_strategy1,
  "appendix_tableA18_dsa_variations_strategy1"
)

appendix_tableA19_dsa_variations_strategy2 <- gt_dsa_variations(
  dsa$dsa_variations(filter(dsa_run_edit, comparison == "combi_covid")),
  strategy_labels[["combi_covid"]]
)
appendix_tableA19_dsa_variations_strategy2
save_table(
  appendix_tableA19_dsa_variations_strategy2,
  "appendix_tableA19_dsa_variations_strategy2"
)

costs_cri <- psa_reduce(
  costs_categorized,
  by = c("strategy", "disease", "item"),
  filter_expr = ~ strategy != "no_vaccine",
  strategy = strategy_labels[as.character(strategy)],
  strategy = droplevels(factor(strategy, levels = unname(strategy_labels)))
) |>
  group_by(strategy, disease, item) |>
  summarise(
    mean = mean(value),
    low = quantile(value, 0.025),
    high = quantile(value, 0.975),
    .groups = "drop"
  )

appendix_figA3_costs_by_category <- costs_cri |>
  filter(item != "Vaccine") |>
  ggplot(aes(x = strategy, y = mean, fill = item)) +
  geom_col(width = 0.5) +
  scale_fill_manual(values = unname(hec_colors)) +
  scale_y_continuous(
    name = "Costs",
    labels = scales::label_currency(prefix = "€")
  ) +
  facet_wrap(~disease) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(
    text = element_text(size = 22),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.spacing.x = unit(0.3, "cm"),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.text = element_text(size = rel(1), margin = margin(l = 2, r = 6)),
    panel.grid.major = element_line(color = "lightgrey"),
    panel.grid.minor = element_line(color = "lightgrey"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text = element_text(size = rel(1)),
    strip.text = element_text(size = rel(1)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )
save_figure(
  appendix_figA3_costs_by_category,
  "appendix_figA3_costs_by_category",
  width = 12,
  height = 8
)

table3_data <- psa_reduce(
  costs_categorized,
  by = c("strategy", "item"),
  filter_expr = ~ strategy != "no_vaccine" &
    !item %in% c("Vaccine", "Indirect medical")
) |>
  group_by(strategy, item) |>
  summarise(mean = mean(value), .groups = "drop") |>
  mutate(
    strategy = droplevels(factor(
      strategy_labels[as.character(strategy)],
      levels = unname(strategy_labels)
    )),
    item = factor(as.character(item), levels = t2_item_levels)
  ) |>
  arrange(item, strategy) |>
  tidyr::pivot_wider(names_from = strategy, values_from = mean)

table3 <- table3_data |>
  gt(rowname_col = "item") |>
  fmt_currency(columns = where(is.numeric), currency = "EUR", decimals = 0) |>
  grand_summary_rows(
    columns = where(is.numeric),
    fns = list(Total = ~ sum(., na.rm = TRUE)),
    fmt = ~ fmt_currency(., currency = "EUR", decimals = 0)
  ) |>
  sub_missing(everything(), missing_text = "-") |>
  tab_source_note(paste0(
    "Societal-perspective costs per season (posterior mean, EUR ",
    settings$currency_year,
    "). Vaccine acquisition cost and indirect medical (future) costs are excluded. ",
    "GP-attended care (GP consultation plus medication following the consultation) and non-medically attended care are reported as separate categories; travel costs for GP visits are reported under Transport. ",
    strat1_note,
    " ",
    strategy_labels[["combi_covid"]],
    " = combination vaccine for the current COVID target (60+ and high-risk 50+, GGD)."
  )) |>
  default_tablestyle()
table3
save_table(table3, "appendix_tableA7_costs_by_category")
res_combined <- psa_reduce(
  events_draws,
  by = c("strategy", "disease", "event"),
  filter_expr = ~ event %in%
    c(
      "mortality (hospital)",
      "mortality (nursing homes)",
      "hospitalization (total)",
      "gp visit",
      "non-medically attended cases"
    ),
  event = if_else(stringr::str_starts(event, "mortality"), "mortality", event)
) |>
  rename(events = value)

res_cri <- res_combined |>
  filter(strategy != "no_vaccine") |>
  group_by(strategy, disease, event) |>
  summarise(
    mean = mean(events),
    low = quantile(events, .025),
    high = quantile(events, .975),
    .groups = "drop"
  ) |>
  mutate(
    event = case_when(
      event == "gp visit" ~ "GP visits",
      event == "hospitalization (total)" ~ "Hospitalizations",
      event == "mortality" ~ "Mortality",
      event == "non-medically attended cases" ~ "Non-medically attended cases",
      .default = event
    ),
    strategy = strategy_labels[as.character(strategy)],
    event = factor(
      event,
      levels = c(
        "Non-medically attended cases",
        "GP visits",
        "Hospitalizations",
        "Mortality"
      )
    ),
    strategy = droplevels(factor(strategy, levels = unname(strategy_labels)))
  )

appendix_figA1_clinical_events <- res_cri |>
  ggplot(aes(x = strategy, y = mean, fill = disease)) +
  geom_col(position = "dodge") +
  geom_errorbar(
    aes(ymin = low, ymax = high),
    position = position_dodge2(width = 0.1, padding = .8)
  ) +
  scale_fill_manual(values = unname(c(hec_colors[1], hec_colors[2]))) +
  scale_y_continuous(name = "Events", labels = scales::label_number()) +
  facet_wrap(~event, scales = "free_y") +
  theme(
    text = element_text(size = 20),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.spacing.x = unit(0.3, "cm"),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.text = element_text(size = rel(1), margin = margin(l = 2, r = 6)),
    panel.grid.major = element_line(color = "lightgrey"),
    panel.grid.minor = element_line(color = "lightgrey"),
    axis.title.x = element_blank(),
    axis.text = element_text(size = rel(1)),
    strip.text = element_text(size = rel(1)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )
save_figure(
  appendix_figA1_clinical_events,
  "appendix_figA1_clinical_events",
  width = 12,
  height = 8
)

qalys_morbidity <- draws$filter_keys(
  health_draws,
  as.character(health_draws$keys$category) == "qaly" &
    !health_draws$keys$discounted
)

qalys_mortality <- draws$filter_keys(
  health_draws,
  as.character(health_draws$keys$category) == "qale" &
    health_draws$keys$discounted ==
      if_else(settings$discount_rate$health > 0, TRUE, FALSE)
)

health_cri <- psa_reduce(
  draws$bind(qalys_mortality, qalys_morbidity),
  by = c("strategy", "disease", "item"),
  filter_expr = ~ strategy != "no_vaccine",
  item = case_when(
    item == "gp visit" ~ "Outpatient cases",
    str_detect(item, "hospit") ~ "Hospitalizations",
    str_detect(item, "nurs") ~ "Nursing home mortality",
    item == "non-medically attended cases" ~ "Non-medically attended cases",
    str_detect(item, "adverse") ~ "Adverse events",
    .default = item
  ),
  strategy = case_when(
    strategy == "current" ~ "Current strategy",
    strategy == "combi_covid" ~ "Strategy 2 (GGD)",
    strategy == "combi_flu" ~ "Strategy 1 (GP)",
    .default = strategy
  ),
  item = factor(
    item,
    levels = c(
      "Adverse events",
      "Non-medically attended cases",
      "Outpatient cases",
      "Hospitalizations",
      "Nursing home mortality"
    )
  ),
  strategy = factor(
    strategy,
    levels = c(
      "Current strategy",
      "Strategy 1 (GP)",
      "Strategy 2 (GGD)"
    )
  )
) |>
  group_by(strategy, disease, item) |>
  summarise(
    mean = mean(value),
    low = quantile(value, .025),
    high = quantile(value, .975),
    .groups = "drop"
  )

appendix_figA2_qaly_loss <- health_cri |>
  ggplot(aes(x = strategy, y = mean, fill = item)) +
  geom_col(width = 0.5) +
  scale_fill_manual(values = unname(hec_colors)) +
  scale_y_continuous(
    name = "QALYs lost",
    labels = scales::label_number()
  ) +
  facet_wrap(~disease) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(
    text = element_text(size = 20),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.spacing.x = unit(0.3, "cm"),
    legend.key.width = unit(0.5, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.text = element_text(size = rel(1), margin = margin(l = 2, r = 6)),
    panel.grid.major = element_line(color = "lightgrey"),
    panel.grid.minor = element_line(color = "lightgrey"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text = element_text(size = rel(1)),
    strip.text = element_text(size = rel(1)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )
save_figure(
  appendix_figA2_qaly_loss,
  "appendix_figA2_qaly_loss",
  width = 12,
  height = 8
)

relabel_loss_item <- function(item) {
  case_when(
    item == "gp visit" ~ "Outpatient cases",
    str_detect(item, "hospit") ~ "Hospitalizations",
    str_detect(item, "nurs") ~ "Nursing home mortality",
    item == "non-medically attended cases" ~ "Non-medically attended cases",
    str_detect(item, "adverse") ~ "Adverse events",
    .default = item
  )
}

relabel_loss_strategy <- function(strategy) {
  case_when(
    strategy == "no_vaccine" ~ "No vaccination",
    strategy == "current" ~ "Current strategy",
    strategy == "combi_covid" ~ "Strategy 2 (GGD)",
    strategy == "combi_flu" ~ "Strategy 1 (GP)",
    .default = strategy
  )
}

le_mortality <- draws$filter_keys(
  health_draws,
  as.character(health_draws$keys$category) == "le" &
    health_draws$keys$discounted == disc_health
)

relabel_distinct <- function(x, relabel_fn) {
  ux <- unique(x)
  relabel_fn(ux)[match(x, ux)]
}

loss_cri_by_age <- function(d, item_levels) {
  psa_reduce(
    with_age_cat(d),
    by = c("strategy", "disease", "age_cat", "item"),
    item = relabel_distinct(item, relabel_loss_item),
    strategy = relabel_distinct(strategy, relabel_loss_strategy),
    item = factor(item, levels = item_levels),
    strategy = factor(
      strategy,
      levels = c(
        "No vaccination",
        "Current strategy",
        "Strategy 1 (GP)",
        "Strategy 2 (GGD)"
      )
    )
  ) |>
    group_by(strategy, disease, age_cat, item) |>
    summarise(
      mean = mean(value),
      low = quantile(value, .025),
      high = quantile(value, .975),
      .groups = "drop"
    )
}

qaly_item_levels <- c(
  "Adverse events",
  "Non-medically attended cases",
  "Outpatient cases",
  "Hospitalizations",
  "Nursing home mortality"
)
le_item_levels <- c("Hospitalizations", "Nursing home mortality")

qaly_cri_age <- loss_cri_by_age(
  draws$bind(qalys_mortality, qalys_morbidity),
  qaly_item_levels
)
le_cri_age <- loss_cri_by_age(le_mortality, le_item_levels)

build_loss_tbl <- function(cri_age) {
  cri_age |>
    filter(!strategy %in% c("No vaccination")) |>
    mutate(
      strategy = as.character(strategy),
      item = as.character(item)
    ) |>
    tidyr::pivot_wider(
      names_from = disease,
      values_from = c(mean, low, high),
      values_fill = 0
    ) |>
    arrange(strategy, age_cat, item)
}

build_loss_gt <- function(dat, title, note) {
  dat |>
    group_by(strategy, age_cat) |>
    gt(rowname_col = "item") |>
    summary_rows(
      groups = everything(),
      columns = where(is.numeric),
      fns = list(Total = ~ sum(.)),
      fmt = ~ fmt_number(., decimals = 0)
    ) |>
    fmt_number(columns = where(is.numeric), decimals = 0) |>
    cols_merge(
      columns = c(mean_Influenza, low_Influenza, high_Influenza),
      pattern = "{1} ({2} to {3})"
    ) |>
    cols_merge(
      columns = c(`mean_COVID-19`, `low_COVID-19`, `high_COVID-19`),
      pattern = "{1} ({2} to {3})"
    ) |>
    cols_label(
      item = "Category",
      mean_Influenza = "Influenza*",
      `mean_COVID-19` = "COVID-19"
    ) |>
    tab_header(title = title) |>
    tab_source_note(note) |>
    default_tablestyle()
}

appendix_tableA8_le_loss <- build_loss_tbl(le_cri_age) |>
  build_loss_gt(
    "Life-years lost, by age category",
    "Life-years lost due to mortality only (hospital and nursing-home deaths); discounted at 1.5%. * Note that cardiorespiratory outcomes are allocated to the influenza category."
  )
save_table(appendix_tableA8_le_loss, "appendix_tableA8_le_loss")

appendix_tableA9_qaly_loss <- build_loss_tbl(qaly_cri_age) |>
  build_loss_gt(
    "QALYs lost, by age category",
    "Morbidity QALY loss is undiscounted; mortality QALY loss is discounted at 1.5%. * Note that cardiorespiratory outcomes are allocated to the influenza category."
  )
save_table(appendix_tableA9_qaly_loss, "appendix_tableA9_qaly_loss")

pop_coverage <- population |>
  filter(season == first(season)) |>
  mutate(
    age_cat = floor(age / 10),
    age_cat = str_c(age_cat * 10, " - ", (age_cat * 10) + 9)
  ) |>
  group_by(strategy, age_cat, risk_group, vaccine_status) |>
  summarise(population = sum(population), .groups = "drop") |>
  tidyr::pivot_wider(
    names_from = vaccine_status,
    values_from = population,
    values_fill = 0
  )

appendix_tableA10_coverage_current <- pop_coverage |>
  filter(strategy == "current") |>
  mutate(
    total_pop = unvaccinated + vaccinated_flu + vaccinated_flu_covid,
    pct_flu = (vaccinated_flu + vaccinated_flu_covid) / total_pop,
    pct_covid = vaccinated_flu_covid / total_pop,
    risk_group = if_else(risk_group == "high", "High-risk", "Other population")
  ) |>
  select(risk_group, age_cat, total_pop, pct_flu, pct_covid) |>
  gt(groupname_col = "risk_group", rowname_col = "age_cat") |>
  fmt_percent(columns = c("pct_flu", "pct_covid"), decimals = 1) |>
  fmt_number(columns = "total_pop", decimals = 0) |>
  cols_label(
    total_pop = "Population",
    pct_flu = "Flu vaccine uptake",
    pct_covid = "COVID-19 vaccine uptake"
  ) |>
  tab_header(title = "Current practice") |>
  tab_source_note("Reference: Monitor Vaccination Coverage Netherlands") |>
  default_tablestyle()
save_table(
  appendix_tableA10_coverage_current,
  "appendix_tableA10_coverage_current"
)

appendix_tableA11_coverage_strategy1 <- pop_coverage |>
  filter(strategy == "combi_flu") |>
  mutate(
    total_pop = unvaccinated + vaccinated_flu_covid,
    pct_combi = vaccinated_flu_covid / total_pop,
    risk_group = if_else(risk_group == "high", "High-risk", "Other population")
  ) |>
  select(risk_group, age_cat, total_pop, pct_combi) |>
  gt(groupname_col = "risk_group", rowname_col = "age_cat") |>
  fmt_percent(columns = c("pct_combi"), decimals = 1) |>
  fmt_number(columns = "total_pop", decimals = 0) |>
  cols_label(total_pop = "Population", pct_combi = "Combi vaccine uptake") |>
  tab_header(
    title = paste0(strategy_labels[["combi_flu"]], ": combination vaccine")
  ) |>
  tab_source_note(
    "Combi uptake = current influenza uptake (everyone 60+ and high-risk 50–59). No separate COVID-19 vaccine."
  ) |>
  default_tablestyle()
save_table(
  appendix_tableA11_coverage_strategy1,
  "appendix_tableA11_coverage_strategy1"
)

pop_combi_covid_summary <- population |>
  filter(strategy == "combi_covid", season == first(season)) |>
  mutate(
    age_cat = floor(age / 10),
    age_cat = str_c(age_cat * 10, " - ", (age_cat * 10) + 9),
    vac_group = case_when(
      vaccine_status == "unvaccinated" ~ "Unvaccinated",
      flu_name %in% c("flu_mrna_combi_ggd") ~ "Combi vaccine",
      vaccine_status == "vaccinated_flu" ~ "Flu only"
    )
  ) |>
  group_by(age_cat, risk_group, vac_group) |>
  summarise(population = sum(population), .groups = "drop") |>
  tidyr::pivot_wider(
    names_from = vac_group,
    values_from = population,
    values_fill = 0
  )

appendix_tableA12_coverage_strategy2 <- pop_combi_covid_summary |>
  mutate(
    total = rowSums(across(where(is.numeric))),
    across(where(is.numeric) & !matches("total"), ~ . / total),
    risk_group = if_else(risk_group == "high", "High-risk", "Other population")
  ) |>
  select(
    risk_group,
    age_cat,
    any_of(c("Combi vaccine", "Flu only", "Unvaccinated"))
  ) |>
  gt(groupname_col = "risk_group", rowname_col = "age_cat") |>
  fmt_percent(columns = where(is.numeric), decimals = 1) |>
  tab_header(
    title = paste0(strategy_labels[["combi_covid"]], ": combination vaccine")
  ) |>
  tab_source_note(
    "Target: everyone 60+ and high-risk 50+ (matches the current COVID programme). Residual flu recipients keep the flu vaccine only."
  ) |>
  default_tablestyle()
save_table(
  appendix_tableA12_coverage_strategy2,
  "appendix_tableA12_coverage_strategy2"
)

slugify_scenario <- function(label) {
  label |>
    str_to_lower() |>
    str_replace_all("[^a-z0-9]+", "_") |>
    str_replace_all("^_+|_+$", "")
}

fig_bivariate_scenario_list <- list()

for (sc_label in scenario_levels) {
  plot_data_sc <- scenario_bivariate_grid |>
    filter(scenario == sc_label) |>
    mutate(strategy = droplevels(factor(strategy, levels = strategy_levels)))

  fig_sc <- plot_bivariate_ce(
    plot_data_sc,
    title = "Probability of cost-effectiveness of mRNA-1083 vs current strategy",
    subtitle = paste0("Scenario: ", sc_label, "."),
    price_covid_range = price_covid_range
  )

  print(fig_sc)

  fig_bivariate_scenario_list[[sc_label]] <- fig_sc
  save_figure(
    fig_sc,
    paste0("appendix_figA5_bivariate_scenario_", slugify_scenario(sc_label)),
    width = if (n_distinct(plot_data_sc$strategy) == 1) 10.5 else 13.3,
    height = 11
  )
}

strategy_vaccines <- tibble::tribble(
  ~strategy     , ~flu_vac_name        , ~covid_vac_name    ,
  "current"     , "flu_sd"             , "covid_current"    ,
  "combi_flu"   , "flu_mrna_combi"     , "covid_1283_combi" ,
  "combi_covid" , "flu_mrna_combi_ggd" , "covid_1283_combi"
)

ve_outcomes <- c(
  hosp_narrow = "hosp_narrow",
  hosp_broad = "hosp_broad",
  gp = "out_lower"
)

input_ve_iter <- function(vac_dat, vac_col, vac_name_col, disease) {
  vac_dat |>
    select(vac_name, all_of(vac_col)) |>
    tidyr::unnest(all_of(vac_col)) |>
    filter(outcome %in% ve_outcomes) |>
    mutate(iter = map(effectiveness, seq_along)) |>
    tidyr::unnest(c(effectiveness, iter)) |>
    inner_join(
      transmute(strategy_vaccines, strategy, vac_name = .data[[vac_name_col]]),
      by = "vac_name",
      relationship = "many-to-many"
    ) |>
    transmute(
      strategy,
      disease,
      outcome = names(ve_outcomes)[match(outcome, ve_outcomes)],
      iter,
      input_ve = effectiveness
    )
}

input_ve_iter_all <- bind_rows(
  input_ve_iter(flu_vac_dat, "flu_vac", "flu_vac_name", "Influenza"),
  input_ve_iter(covid_vac_dat, "covid_vac", "covid_vac_name", "COVID-19")
)

outcome_event <- c(
  hosp_narrow = "hospitalization (narrow)",
  hosp_broad = "hospitalization (broad)",
  gp = "gp visit"
)

input_abs <- input_ve_iter_all |>
  group_by(strategy, disease, outcome) |>
  summarise(
    input_mean = mean(input_ve),
    input_low = quantile(input_ve, 0.025),
    input_high = quantile(input_ve, 0.975),
    .groups = "drop"
  ) |>
  mutate(event = outcome_event[outcome], strategy = strategy_labels[strategy])

ve_events <- c(
  "hospitalization (narrow)",
  "hospitalization (broad)",
  "gp visit"
)

ve_keys <- events_draws$keys |>
  mutate(vaccinated = vaccine_status == "vaccinated_flu_covid")

ve_cell <- c("disease", "event", "age", "risk_group")

base_keep <- ve_keys$event %in% ve_events & ve_keys$strategy == "no_vaccine"
baseline_rate_cell <- psa_reduce(
  draws$filter_keys(events_draws, base_keep),
  by = ve_cell
) |>
  left_join(
    ve_keys[base_keep, ] |>
      group_by(across(all_of(ve_cell))) |>
      summarise(b_pop = sum(population), .groups = "drop"),
    by = ve_cell
  ) |>
  mutate(b_rate = value / b_pop) |>
  select(all_of(c(ve_cell, "iter", "b_rate")))

int_keep <- ve_keys$event %in%
  ve_events &
  ve_keys$strategy != "no_vaccine" &
  ve_keys$vaccinated
abs_ve_iter <- psa_reduce(
  draws$filter_keys(events_draws, int_keep),
  by = c("strategy", ve_cell)
) |>
  rename(v_events = value) |>
  left_join(
    ve_keys[int_keep, ] |>
      group_by(across(all_of(c("strategy", ve_cell)))) |>
      summarise(v_pop = sum(population), .groups = "drop"),
    by = c("strategy", ve_cell)
  ) |>
  left_join(baseline_rate_cell, by = c(ve_cell, "iter")) |>
  group_by(strategy, disease, event, iter) |>
  summarise(
    v_events = sum(v_events),
    expected = sum(v_pop * b_rate),
    .groups = "drop"
  ) |>
  mutate(ve = if_else(expected > 0, 1 - v_events / expected, NA_real_))

ve_summary <- function(df, value) {
  df |>
    group_by(strategy, disease, event) |>
    summarise(
      mean = mean({{ value }}, na.rm = TRUE),
      low = quantile({{ value }}, 0.025, na.rm = TRUE),
      high = quantile({{ value }}, 0.975, na.rm = TRUE),
      .groups = "drop"
    )
}

absolute_ve <- abs_ve_iter |>
  ve_summary(ve) |>
  mutate(strategy = strategy_labels[as.character(strategy)])

relative_ve <- abs_ve_iter |>
  mutate(strategy = as.character(strategy)) |>
  select(strategy, disease, event, iter, ve) |>
  tidyr::pivot_wider(names_from = strategy, values_from = ve) |>
  tidyr::pivot_longer(
    c(combi_flu, combi_covid),
    names_to = "strategy",
    values_to = "ve_combi"
  ) |>
  mutate(
    rve = if_else(current < 1, 1 - (1 - ve_combi) / (1 - current), NA_real_)
  ) |>
  ve_summary(rve) |>
  mutate(strategy = strategy_labels[strategy])

ve_event_levels <- c(
  "hospitalization (narrow)",
  "hospitalization (broad)",
  "gp visit"
)
ve_event_labels <- c(
  "Hospitalizations (narrow)",
  "Hospitalizations (broad)",
  "GP visits"
)

ve_table <- function(
  calc,
  input,
  disease_sel,
  input_kind,
  calc_label,
  subtitle,
  note,
  show_input = TRUE
) {
  dat <- calc |>
    filter(disease == disease_sel, event %in% ve_event_levels)

  if (show_input) {
    dat <- dat |>
      left_join(
        filter(input, disease == disease_sel),
        by = c("strategy", "disease", "event")
      )
  }

  dat <- dat |>
    mutate(event = factor(event, ve_event_levels, ve_event_labels)) |>
    arrange(strategy, event)

  body_cols <- if (show_input) {
    c(
      "strategy",
      "event",
      "input_mean",
      "input_low",
      "input_high",
      "mean",
      "low",
      "high"
    )
  } else {
    c("strategy", "event", "mean", "low", "high")
  }

  g <- dat |>
    select(all_of(body_cols)) |>
    gt(groupname_col = "strategy", rowname_col = "event") |>
    fmt_percent(
      columns = any_of(c(
        "input_mean",
        "input_low",
        "input_high",
        "mean",
        "low",
        "high"
      )),
      decimals = 1
    )

  if (show_input) {
    g <- g |>
      cols_merge(
        c(input_mean, input_low, input_high),
        pattern = "{1} ({2} to {3})"
      ) |>
      cols_label(input_mean = paste0("Input ", input_kind, " (95% CrI)"))
  }

  g |>
    cols_merge(c(mean, low, high), pattern = "{1} ({2} to {3})") |>
    cols_label(mean = calc_label) |>
    tab_header(
      title = "Vaccine effectiveness validation",
      subtitle = subtitle
    ) |>
    tab_source_note(note) |>
    default_tablestyle()
}

abs_note <- "Rows: narrow (hosp_narrow) and broad (hosp_broad) hospitalisation and GP visits (out_lower). Calculated VE: indirectly standardised - observed events in vaccinated individuals vs events expected at the no-vaccine rate within the same age/risk cells. COVID counts COVID-vaccinated individuals only. Input VE across PSA iterations."
rel_note <- "Rows: narrow (hosp_narrow) and broad (hosp_broad) hospitalisation and GP visits (out_lower). Calculated rVE = 1 - (1 - VE_combi)/(1 - VE_current) from the standardised absolute VEs; positive = combi more effective than current."

appendix_tableA13_ve_abs_flu <- ve_table(
  absolute_ve,
  input_abs,
  "Influenza",
  "VE",
  "Calculated VE (95% CrI)",
  "Absolute VE vs no vaccination | influenza",
  abs_note
)
save_table(appendix_tableA13_ve_abs_flu, "appendix_tableA13_ve_abs_flu")

appendix_tableA14_ve_abs_covid <- ve_table(
  absolute_ve,
  input_abs,
  "COVID-19",
  "VE",
  "Calculated VE (95% CrI)",
  "Absolute VE vs no vaccination | COVID-19",
  abs_note
)
save_table(appendix_tableA14_ve_abs_covid, "appendix_tableA14_ve_abs_covid")

appendix_tableA15_ve_rel_flu <- ve_table(
  relative_ve,
  input = NULL,
  "Influenza",
  "rVE",
  "Calculated rVE (95% CrI)",
  "Relative VE vs current strategy | influenza",
  rel_note,
  show_input = FALSE
)
save_table(appendix_tableA15_ve_rel_flu, "appendix_tableA15_ve_rel_flu")

appendix_tableA16_ve_rel_covid <- ve_table(
  relative_ve,
  input = NULL,
  "COVID-19",
  "rVE",
  "Calculated rVE (95% CrI)",
  "Relative VE vs current strategy | COVID-19",
  rel_note,
  show_input = FALSE
)
save_table(appendix_tableA16_ve_rel_covid, "appendix_tableA16_ve_rel_covid")

val_strategy_map <- tibble::tribble(
  ~disease    , ~role          , ~strategy     ,
  "Influenza" , "comparator"   , "current"     ,
  "Influenza" , "intervention" , "combi_flu"   ,
  "COVID-19"  , "comparator"   , "current"     ,
  "COVID-19"  , "intervention" , "combi_covid"
)

val_events_draws <- events_draws |>
  draws$mutate_keys(
    strategy = as.character(strategy),
    outcome = case_when(
      event == "total cases" ~ "Cases",
      event == "gp visit" ~ "GP visits",
      disease == "Influenza" &
        event == "hospitalization (total)" ~ "Hospitalizations",
      disease == "COVID-19" &
        event == "hospitalization (narrow)" ~ "Hospitalizations",
      event == "mortality (total)" ~ "Mortality",
      .default = NA_character_
    )
  )
val_events_draws <- draws$filter_keys(
  val_events_draws,
  !is.na(val_events_draws$keys$outcome) &
    !is.na(match(
      paste(val_events_draws$keys$disease, val_events_draws$keys$strategy),
      paste(val_strategy_map$disease, val_strategy_map$strategy)
    ))
)
val_events_iter <- val_events_draws |>
  draws$join_keys(val_strategy_map, by = c("disease", "strategy")) |>
  psa_reduce(by = c("disease", "outcome", "role"))

val_abs <- val_events_iter |>
  group_by(disease, outcome, role) |>
  summarise(
    mean = mean(value),
    low = quantile(value, .025),
    high = quantile(value, .975),
    .groups = "drop"
  ) |>
  tidyr::pivot_wider(
    names_from = role,
    values_from = c(mean, low, high)
  )

val_averted <- val_events_iter |>
  tidyr::pivot_wider(names_from = role, values_from = value) |>
  mutate(averted = comparator - intervention) |>
  group_by(disease, outcome) |>
  summarise(
    av_mean = mean(averted),
    av_low = quantile(averted, .025),
    av_high = quantile(averted, .975),
    .groups = "drop"
  )

val_published <- tibble::tribble(
  ~disease    , ~outcome           , ~pub_comparator , ~pub_intervention , ~pub_averted ,
  "Influenza" , "Cases"            ,          244696 ,            219110 ,        25586 ,
  "Influenza" , "GP visits"        ,           65833 ,             58650 ,         7183 ,
  "Influenza" , "Hospitalizations" ,          152876 ,            146591 ,         6284 ,
  "Influenza" , "Mortality"        ,            6132 ,              5863 ,          269 ,
  "COVID-19"  , "Cases"            ,          407637 ,            391139 ,        16499 ,
  "COVID-19"  , "GP visits"        , NA              , NA                , NA           ,
  "COVID-19"  , "Hospitalizations" ,           20134 ,             18455 ,         1679 ,
  "COVID-19"  , "Mortality"        ,            4515 ,              4137 ,          378
)

val_comparison <- val_abs |>
  left_join(val_averted, by = c("disease", "outcome")) |>
  left_join(val_published, by = c("disease", "outcome")) |>
  mutate(
    outcome = factor(
      outcome,
      levels = c("Cases", "GP visits", "Hospitalizations", "Mortality")
    ),
    disease = factor(
      disease,
      levels = c("Influenza", "COVID-19"),
      labels = c("Influenza*", "COVID-19")
    )
  ) |>
  arrange(disease, outcome)

appendix_tableA17_model_vs_published <- val_comparison |>
  gt(groupname_col = "disease", rowname_col = "outcome") |>
  fmt_number(columns = where(is.numeric), decimals = 0) |>
  cols_merge(
    columns = c(mean_comparator, low_comparator, high_comparator),
    pattern = "{1} ({2} to {3})"
  ) |>
  cols_merge(
    columns = c(mean_intervention, low_intervention, high_intervention),
    pattern = "{1} ({2} to {3})"
  ) |>
  cols_merge(
    columns = c(av_mean, av_low, av_high),
    pattern = "{1} ({2} to {3})"
  ) |>
  sub_missing(everything(), missing_text = "-") |>
  cols_move_to_start(
    columns = c(
      mean_comparator,
      mean_intervention,
      av_mean,
      pub_comparator,
      pub_intervention,
      pub_averted
    )
  ) |>
  cols_label(
    mean_comparator = "Current",
    mean_intervention = "Combination",
    av_mean = "Averted",
    pub_comparator = "Comparator",
    pub_intervention = "Intervention",
    pub_averted = "Averted"
  ) |>
  tab_spanner(
    label = "Model (this analysis)",
    columns = c(mean_comparator, mean_intervention, av_mean)
  ) |>
  tab_spanner(
    label = "Published",
    columns = c(pub_comparator, pub_intervention, pub_averted)
  ) |>
  tab_header(
    title = "Model vs published Dutch analyses",
    subtitle = "Annual events; model PSA mean (95% CrI) vs published point estimates"
  ) |>
  tab_source_note(
    "Model results cover the full cohort (ages 50-98); the published studies are restricted to ages >=60 (the COVID-19 analysis additionally includes high-risk adults 18-59), so absolute event counts are not on the same population and the comparison is indicative of magnitude only. Influenza: HD-IIV vs SD-IIV, van der Pol et al., Vaccine: X 2026;31:100857 (cardiorespiratory hospitalisation; intervention = combi replacing flu). COVID-19: mRNA-1283 vs BNT162b2, van der Pol et al., Vaccines 2026;14:364 (COVID-specific hospitalisation; intervention = combi replacing COVID); the model's current COVID vaccine is taken as comparable to BNT162b2. Cases = symptomatic cases (model: non-medically attended + GP-attended). COVID GP visits not reported in the source paper. * Note that cardiorespiratory outcomes are allocated to the influenza category."
  ) |>
  default_tablestyle()

save_table(
  appendix_tableA17_model_vs_published,
  "appendix_tableA17_model_vs_published"
)

a19_in_map <- tibble::tribble(
  ~disease    , ~event                     , ~param              ,
  "Influenza" , "gp visit"                 , "p_gp_flu"          ,
  "Influenza" , "hospitalization (narrow)" , "p_hosp_inc_narrow" ,
  "Influenza" , "hospitalization (broad)"  , "p_hosp_inc_broad"  ,
  "COVID-19"  , "gp visit"                 , "p_gp_covid"        ,
  "COVID-19"  , "hospitalization (narrow)" , "p_hosp_inc_narrow" ,
  "COVID-19"  , "hospitalization (broad)"  , "p_hosp_inc_broad"
)
a19_events <- c(
  "gp visit",
  "hospitalization (narrow)",
  "hospitalization (broad)"
)

a19_pop_age <- events_draws$keys |>
  filter(strategy == "current") |>
  distinct(disease, age, risk_group, vaccine_status, population) |>
  group_by(disease, age) |>
  summarise(pop = sum(population), .groups = "drop")
a19_pop_ac <- a19_pop_age |>
  left_join(age_cat_lookup, by = "age") |>
  group_by(disease, age_cat) |>
  summarise(pop = sum(pop), .groups = "drop")

broad_season_share <- function(probs) {
  row <- filter(probs, param == "p_hosp_broad_season")
  if (nrow(row) == 0) {
    return(1)
  }
  if (nrow(row) > 1) {
    stop("broad_season_share(): p_hosp_broad_season appears more than once.")
  }
  if (identical(row$distribution, "uniform")) {
    return((row$min + row$max) / (2 * row$denom))
  }
  row$nom / row$denom
}
a19_expand_input <- function(probs, disease_sel) {
  m <- filter(a19_in_map, disease == disease_sel)
  if (!"prob" %in% names(probs)) {
    probs <- mutate(probs, prob = nom / denom)
  }
  probs |>
    filter(param %in% m$param) |>
    left_join(m, by = "param") |>
    rowwise() |>
    mutate(age = list(age_start:age_end)) |>
    tidyr::unnest(age) |>
    ungroup() |>
    filter(age >= 50, age <= 98) |>
    transmute(disease = disease_sel, event, age, rate = prob) |>
    mutate(
      rate = if_else(
        event == "hospitalization (broad)",
        rate * broad_season_share(probs),
        rate
      )
    )
}
a19_input <- bind_rows(
  a19_expand_input(flu_dat$probs, "Influenza"),
  a19_expand_input(covid_dat$probs, "COVID-19")
) |>
  left_join(a19_pop_age, by = c("disease", "age")) |>
  left_join(age_cat_lookup, by = "age") |>
  group_by(disease, event, age_cat) |>
  summarise(input_per100k = sum(rate * pop) / sum(pop) * 1e5, .groups = "drop")

a19_output <- psa_reduce(
  events_draws,
  by = c("disease", "event", "age_cat"),
  filter_expr = ~ strategy == "current" & event %in% a19_events
) |>
  rename(v = value) |>
  group_by(disease, event, age_cat) |>
  summarise(cases = mean(v), .groups = "drop") |>
  left_join(a19_pop_ac, by = c("disease", "age_cat")) |>
  mutate(output_per100k = cases / pop * 1e5)

a19_event_labels <- c(
  "gp visit" = "GP visits",
  "hospitalization (narrow)" = "Hospitalization (narrow)",
  "hospitalization (broad)" = "Hospitalization (broad)"
)
a19_data <- a19_input |>
  inner_join(
    select(a19_output, disease, event, age_cat, output_per100k),
    by = c("disease", "event", "age_cat")
  ) |>
  filter(input_per100k > 0) |>
  mutate(
    deviation_pct = (output_per100k - input_per100k) / input_per100k * 100,
    outcome = factor(
      a19_event_labels[event],
      levels = unname(a19_event_labels)
    ),
    disease = factor(disease, levels = c("Influenza", "COVID-19"))
  ) |>
  arrange(disease, outcome, age_cat) |>
  select(
    disease,
    outcome,
    age_cat,
    input_per100k,
    output_per100k,
    deviation_pct
  )

appendix_tableA20_cases_per_100k <- a19_data |>
  gt(groupname_col = "disease") |>
  fmt_number(columns = c(input_per100k, output_per100k), decimals = 1) |>
  fmt_number(columns = deviation_pct, decimals = 2) |>
  cols_label(
    outcome = "Outcome",
    age_cat = "Age group",
    input_per100k = "Input (/100,000)",
    output_per100k = "Output (/100,000)",
    deviation_pct = "Deviation (%)"
  ) |>
  tab_header(
    title = "Cases per 100,000: input incidence vs modelled output",
    subtitle = "Current-practice arm (vaccinated and unvaccinated); annual"
  ) |>
  tab_source_note(paste(
    "Input = source incidence applied as the unvaccinated baseline",
    "(GP visits: p_gp_flu / p_gp_covid; hospitalizations: p_hosp_inc_narrow / p_hosp_inc_broad),",
    "population-weighted to age categories. Output = modelled current-practice cases per 100,000",
    "(PSA posterior mean), comprising both vaccinated and unvaccinated individuals.",
    "Because the input is the unvaccinated baseline, the deviation reflects the net effect of the",
    "current vaccination programme (an expected reduction), not a reconstruction error;",
    "cells with |deviation| > 1% are shaded. COVID-19 has no broad hospitalization case",
    "definition, so only the narrow definition is shown."
  )) |>
  flag_dev(a19_data) |>
  default_tablestyle()
appendix_tableA20_cases_per_100k
save_table(appendix_tableA20_cases_per_100k, "appendix_tableA20_cases_per_100k")

a20_link <- list(
  "hospitalization, general ward" = "hospitalization (non-ICU)",
  "hospitalization, including ICU" = "hospitalization (ICU)",
  "gp visit" = "gp visit",
  "medication following gp visit" = "gp visit",
  "transport costs gp visit" = "gp visit",
  "emergency department visit" = "emergency department visit (patient not hospitalized)",
  "non-medicaly attended costs" = "non-medically attended cases",
  "patient transport to hospital by car" = c(
    "emergency department visit (patient not hospitalized)",
    "hospitalization (non-ICU)",
    "hospitalization (ICU)"
  ),
  "adverse event, grade 3" = c(
    "adverse event, grade 3 (local)",
    "adverse event, grade 3 (systemic)",
    "adverse event, grade 4 (local)",
    "adverse event, grade 4 (systemic)"
  )
)
a20_banded <- c(
  "hospitalization, general ward",
  "hospitalization, including ICU"
)

a20_ev_tot <- local({
  d <- draws$sum_by(events_draws, by = c("disease", "age", "event"))
  tibble::tibble(d$keys, n = rowSums(d$values))
})
a20_cost_tot <- local({
  d <- draws$sum_by(
    draws$filter_keys(costs_draws, costs_draws$keys$item %in% names(a20_link)),
    by = c("disease", "age", "item")
  )
  tibble::tibble(d$keys, cost = rowSums(d$values))
})
a20_denom <- purrr::imap_dfr(a20_link, function(evs, it) {
  a20_ev_tot |>
    filter(event %in% evs) |>
    group_by(disease, age) |>
    summarise(denom = sum(n), .groups = "drop") |>
    mutate(item = it)
})

a20_input_price <- function(costs_tbl, disease_sel) {
  costs_tbl |>
    filter(cost_item %in% names(a20_link)) |>
    rowwise() |>
    mutate(age = list(start_age:end_age)) |>
    tidyr::unnest(age) |>
    ungroup() |>
    filter(age >= 50, age <= 98) |>
    transmute(disease = disease_sel, age, item = cost_item, input_price = mean)
}
a20_ce <- a20_cost_tot |>
  inner_join(a20_denom, by = c("disease", "age", "item")) |>
  inner_join(
    bind_rows(
      a20_input_price(flu_dat$costs, "Influenza"),
      a20_input_price(covid_dat$costs, "COVID-19")
    ),
    by = c("disease", "age", "item")
  )

a20_banded_out <- a20_ce |>
  filter(item %in% a20_banded) |>
  left_join(age_cat_lookup, by = "age") |>
  group_by(disease, item, age_cat) |>
  summarise(
    eff_price = sum(cost) / sum(denom),
    input_price = sum(input_price * denom) / sum(denom),
    .groups = "drop"
  )
a20_other_out <- a20_ce |>
  filter(!item %in% a20_banded) |>
  group_by(disease, item) |>
  summarise(
    eff_price = sum(cost) / sum(denom),
    input_price = sum(input_price * denom) / sum(denom),
    .groups = "drop"
  ) |>
  mutate(age_cat = "All ages")

a20_item_labels <- c(
  "hospitalization, general ward" = "Hospitalization, general ward",
  "hospitalization, including ICU" = "Hospitalization, including ICU",
  "gp visit" = "GP visit",
  "medication following gp visit" = "Medication following GP visit",
  "transport costs gp visit" = "Transport costs, GP visit",
  "emergency department visit" = "Emergency department visit",
  "non-medicaly attended costs" = "Non-medically attended costs",
  "patient transport to hospital by car" = "Patient transport to hospital",
  "adverse event, grade 3" = "Adverse event, grade 3"
)
a20_data <- bind_rows(a20_banded_out, a20_other_out) |>
  mutate(
    deviation_pct = (eff_price - input_price) / input_price * 100,
    item_label = factor(
      a20_item_labels[item],
      levels = unname(a20_item_labels)
    ),
    disease = factor(disease, levels = c("Influenza", "COVID-19"))
  ) |>
  arrange(disease, item_label, age_cat) |>
  select(disease, item_label, age_cat, input_price, eff_price, deviation_pct)

appendix_tableA21_cost_prices <- a20_data |>
  gt(groupname_col = "disease") |>
  fmt_currency(
    columns = c(input_price, eff_price),
    currency = "EUR",
    decimals = 2
  ) |>
  fmt_number(columns = deviation_pct, decimals = 2) |>
  cols_label(
    item_label = "Cost item",
    age_cat = "Age group",
    input_price = "Input price",
    eff_price = "Effective applied price",
    deviation_pct = "Deviation (%)"
  ) |>
  tab_header(
    title = "Cost-item prices: input vs effective applied",
    subtitle = paste0(
      "Effective price = total modelled cost / linked events (EUR ",
      settings$currency_year,
      ")"
    )
  ) |>
  tab_source_note(paste(
    "Input price = specified unit cost (CPI-reindexed to the analysis year), event-weighted",
    "to age categories for the age-banded hospitalization items. Effective applied price =",
    "total modelled cost divided by the number of linked events, which recovers the",
    "event-weighted unit price actually applied. Cells with |deviation| > 1% are shaded;",
    "for gamma-distributed inputs these reflect finite-sample Monte-Carlo error in the PSA",
    "draws rather than a pipeline error, whereas fixed ('none') inputs match exactly.",
    "Vaccine acquisition and administration costs are excluded (the combination vaccine is a",
    "single injection counted under both disease arms, so a per-disease per-dose price is not",
    "well defined); productivity (per-hour) and indirect medical costs are also excluded as",
    "they are not event-count linked."
  )) |>
  flag_dev(a20_data) |>
  default_tablestyle()
appendix_tableA21_cost_prices
save_table(appendix_tableA21_cost_prices, "appendix_tableA21_cost_prices")

a21_deaths <- psa_reduce(
  events_draws,
  by = c("disease", "age"),
  filter_expr = ~ event == "mortality (hospital)"
) |>
  rename(n = value) |>
  group_by(disease, age) |>
  summarise(deaths = mean(n), .groups = "drop")
a21_ly <- psa_reduce(
  health_draws,
  by = c("disease", "age"),
  filter_expr = ~ category == "le" &
    discounted == (settings$discount_rate$health > 0) &
    item == "mortality (hospital)"
) |>
  rename(v = value) |>
  group_by(disease, age) |>
  summarise(ly = mean(v), .groups = "drop")
a21_le_input <- bind_rows(
  transmute(flu_dat$le, disease = "Influenza", age, input_le = disc_le),
  transmute(covid_dat$le, disease = "COVID-19", age, input_le = disc_le)
)
a21_data <- a21_ly |>
  inner_join(a21_deaths, by = c("disease", "age")) |>
  filter(deaths > 0) |>
  left_join(a21_le_input, by = c("disease", "age")) |>
  left_join(age_cat_lookup, by = "age") |>
  group_by(disease, age_cat) |>
  summarise(
    input_le = sum(input_le * deaths) / sum(deaths),
    output_le = sum(ly) / sum(deaths),
    .groups = "drop"
  ) |>
  mutate(
    deviation_pct = (output_le - input_le) / input_le * 100,
    disease = factor(disease, levels = c("Influenza", "COVID-19"))
  ) |>
  arrange(disease, age_cat) |>
  select(disease, age_cat, input_le, output_le, deviation_pct)

appendix_tableA22_life_years <- a21_data |>
  gt(groupname_col = "disease") |>
  fmt_number(columns = c(input_le, output_le), decimals = 2) |>
  fmt_number(columns = deviation_pct, decimals = 2) |>
  cols_label(
    age_cat = "Age group",
    input_le = "Input LE (life table)",
    output_le = "Output LE (modelled)",
    deviation_pct = "Deviation (%)"
  ) |>
  tab_header(
    title = "Life-years lost per death: life table vs modelled",
    subtitle = "Hospital deaths; discounted remaining life expectancy at age of death"
  ) |>
  tab_source_note(paste(
    "Input = discounted remaining life expectancy (disc_le) from the life table, death-weighted",
    "to age categories. Output = modelled discounted life-years lost per hospital death (PSA",
    "posterior mean). The two should coincide, so cells with |deviation| > 1% are shaded as a",
    "fault. Nursing-home deaths use a separate nursing-home life expectancy and are excluded",
    "from this life-table check."
  )) |>
  flag_dev(a21_data) |>
  default_tablestyle()
appendix_tableA22_life_years
save_table(appendix_tableA22_life_years, "appendix_tableA22_life_years")

a22_link <- c(
  "hospitalization (surviving patients)",
  "gp visit",
  "emergency department visit (patient not hospitalized)",
  "non-medically attended cases"
)
a22_qaly <- psa_reduce(
  health_draws,
  by = c("disease", "item"),
  filter_expr = ~ category == "qaly" &
    discounted == FALSE &
    item %in% a22_link
) |>
  rename(q = value) |>
  group_by(disease, item) |>
  summarise(qaly = mean(q), .groups = "drop")
a22_events <- psa_reduce(
  events_draws,
  by = c("disease", "event"),
  filter_expr = ~ event %in% a22_link
) |>
  rename(n = value) |>
  group_by(disease, event) |>
  summarise(events = mean(n), .groups = "drop")

a22_input <- function(oc) {
  g <- function(cat, it) filter(oc, category == cat, item == it) |> pull(mean)
  gp_loss <- (g("duration", "gp-attended care")[1] *
    g("decrement", "utility decrement (average)")[1]) /
    365
  nma_loss <- (g("duration", "non-gp attended care")[1] *
    g("decrement", "utility decrement (mild)")[1]) /
    365
  tibble::tibble(
    item = a22_link,
    input = c(
      g("qaly_loss", "QALY loss following hospitalization")[1],
      gp_loss,
      gp_loss,
      nma_loss
    )
  )
}
a22_input_tbl <- bind_rows(
  mutate(a22_input(flu_dat$outcomes), disease = "Influenza"),
  mutate(a22_input(covid_dat$outcomes), disease = "COVID-19")
)
a22_labels <- c(
  "hospitalization (surviving patients)" = "Hospitalization (surviving)",
  "gp visit" = "GP visit",
  "emergency department visit (patient not hospitalized)" = "ED visit (not hospitalized)",
  "non-medically attended cases" = "Non-medically attended case"
)
a22_data <- a22_qaly |>
  inner_join(a22_events, by = c("disease", "item" = "event")) |>
  inner_join(a22_input_tbl, by = c("disease", "item")) |>
  mutate(
    eff = qaly / events,
    deviation_pct = (eff - input) / input * 100,
    item_label = factor(a22_labels[item], levels = unname(a22_labels)),
    disease = factor(disease, levels = c("Influenza", "COVID-19"))
  ) |>
  arrange(disease, item_label) |>
  select(disease, item_label, input, eff, deviation_pct)

appendix_tableA23_qaly_loss <- a22_data |>
  gt(groupname_col = "disease") |>
  fmt_number(columns = c(input, eff), decimals = 5) |>
  fmt_number(columns = deviation_pct, decimals = 2) |>
  cols_label(
    item_label = "Event",
    input = "Input QALY loss",
    eff = "Effective applied QALY loss",
    deviation_pct = "Deviation (%)"
  ) |>
  tab_header(
    title = "QALY loss per event: input decrement vs modelled",
    subtitle = "Morbidity QALY loss per event (undiscounted)"
  ) |>
  tab_source_note(paste(
    "Input = specified per-event utility loss (hospitalization: QALY loss following",
    "hospitalization; GP/ED and NMA: duration x utility decrement / 365). Effective applied =",
    "total modelled QALY loss divided by the number of linked events, which recovers the",
    "per-event utility loss actually applied. Cells with |deviation| > 1% are shaded; the small",
    "deviations reflect Monte-Carlo error in the sampled utility inputs. Mortality QALYs (QALE)",
    "derive from the validated life expectancy (Table A22) multiplied by the EQ-5D age-specific",
    "utility norm and are not a directly-specified per-event input; adverse-event QALY loss is",
    "immaterial and excluded."
  )) |>
  flag_dev(a22_data) |>
  default_tablestyle()
appendix_tableA23_qaly_loss
save_table(appendix_tableA23_qaly_loss, "appendix_tableA23_qaly_loss")

if (!"prob_ce" %in% names(ejp_table)) {
  stop(
    "ejp_table from run ",
    run_date,
    " has no prob_ce column (it was saved before the ",
    "95% part of Appendix Table A25 was added). Re-run combi_manuscript_run.R."
  )
}
wtp_levels_ejp <- levels(ejp_table$wtp_label)
ejp_col <- function(strat, wtp, name) {
  out <- ejp_table |>
    filter(strategy == strat, wtp_label == wtp) |>
    select(prob_ce, price_covid, ejp_price_combi)
  names(out)[3] <- name
  out
}
ejp_wide <- purrr::reduce(
  list(
    ejp_col(strategy_labels[["combi_flu"]], wtp_levels_ejp[1], "s1_wtp1"),
    ejp_col(strategy_labels[["combi_covid"]], wtp_levels_ejp[1], "s2_wtp1"),
    ejp_col(strategy_labels[["combi_flu"]], wtp_levels_ejp[2], "s1_wtp2"),
    ejp_col(strategy_labels[["combi_covid"]], wtp_levels_ejp[2], "s2_wtp2")
  ),
  dplyr::left_join,
  by = c("prob_ce", "price_covid")
) |>
  arrange(prob_ce, price_covid) |>
  mutate(
    prob_group = paste0(
      scales::percent(prob_ce),
      " probability of being cost-effective"
    )
  ) |>
  select(-prob_ce)

appendix_tableA25_ejp <- ejp_wide |>
  gt(groupname_col = "prob_group", rowname_col = "price_covid") |>
  fmt_currency(
    columns = c(s1_wtp1, s2_wtp1, s1_wtp2, s2_wtp2),
    currency = "EUR",
    decimals = 2
  ) |>
  cols_label(
    s1_wtp1 = strategy_labels[["combi_flu"]],
    s2_wtp1 = strategy_labels[["combi_covid"]],
    s1_wtp2 = strategy_labels[["combi_flu"]],
    s2_wtp2 = strategy_labels[["combi_covid"]]
  ) |>
  tab_spanner(
    label = html(wtp_levels_ejp[1]),
    columns = c(s1_wtp1, s2_wtp1)
  ) |>
  tab_spanner(
    label = html(wtp_levels_ejp[2]),
    columns = c(s1_wtp2, s2_wtp2)
  ) |>
  tab_stubhead(label = "Price of current COVID-19 vaccine (€)") |>
  tab_source_note(paste0(
    "Equivalent (justifiable) price of mRNA-1083: the combination-vaccine price at which the ",
    "modelled strategy has a 50% (upper block) or 95% (lower block) probability of being ",
    "cost-effective versus current practice (the P = 0.5 and P = 0.95 frontiers in Figure 2), ",
    "for each COVID-comparator (bnt162b2) price on the rows. ",
    strat1_note,
    " ",
    strategy_labels[["combi_covid"]],
    " = combination vaccine for the current COVID target (60+ and high-risk 50+, GGD)."
  )) |>
  default_tablestyle()
appendix_tableA25_ejp
save_table(appendix_tableA25_ejp, "appendix_tableA25_ejp_by_covid_price")
