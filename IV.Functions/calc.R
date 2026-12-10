box::use(dplyr[...])
box::use(purrr[...])

require_event_labels <- function(events, needed, where) {
  absent <- unique(needed[!(needed %in% events$event)])
  if (length(absent) > 0L) {
    stop(
      "calc$",
      where,
      "(): event label(s) absent from the events table: ",
      paste0("'", absent, "'", collapse = ", "),
      ". Event labels link events to costs and QALY losses, so a mismatch sets that cost or ",
      "QALY loss to zero without an error. The events table and the spec must come from the ",
      "same <module>$spec(); check that calc$events() was called with this spec."
    )
  }
  invisible(NULL)
}

require_outcome_items <- function(outcomes, needed, category, where) {
  present <- outcomes$item[outcomes$category == category]
  absent <- unique(needed[!(needed %in% present)])
  if (length(absent) > 0L) {
    stop(
      "calc$",
      where,
      "(): no row in the prepped outcomes data for item(s) ",
      paste0("'", absent, "'", collapse = ", "),
      " in category '",
      category,
      "'. A missing item gives no error on lookup; R returns an empty value ",
      "and the component drops out of the results. ",
      "Check the II.Data/<disease>/outcomes/*.csv used for this run: not every file in that ",
      "directory has every row."
    )
  }
  invisible(NULL)
}

#' Calc results
#'
#' @param current_month current month (NA for annual time steps)
#' @param current_year current year of the simulation
#' @param age age of the age group
#' @param risk_group risk group of the age group
#' @param vaccinate share of the age group vaccinated this step, from 0 to 1; TRUE/FALSE mean
#'   1/0 (see [events()])
#' @param tree output of run_tree()
#' @param tree_ae output of run_tree_adverse_events() (or NA when not vaccinating)
#' @param costs prepped costs data for this age
#' @param pop_size size of the age group
#' @param probs prepped probabilities for this age
#' @param disease_dat disease-level data (e.g. indirect medical costs)
#' @param disease_prep prepped per-age data (outcomes, productivity, le, le_nursing)
#' @param probabilistic TRUE/FALSE for probabilistic
#' @param iter number of iterations, only used if probabilistic == TRUE
#' @param settings settings list (uses start_year, start_month, indirect_medical)
#' @param spec disease spec from dectree_contract$new_spec(), i.e. <module>$spec(). It is
#'   passed on to events(), duration(), costs() and health()
#' @return a named list with elements events, costs, health, mortality_hosp,
#'   mortality_nursing and indirect_medical
#' @export
results <- function(
  current_month,
  current_year,
  age,
  risk_group,
  vaccinate,
  tree,
  tree_ae,
  costs,
  pop_size,
  probs,
  disease_dat,
  disease_prep,
  probabilistic,
  iter,
  settings,
  spec
) {
  events <- events(tree, tree_ae, pop_size, vaccinate, spec)
  duration <- duration(events, disease_prep$outcomes[[1]], spec)
  costs_out <- costs(
    events,
    costs,
    disease_prep$productivity[[1]],
    duration,
    spec
  )

  selected_year <- case_when(
    is.na(current_month) ~ current_year - settings$start_year,
    current_month >= settings$start_month ~
      current_year - settings$start_year + 1,
    current_month < settings$start_month ~ current_year - settings$start_year,
  )

  mortality_out_hosp <- mort(
    events,
    filter(disease_prep$le[[1]], year == selected_year),
    selected_event = "mortality (hospital)"
  )

  mortality_out_nursing <- mort(
    events,
    filter(disease_prep$le_nursing[[1]], year == selected_year),
    selected_event = "mortality (nursing homes)"
  )

  if (settings$indirect_medical == "exclude") {
    indirect_medical_out <- list(type = "excluded")
  } else if (settings$indirect_medical == "additive") {
    indirect_medical_out <- list(type = "excluded")
    warning("Additive indirect medical costs not yet implemented")
  } else if (settings$indirect_medical == "negative") {
    sel_age <- age
    indirect_med_costs_value <- disease_dat$indirect_medical |>
      filter(age == sel_age) |>
      pull(indirect_medical_costs)

    indirect_med_costs_discounted <- disease_dat$indirect_medical |>
      filter(age == sel_age) |>
      pull(discounted)

    mort_num <- unlist(mortality_out_hosp$number)

    nursing_value <- disease_dat$indirect_medical |>
      filter(age == sel_age) |>
      pull(indirect_medical_costs_nursing)
    if (length(nursing_value) != 1L) {
      stop(
        "calc$results(): `indirect_medical` has no ",
        "`indirect_medical_costs_nursing` value at age ",
        sel_age,
        ". Without it, nursing-home deaths get no future-cost offset. Run paid$prep_paid() again."
      )
    }
    mort_num_nursing <- unlist(mortality_out_nursing$number)

    indirect_medical_out <- list(
      type = "negative",
      indirect_med_costs = indirect_med_costs_value *
        -1 *
        mort_num +
        nursing_value * -1 * mort_num_nursing,
      discounted = indirect_med_costs_discounted
    )
  }

  raw_out <- list(
    events = events,
    costs = costs_out,
    health = health(events, disease_prep$outcomes[[1]], spec),
    mortality_hosp = mortality_out_hosp,
    mortality_nursing = mortality_out_nursing,
    indirect_medical = indirect_medical_out
  )

  return(raw_out)
}

#' Adverse-event counts from per-vaccine probabilities
#'
#' @param n number of individuals in the age group
#' @param ae_probs named list of per-vaccine adverse-event probabilities; names must be
#'   `spec$ae$key`
#' @param spec disease spec from dectree_contract$new_spec()
#' @return named list of expected counts (probability times `n`) per vaccinated group, named by `spec$ae$key`
#' @export
ae_counts <- function(n, ae_probs, spec) {
  keys <- spec$ae$key
  stats::setNames(
    lapply(keys, function(k) {
      p <- ae_probs[[k]]
      if (is.null(p)) 0 else p * n
    }),
    keys
  )
}

#' Calculate number of events
#'
#' @param tree output of run_tree()
#' @param ae_tree output of the disease's run_tree_adverse_events(), or NA when the cohort
#'   is not vaccinated. Its elements are looked up by the names in `spec$ae$key`, so the
#'   adverse-event list and the spec must use the same names; otherwise the counts are empty
#'   and no error is raised
#' @param pop_size size of population
#' @param vaccinate the share of `pop_size` vaccinated in this step, from 0 to 1. TRUE/FALSE
#'   are accepted and mean 1/0
#' @param spec disease spec from dectree_contract$new_spec(); supplies the two
#'   disease-specific event labels and the adverse-event rows
#' @return tibble (event, number) with one row per modelled event; `number` is a
#'   list-column with the counts per iteration. Adverse-event rows are zero when ae_tree is
#'   not a list, and the vaccination row equals `pop_size * vaccinate`
#' @export
events <- function(tree, ae_tree, pop_size, vaccinate, spec) {
  events <- tibble(
    event = c(
      spec$labels[["total"]],
      spec$labels[["non_ma"]],
      "gp visit",
      "emergency department visit",
      "emergency department visit (patient not hospitalized)",
      "hospitalization (non-ICU)",
      "hospitalization (ICU)",
      "hospitalization (surviving patients)",
      "hospitalization (total)",
      "mortality (hospital)",
      "mortality (nursing homes)",
      "mortality (total)"
    ),
    number = c(
      list(map2_dbl(tree$nma, tree$gp, sum)),
      list(tree$nma),
      list(tree$gp),
      list(tree$ed),
      list(tree$ed_only),
      list(tree$hosp_nonicu),
      list(tree$hosp_icu),
      list(tree$hosp_surv),
      list(tree$hosp),
      list(tree$hosp_mort),
      list(tree$nursing_mort),
      list(tree$total_mort)
    )
  )

  if (!is.null(tree$hosp_narrow) && !is.null(tree$hosp_broad)) {
    hosp_split <- tibble(
      event = c("hospitalization (narrow)", "hospitalization (broad)"),
      number = c(list(tree$hosp_narrow), list(tree$hosp_broad))
    )
    events <- bind_rows(events, hosp_split)
  }

  if (!is.null(tree$hosp_mort_narrow) && !is.null(tree$hosp_mort_broad)) {
    mort_split <- tibble(
      event = c("mortality (hospital, narrow)", "mortality (hospital, broad)"),
      number = c(list(tree$hosp_mort_narrow), list(tree$hosp_mort_broad))
    )
    events <- bind_rows(events, mort_split)
  }

  ae_spec <- spec$ae
  ae_events <- tibble(
    event = ae_spec$label,
    number = if (is.list(ae_tree)) {
      missing <- setdiff(ae_spec$key, names(ae_tree))
      if (length(missing) > 0L) {
        stop(
          "calc$events(): adverse-event tree is missing ",
          paste(missing, collapse = ", "),
          " required by the '",
          spec$id,
          "' spec. run_tree_adverse_events() and spec$ae$key must use the same names."
        )
      }
      lapply(ae_spec$key, function(k) ae_tree[[k]])
    } else {
      rep(list(0), nrow(ae_spec))
    }
  )

  vac_share <- as.numeric(vaccinate)
  if (length(vac_share) == 1L && !is.na(vac_share) && vac_share > 0) {
    vaccinations <- tibble(
      event = "vaccination",
      number = list(pop_size * vac_share)
    )
  } else {
    vaccinations <- tibble(
      event = "vaccination",
      number = list(0)
    )
  }

  events <- bind_rows(events, ae_events, vaccinations)
  return(events)
}

#' Calculate duration of disease
#'
#' @param events outcomes of events()
#' @param outcomes prepped outcomes data (duration and productivity_factor categories)
#' @param spec disease spec from dectree_contract$new_spec(); supplies the
#'   non-medically-attended label and which adverse-event rows are "severe"
#' @return tibble (event, total_duration, prod_duration) where total_duration is the
#'   number of events times the per-case duration and prod_duration applies the
#'   productivity factor; both are list-columns
#' @export
duration <- function(events, outcomes, spec) {
  require_event_labels(
    events,
    c(spec$labels[["non_ma"]], "gp visit"),
    "duration"
  )

  severe_labels <- spec$ae$label[spec$ae$severe]

  require_outcome_items(
    outcomes,
    c(
      "non-gp attended care",
      "gp-attended care",
      "hospitalization",
      if (length(severe_labels) > 0L) "severe adverse event"
    ),
    "duration",
    "duration"
  )
  require_outcome_items(
    outcomes,
    c("non-gp attended care", "gp-attended care"),
    "productivity_factor",
    "duration"
  )

  dur <- outcomes |> filter(category == "duration")
  dur_lk <- stats::setNames(dur$outc, dur$item)

  productivity <- outcomes |> filter(category == "productivity_factor")
  prod_lk <- stats::setNames(productivity$outc, productivity$item)
  is_severe <- if (length(severe_labels) == 0L) {
    rep(FALSE, nrow(events))
  } else {
    events$event %in% severe_labels
  }

  ret <- events |>
    mutate(
      duration = case_when(
        event == spec$labels[["non_ma"]] ~
          list(dur_lk[["non-gp attended care"]]),
        event == "gp visit" ~ list(dur_lk[["gp-attended care"]]),
        event == "emergency department visit (patient not hospitalized)" ~
          list(dur_lk[["gp-attended care"]]),
        is_severe ~ list(dur_lk[["severe adverse event"]]),
        stringr::str_sub(event, 1, 4) == "hosp" ~
          list(dur_lk[["hospitalization"]]),
        .default = list(0)
      ),
      prod_factor = case_when(
        event == spec$labels[["non_ma"]] ~
          list(prod_lk[["non-gp attended care"]]),
        event == "gp visit" ~ list(prod_lk[["gp-attended care"]]),
        event == "emergency department visit (patient not hospitalized)" ~
          list(prod_lk[["gp-attended care"]]),
        .default = list(1)
      ),
      total_duration = map2(number, duration, ~ .x * .y),
      prod_duration = map2(total_duration, prod_factor, ~ .x * .y)
    ) |>
    select(event, total_duration, prod_duration)

  return(ret)
}

#' The one cost item whose quantity is productive time, not an event count
#'
#' @returns length-1 character vector
#' @export
prod_volume_cost_item <- "productivity per hour (paid jobs)"

#' Attach the linked_* columns that costs() multiplies by event counts
#'
#' @param costs prepped costs tibble, one row per cost item. It must not be grouped,
#'   because new_tibble() drops the grouping
#' @param ae_spec the adverse-event table of a disease spec (`spec()$ae`). It is named
#'   `ae_spec` and not `spec`, because a default `spec = spec()` would refer to itself, and
#'   only the adverse-event table is needed here
#' @return `costs` with the logical `linked_*` columns appended
#' @export
link_costs <- function(costs, ae_spec) {
  cat_ <- costs$cost_category
  item <- costs$cost_item
  n <- length(item)
  no <- logical(n)

  new_cols <- c(
    list(
      linked_total_cases = no,
      linked_nma = cat_ %in% "nma",
      linked_gp_visit = cat_ %in%
        "gp" |
        item %in% "medication following gp visit",
      linked_ed = no,
      linked_ed_nonhosp = cat_ %in%
        "ed" |
        item %in% "patient transport to hospital by car",
      linked_hosp_nonicu = item %in%
        c(
          "hospitalization, general ward",
          "patient transport to hospital by car"
        ),
      linked_hosp_icu = item %in%
        c(
          "hospitalization, including ICU",
          "patient transport to hospital by car"
        ),
      linked_hosp_surv = no,
      linked_hosp_total = no,
      linked_mort_hosp = no,
      linked_mort_nurse = no,
      linked_mort_total = no
    ),
    stats::setNames(
      lapply(ae_spec$cost_item, function(ci) item %in% ci),
      ae_spec$cost_link
    ),
    list(linked_vaccination = cat_ %in% "vaccination")
  )

  tibble::new_tibble(c(as.list(costs), new_cols), nrow = n)
}

#' Calculate costs
#'
#' @param events outcomes of events()
#' @param costs prepped costs data (per cost item, linked to event types)
#' @param productivity productivity input data (mean daily / lifetime productive hours)
#' @param duration outcomes of duration()
#' @param spec disease spec from dectree_contract$new_spec(). It supplies the two
#'   disease-specific event labels (used to find rows in the events table), the adverse-event
#'   `cost_link` columns to multiply by event counts, and, through `severe`, which adverse
#'   event causes lost productive time
#' @return tibble (cost_category, cost_item, perspective_soc, perspective_hc, total) where
#'   `total` is a list-column with the costs per iteration, including productivity losses
#'   from illness and death
#' @export
costs <- function(events, costs, productivity, duration, spec) {
  require_event_labels(
    events,
    c(
      spec$labels[["total"]],
      spec$labels[["non_ma"]],
      "gp visit",
      "emergency department visit (patient not hospitalized)",
      "hospitalization (non-ICU)",
      "hospitalization (ICU)",
      "mortality (hospital)",
      "vaccination",
      spec$ae$label
    ),
    "costs"
  )

  mean_daily_prod_loss <- productivity |>
    pull(mean_daily_prod_hours)

  mean_death_prod_loss <- productivity |>
    pull(mean_lifetime_prod_hours)

  prod_morbidity <- duration |>
    filter(
      event %in%
        c(
          spec$labels[["non_ma"]],
          "gp visit",
          "emergency department visit (patient not hospitalized)",
          "hospitalization (non-ICU)",
          "hospitalization (ICU)",
          spec$ae$label[spec$ae$severe]
        )
    ) |>
    mutate(
      productivity_hours = map(prod_duration, ~ .x * mean_daily_prod_loss)
    ) |>
    pull(productivity_hours)

  prod_morb <- Reduce(`+`, prod_morbidity)

  prod_mortality <- events |>
    filter(event == "mortality (hospital)") |>
    mutate(productivity_hours = map(number, ~ .x * mean_death_prod_loss)) |>
    pull(productivity_hours) |>
    unlist()

  v_events <- stats::setNames(events$number, events$event)

  linked_mult <- function(flag, value) {
    out <- vector("list", length(flag))
    if (any(flag)) {
      out[flag] <- list(value)
    }
    if (!all(flag)) {
      out[!flag] <- list(value * 0)
    }
    out
  }

  costs_events <- costs
  costs_events$linked_total_cases <- linked_mult(
    costs$linked_total_cases,
    v_events[[spec$labels[["total"]]]]
  )
  costs_events$linked_nma <- linked_mult(
    costs$linked_nma,
    v_events[[spec$labels[["non_ma"]]]]
  )
  costs_events$linked_gp_visit <- linked_mult(
    costs$linked_gp_visit,
    v_events[["gp visit"]]
  )
  costs_events$linked_ed_nonhosp <- linked_mult(
    costs$linked_ed_nonhosp,
    v_events[["emergency department visit (patient not hospitalized)"]]
  )
  costs_events$linked_hosp_nonicu <- linked_mult(
    costs$linked_hosp_nonicu,
    v_events[["hospitalization (non-ICU)"]]
  )
  costs_events$linked_hosp_icu <- linked_mult(
    costs$linked_hosp_icu,
    v_events[["hospitalization (ICU)"]]
  )
  costs_events$linked_vaccination <- linked_mult(
    costs$linked_vaccination,
    v_events[["vaccination"]]
  )

  ae_links <- spec$ae$cost_link
  absent_links <- ae_links[!(ae_links %in% names(costs_events))]
  if (length(absent_links) > 0L) {
    stop(
      "calc$costs(): the prepped costs data has no column(s) ",
      paste0("`", absent_links, "`", collapse = ", "),
      " declared by the '",
      spec$id,
      "' spec's adverse-event cost_link. Without the column, the cost of that adverse event ",
      "is left out without an error. The costs must come from the costing step of the same ",
      "disease module as the spec."
    )
  }
  for (i in seq_along(ae_links)) {
    n_ae <- v_events[[spec$ae$label[[i]]]]
    costs_events[[ae_links[[i]]]] <- map(
      costs_events[[ae_links[[i]]]],
      ~ .x * n_ae
    )
  }

  sum_cols <- c(
    "linked_total_cases",
    "linked_nma",
    "linked_gp_visit",
    "linked_ed_nonhosp",
    "linked_hosp_nonicu",
    "linked_hosp_icu",
    ae_links,
    "linked_vaccination"
  )
  costs_events$events <- Reduce(
    function(a, b) map2(a, b, `+`),
    unname(as.list(costs_events[sum_cols]))
  )

  costs_events <- costs_events |>
    mutate(
      events = case_when(
        cost_item == prod_volume_cost_item ~
          list(map2_dbl(prod_morb, prod_mortality, ~ .x + .y)),
        .default = events
      ),
      total = map2(cost, events, ~ .x * .y)
    ) |>
    select(cost_category, cost_item, perspective_soc, perspective_hc, total)

  return(costs_events)
}

#' Calculate health outcomes
#'
#' @param events outcomes of events()
#' @param outcomes prepped outcomes data (QALY losses and utility decrements)
#' @param spec disease spec from dectree_contract$new_spec(); supplies the
#'   non-medically-attended label and which adverse-event rows are "severe"
#' @return tibble (event, total_qaly_loss) with the QALY loss per event (number of events
#'   times the per-case QALY loss); `total_qaly_loss` is a list-column. Adverse-event rows
#'   are added only when adverse events are present in `events`
#' @export
health <- function(events, outcomes, spec) {
  require_event_labels(
    events,
    c(
      spec$labels[["non_ma"]],
      "gp visit",
      "emergency department visit (patient not hospitalized)",
      "hospitalization (surviving patients)"
    ),
    "health"
  )

  outc_lk <- function(sel_item, sel_category = NULL) {
    rows <- outcomes[outcomes$item == sel_item, , drop = FALSE]
    if (!is.null(sel_category)) {
      rows <- rows[rows$category == sel_category, , drop = FALSE]
    }
    if (nrow(rows) == 0L) {
      stop(
        "calc$health(): no row in the prepped outcomes data for item '",
        sel_item,
        "'",
        if (!is.null(sel_category)) {
          paste0(" in category '", sel_category, "'")
        } else {
          ""
        },
        ". A missing outcomes item sets its QALY loss to zero without an error. Check the ",
        "II.Data/<disease>/outcomes/*.csv used for this run."
      )
    }
    rows$outc
  }

  hosp_qaly_loss <- outc_lk("QALY loss following hospitalization")

  ev_rows <- function(label) events[which(events$event == label), ]

  hosp <- ev_rows("hospitalization (surviving patients)") |>
    mutate(qaly_loss = hosp_qaly_loss)

  gp_qaly_loss <- map2(
    outc_lk("gp-attended care", "duration"),
    outc_lk("utility decrement (average)"),
    ~ (.x * .y) / 365
  )

  gp <- ev_rows("gp visit") |>
    mutate(qaly_loss = gp_qaly_loss)

  ed <- ev_rows("emergency department visit (patient not hospitalized)") |>
    mutate(qaly_loss = gp_qaly_loss)

  nma_qaly_loss <- map2(
    outc_lk("non-gp attended care", "duration"),
    outc_lk("utility decrement (mild)"),
    ~ (.x * .y) / 365
  )

  nma <- ev_rows(spec$labels[["non_ma"]]) |>
    mutate(qaly_loss = nma_qaly_loss)

  ret <- bind_rows(
    nma,
    gp,
    ed,
    hosp
  )

  if (sum(stringr::str_detect(events$event, "adverse event")) > 0) {
    ae_qaly_loss_local <- unlist(outc_lk("local adverse event", "qaly_loss"))
    ae_qaly_loss_syst <- unlist(outc_lk("systemic adverse event", "qaly_loss"))
    severe_labels <- spec$ae$label[spec$ae$severe]
    ae_qaly_loss_severe <- if (length(severe_labels) > 0L) {
      unlist(outc_lk("severe adverse event", "qaly_loss"))
    } else {
      NULL
    }

    aes <- events[
      which(stringr::str_detect(events$event, "adverse event")),
    ] |>
      mutate(
        qaly_loss = map(event, function(e) {
          if (e %in% severe_labels) {
            ae_qaly_loss_severe
          } else if (stringr::str_detect(e, "local")) {
            ae_qaly_loss_local
          } else {
            ae_qaly_loss_syst
          }
        })
      )

    ret <- bind_rows(ret, aes)
  }

  ret <- ret |>
    mutate(total_qaly_loss = map2(number, qaly_loss, ~ .x * .y)) |>
    select(event, total_qaly_loss)

  return(ret)
}

#' Calculate mortality
#'
#' @param events outcomes of events()
#' @param le prepped life expectancy data (le, disc_le, qale, disc_qale) for exactly one
#'   combination of age and year; the caller selects the analysis year
#' @param selected_event which mortality event to value, e.g. "mortality (hospital)"
#'   or "mortality (nursing homes)"
#' @return the mortality row of `events` with the list-columns le, disc_le, qale and
#'   disc_qale added, each equal to the (discounted) life expectancy per death times the
#'   number of deaths
#' @export
mort <- function(events, le, selected_event = "mortality (hospital)") {
  if (nrow(le) != 1L) {
    stop(
      "calc$mort(): `le` has ",
      nrow(le),
      " rows for event '",
      selected_event,
      "'; exactly 1 is required. Select the analysis year before calling, with ",
      "filter(<prep>$le[[1]], year == selected_year) or ",
      "filter(<prep>$le_nursing[[1]], year == selected_year). ",
      if (nrow(le) == 0L) {
        "Zero rows means the requested year is outside 1..settings$n_years."
      } else {
        "With more than one row the years would be mixed up with the number of deaths, and the result would look plausible but be wrong."
      }
    )
  }

  mortality <- events[which(events$event == selected_event), ]
  n_mort <- unlist(mortality$number)

  le_out <- unlist(le$le) * n_mort

  disc_le_out <- unlist(le$disc_le) * n_mort

  qale_out <- unlist(le$qale) * n_mort

  disc_qale_out <- unlist(le$disc_qale) * n_mort

  ret <- mortality |>
    mutate(
      le = list(le_out),
      disc_le = list(disc_le_out),
      qale = list(qale_out),
      disc_qale = list(disc_qale_out)
    )

  return(ret)
}
