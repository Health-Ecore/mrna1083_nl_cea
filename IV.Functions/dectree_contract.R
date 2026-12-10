#' Build the adverse-event table for a disease
#'
#' @param key character vector of `ae_tree` element names
#' @param label character vector of event labels, same length as `key`
#' @param cost_link character vector of `linked_*` column names, same length as `key`;
#'   each name must be used once
#' @param cost_item character vector of cost items that pay for each group, same length as
#'   `key`; names may repeat
#' @param severe logical vector marking rows that get the severe adverse event duration and
#'   disutility; a single value is applied to every row
#' @return a tibble (key, label, cost_link, cost_item, severe)
#' @export
new_ae_spec <- function(key, label, cost_link, cost_item, severe = FALSE) {
  if (length(key) != length(label)) {
    stop("new_ae_spec(): `key` and `label` must be the same length")
  }
  if (length(cost_item) == 1L) {
    cost_item <- rep(cost_item, length(key))
  }
  if (length(severe) == 1L) {
    severe <- rep(severe, length(key))
  }
  if (length(cost_link) != length(key)) {
    stop("new_ae_spec(): `cost_link` must be the same length as `key`")
  }
  if (length(cost_item) != length(key)) {
    stop(
      "new_ae_spec(): `cost_item` must be length 1 or the same length as `key`"
    )
  }
  if (length(severe) != length(key)) {
    stop("new_ae_spec(): `severe` must be length 1 or the same length as `key`")
  }
  tibble::tibble(
    key = key,
    label = label,
    cost_link = cost_link,
    cost_item = cost_item,
    severe = severe
  )
}

#' Build a disease spec
#'
#' @param id short disease identifier ("flu", "covid")
#' @param label_total event label for total cases
#' @param label_non_ma event label for non-medically-attended cases
#' @param ae adverse-event table from new_ae_spec()
#' @param params optional named list of disease-specific parameter names for the shared
#'   two-stream tree in `dectree_twostream`: `gp` (GP-incidence parameter) and
#'   `nurhom_mort` (nursing-home mortality parameter). validate_spec() checks them when given
#' @param status optional named list of vaccination-status lists. `protected` holds the
#'   statuses that protect against this disease and `known` holds every accepted status,
#'   including all of `protected`; both are used by `dectree_twostream$add_vaccine_effect()`.
#'   `vaccinated` holds the statuses where the vaccine was given, so adverse events and a
#'   vaccination event accrue, and `known_results` holds the statuses that calc_results()
#'   accepts; both are used by `dectree_twostream$calc_results()`. For COVID-19 these two
#'   lists are narrower than `protected`
#' @return a validated spec list (id, labels, ae, plus `params`/`status` when supplied)
#' @export
new_spec <- function(
  id,
  label_total,
  label_non_ma,
  ae,
  params = NULL,
  status = NULL
) {
  spec <- list(
    id = id,
    labels = c(total = label_total, non_ma = label_non_ma),
    ae = ae
  )
  if (!is.null(params)) {
    spec$params <- params
  }
  if (!is.null(status)) {
    spec$status <- status
  }
  validate_spec(spec)
}

#' Validate a disease spec
#'
#' @param spec a spec list
#' @return `spec`, after validation
#' @export
validate_spec <- function(spec) {
  if (!is.list(spec)) {
    stop("validate_spec(): spec must be a list")
  }
  for (f in c("id", "labels", "ae")) {
    if (is.null(spec[[f]])) {
      stop("validate_spec(): spec is missing `", f, "`")
    }
  }
  if (!all(c("total", "non_ma") %in% names(spec$labels))) {
    stop("validate_spec(): spec$labels needs both `total` and `non_ma`")
  }
  if (any(!nzchar(spec$labels))) {
    stop("validate_spec(): spec$labels must all be non-empty")
  }
  ae <- spec$ae
  ae_cols <- c("key", "label", "cost_link", "cost_item", "severe")
  if (!all(ae_cols %in% names(ae))) {
    stop(
      "validate_spec(): spec$ae needs columns ",
      paste(ae_cols, collapse = ", ")
    )
  }
  if (nrow(ae) == 0L) {
    stop(
      "validate_spec(): spec$ae is empty for '",
      spec$id,
      "'. A vaccination strategy with no adverse-event rows would report zero ",
      "adverse events. Add the rows with nom = 0 instead."
    )
  }
  if (anyDuplicated(ae$label)) {
    stop("validate_spec(): duplicate adverse-event labels for '", spec$id, "'")
  }
  if (anyDuplicated(ae$key)) {
    stop("validate_spec(): duplicate adverse-event keys for '", spec$id, "'")
  }
  if (anyDuplicated(ae$cost_link)) {
    stop(
      "validate_spec(): duplicate adverse-event cost_link column(s) for '",
      spec$id,
      "'. Each group needs its own linked_* column; otherwise one group's count overwrites another's."
    )
  }
  if (any(!nzchar(ae$cost_link)) || any(!nzchar(ae$cost_item))) {
    stop(
      "validate_spec(): spec$ae$cost_link and spec$ae$cost_item must all be non-empty"
    )
  }
  if (!is.logical(ae$severe) || anyNA(ae$severe)) {
    stop("validate_spec(): spec$ae$severe must be logical and non-NA")
  }
  if (!is.null(spec$params)) {
    if (!is.list(spec$params)) {
      stop("validate_spec(): spec$params must be a list when supplied")
    }
    for (f in c("gp", "nurhom_mort")) {
      v <- spec$params[[f]]
      if (is.null(v) || !is.character(v) || length(v) != 1L || !nzchar(v)) {
        stop(
          "validate_spec(): spec$params$",
          f,
          " must be a single non-empty parameter name for '",
          spec$id,
          "'. dectree_twostream$run_tree() reads it."
        )
      }
    }
  }
  if (!is.null(spec$status)) {
    if (!is.list(spec$status)) {
      stop("validate_spec(): spec$status must be a list when supplied")
    }
    for (f in c("protected", "known", "vaccinated", "known_results")) {
      v <- spec$status[[f]]
      if (!is.character(v) || length(v) == 0L || anyNA(v) || any(!nzchar(v))) {
        stop(
          "validate_spec(): spec$status$",
          f,
          " must be a non-empty character vector for '",
          spec$id,
          "'."
        )
      }
    }
    missing <- setdiff(spec$status$protected, spec$status$known)
    if (length(missing) > 0L) {
      stop(
        "validate_spec(): spec$status$known must contain every protected status for '",
        spec$id,
        "'; missing: ",
        paste(missing, collapse = ", ")
      )
    }
    missing_res <- setdiff(spec$status$vaccinated, spec$status$known_results)
    if (length(missing_res) > 0L) {
      stop(
        "validate_spec(): spec$status$known_results must contain every `vaccinated` ",
        "status for '",
        spec$id,
        "'; missing: ",
        paste(missing_res, collapse = ", ")
      )
    }
  }
  spec
}

#' Event labels from a spec
#'
#' @param spec a spec list
#' @return named character vector with `total` and `non_ma`
#' @export
spec_labels <- function(spec) {
  spec$labels
}

#' Adverse-event table from a spec
#'
#' @param spec a spec list
#' @return the table built by new_ae_spec()
#' @export
spec_ae <- function(spec) {
  spec$ae
}
