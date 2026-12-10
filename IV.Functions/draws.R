box::use(dplyr[...])

new_draws <- function(keys, values, n_iter) {
  if (!is.matrix(values) || !is.double(values)) {
    stop("draws: `values` must be a double matrix.")
  }
  if (nrow(keys) != nrow(values)) {
    stop(
      "draws: key rows (",
      nrow(keys),
      ") and value rows (",
      nrow(values),
      ") disagree."
    )
  }
  if (ncol(values) != n_iter) {
    stop(
      "draws: ncol(values) (",
      ncol(values),
      ") does not equal n_iter (",
      n_iter,
      ")."
    )
  }
  dimnames(values) <- NULL
  structure(
    list(
      keys = tibble::as_tibble(keys),
      values = values,
      n_iter = as.integer(n_iter)
    ),
    class = "he_draws"
  )
}

assert_draws <- function(x, arg = "x") {
  if (!inherits(x, "he_draws")) {
    stop(
      "draws: `",
      arg,
      "` must be an he_draws object, got ",
      class(x)[1],
      "."
    )
  }
  invisible(TRUE)
}

group_index <- function(keys, by) {
  missing <- setdiff(by, names(keys))
  if (length(missing) > 0L) {
    stop(
      "draws: group column(s) not present in keys: ",
      paste(missing, collapse = ", "),
      "."
    )
  }
  gd <- dplyr::group_data(dplyr::group_by(
    keys,
    dplyr::across(dplyr::all_of(by))
  ))
  gk <- gd[setdiff(names(gd), ".rows")]
  attr(gk, ".drop") <- NULL
  list(keys = gk, rows = gd$.rows)
}

#' Is this an he_draws object?
#'
#' @param x object to test
#' @return TRUE if `x` is an `he_draws` object
#' @export
is_draws <- function(x) inherits(x, "he_draws")

#' Is this an he_draws_inc object?
#'
#' @param x object to test
#' @return TRUE if `x` is an `he_draws_inc` object
#' @export
is_draws_inc <- function(x) inherits(x, "he_draws_inc")

#' Build a draws object from a tibble with the values of all simulation runs
#'
#' @param data tibble with identifying columns plus a list column holding the values per run
#' @param n_iter number of simulation runs
#' @param value_col name of the list column holding the values per run
#' @return an `he_draws` object
#' @export
build <- function(data, n_iter, value_col = "value") {
  if (!value_col %in% names(data)) {
    stop("draws: `", value_col, "` not found in `data`.")
  }
  n_iter <- as.integer(n_iter)
  if (length(n_iter) != 1L || is.na(n_iter) || n_iter < 1L) {
    stop("draws: `n_iter` must be a single positive integer.")
  }

  v <- data[[value_col]]
  if (!is.list(v)) {
    stop("draws: `", value_col, "` must be a list-column.")
  }

  lens <- vapply(v, length, integer(1))
  bad <- which(lens != 1L & lens != n_iter)
  if (length(bad) > 0L) {
    stop(
      "A row has ",
      lens[bad[1]],
      " values, but the number of simulation runs is ",
      n_iter,
      "; a row needs 1 value or one per run."
    )
  }

  keys <- data[setdiff(names(data), value_col)]
  dup <- anyDuplicated(keys)
  if (dup > 0L) {
    stop(
      "draws: the identifying columns must be unique; row ",
      dup,
      " repeats an earlier row. The value matrix cannot hold merged groups. ",
      "Aggregate or distinguish the rows before calling build()."
    )
  }

  values <- if (any(lens == n_iter)) {
    do.call(rbind, v)
  } else {
    matrix(
      as.double(unlist(v, use.names = FALSE)),
      nrow = length(v),
      ncol = n_iter
    )
  }
  storage.mode(values) <- "double"

  new_draws(keys, values, n_iter)
}

#' Combine the values of n deterministic input sets
#'
#' @param cells a list of `n` lists, each holding `R` single numbers (the same `R` in each)
#' @param n number of input sets; must equal `length(cells)`
#' @param arg name of the caller's argument, used in error messages
#' @return a list of `R` unnamed numeric vectors of length `n`, with a logical attribute
#'   `varies` of length `R`
#' @export
transpose_cells <- function(cells, n, arg = "cells") {
  if (!is.list(cells) || length(cells) != n) {
    stop(
      "draws$transpose_cells(): `",
      arg,
      "` must be a list of ",
      n,
      " input sets, got ",
      length(cells),
      "."
    )
  }

  n_leaf <- length(cells[[1L]])
  lens <- vapply(cells, length, integer(1))
  bad <- which(lens != n_leaf)
  if (length(bad) > 0L) {
    stop(
      "draws$transpose_cells(): `",
      arg,
      "` element ",
      bad[1],
      " has ",
      lens[bad[1]],
      " values, the first has ",
      n_leaf,
      ". The input sets do not have the same layout."
    )
  }

  if (n_leaf == 0L) {
    out <- list()
    attr(out, "varies") <- logical(0)
    return(out)
  }

  flat <- tryCatch(
    vapply(cells, function(x) unlist(x, use.names = FALSE), double(n_leaf)),
    error = function(e) {
      stop(
        "draws$transpose_cells(): `",
        arg,
        "` does not reduce to ",
        n_leaf,
        " single numbers per input set (",
        conditionMessage(e),
        "). Only deterministic input sets can be combined ",
        "(probabilistic = FALSE, iter = 1)."
      )
    }
  )
  dim(flat) <- c(n_leaf, n)
  storage.mode(flat) <- "double"

  out <- lapply(seq_len(n_leaf), function(r) unname(flat[r, ]))
  attr(out, "varies") <- if (n > 1L) {
    rowSums(flat != flat[, 1L]) > 0 |
      rowSums(is.na(flat) != is.na(flat[, 1L])) > 0
  } else {
    rep(FALSE, n_leaf)
  }
  out
}

#' Expand a draws object to one row per item and simulation run
#'
#' @param x an `he_draws` object
#' @param value_col name for the value column in the output
#' @param iter_col name for the iteration column in the output
#' @return a long tibble with `nrow(x$keys) * x$n_iter` rows
#' @export
as_long <- function(x, value_col = "value", iter_col = "iter") {
  assert_draws(x)
  n <- nrow(x$keys)
  out <- x$keys[rep.int(seq_len(n), rep.int(x$n_iter, n)), , drop = FALSE]
  out[[value_col]] <- as.vector(t(x$values))
  out[[iter_col]] <- rep.int(seq_len(x$n_iter), n)
  tibble::as_tibble(out)
}

#' Sum the draws within groups
#'
#' @param x an `he_draws` object
#' @param by character vector of the identifying columns to group by
#' @param na_rm passed to `colSums()`
#' @return an `he_draws` object with one row per group
#' @export
sum_by <- function(x, by, na_rm = FALSE) {
  assert_draws(x)
  gi <- group_index(x$keys, by)
  n_groups <- length(gi$rows)
  out <- matrix(0, nrow = n_groups, ncol = x$n_iter)
  for (g in seq_len(n_groups)) {
    rows <- gi$rows[[g]]
    out[g, ] <- if (length(rows) == 1L) {
      x$values[rows, ]
    } else {
      colSums(x$values[rows, , drop = FALSE], na.rm = na_rm)
    }
  }
  new_draws(gi$keys, out, x$n_iter)
}

#' Sum all rows into one total per simulation run
#'
#' @param x an `he_draws` object
#' @param na_rm passed to `colSums()`
#' @return a numeric vector of length `x$n_iter`
#' @export
total_by_iter <- function(x, na_rm = FALSE) {
  assert_draws(x)
  if (nrow(x$values) == 1L) {
    return(as.vector(x$values[1L, ]))
  }
  colSums(x$values, na.rm = na_rm)
}

quantile_idx <- function(n) {
  idx_low <- 1 + (n - 1) * 0.025
  idx_high <- 1 + (n - 1) * 0.975
  i_low <- floor(idx_low)
  i_high <- floor(idx_high)
  list(
    i_low = i_low,
    f_low = idx_low - i_low,
    i_high = i_high,
    f_high = idx_high - i_high,
    i_med_lo = floor((n + 1) / 2),
    i_med_hi = ceiling((n + 1) / 2)
  )
}

#' Per-row mean, median and 95% credible interval
#'
#' @param x an `he_draws` object
#' @return a tibble of the identifying columns `x$keys` plus `mean`, `median`, `cri_low`,
#'   `cri_high`
#' @export
stats_rowwise <- function(x) {
  assert_draws(x)
  n <- x$n_iter
  n_rows <- nrow(x$values)
  ix <- quantile_idx(n)

  med <- numeric(n_rows)
  lo <- numeric(n_rows)
  hi <- numeric(n_rows)

  chunk <- max(1L, as.integer(8388608 / max(n, 1L)))
  for (i0 in seq.int(1L, n_rows, by = chunk)) {
    i1 <- min(i0 + chunk - 1L, n_rows)
    tb <- t(x$values[i0:i1, , drop = FALSE])
    for (j in seq_len(i1 - i0 + 1L)) {
      sx <- sort.int(tb[, j], method = "radix")
      k <- i0 + j - 1L
      med[k] <- (sx[ix$i_med_lo] + sx[ix$i_med_hi]) / 2
      lo[k] <- sx[ix$i_low] + ix$f_low * (sx[ix$i_low + 1L] - sx[ix$i_low])
      hi[k] <- sx[ix$i_high] + ix$f_high * (sx[ix$i_high + 1L] - sx[ix$i_high])
    }
  }

  out <- x$keys
  out$mean <- rowMeans(x$values)
  out$median <- med
  out$cri_low <- lo
  out$cri_high <- hi
  tibble::as_tibble(out)
}

#' Per-group mean, median and 95% credible interval
#'
#' @param x an `he_draws` object
#' @param by character vector of the identifying columns to group by
#' @param probs the two credible-interval probabilities
#' @return a tibble of the group columns plus `mean`, `median`, `cri_low`, `cri_high`
#' @export
stats_by <- function(x, by, probs = c(0.025, 0.975)) {
  assert_draws(x)
  gi <- group_index(x$keys, by)
  n_groups <- length(gi$rows)

  pooled <- lapply(gi$rows, function(rows) {
    as.vector(t(x$values[rows, , drop = FALSE]))
  })

  out <- gi$keys
  out$mean <- vapply(pooled, mean, numeric(1))
  out$median <- vapply(pooled, stats::median, numeric(1))
  out$cri_low <- unlist(lapply(pooled, function(v) {
    stats::quantile(v, probs[1])
  }))
  out$cri_high <- unlist(lapply(pooled, function(v) {
    stats::quantile(v, probs[2])
  }))
  tibble::as_tibble(out)
}

#' Subset rows of a draws object
#'
#' @param x an `he_draws` object
#' @param keep logical vector of length `nrow(x$keys)`, or an integer row index
#' @return an `he_draws` object with the selected rows
#' @export
filter_keys <- function(x, keep) {
  assert_draws(x)
  if (is.logical(keep)) {
    if (length(keep) != nrow(x$keys)) {
      stop(
        "draws: `keep` has length ",
        length(keep),
        " but there are ",
        nrow(x$keys),
        " rows."
      )
    }
    keep <- which(keep)
  }
  new_draws(
    x$keys[keep, , drop = FALSE],
    x$values[keep, , drop = FALSE],
    x$n_iter
  )
}

#' Change the identifying columns of a draws object
#'
#' @param x an `he_draws` object
#' @param ... passed to `dplyr::mutate()`
#' @return an `he_draws` object with the modified keys
#' @export
mutate_keys <- function(x, ...) {
  assert_draws(x)
  keys <- dplyr::mutate(x$keys, ...)
  if (nrow(keys) != nrow(x$keys)) {
    stop(
      "draws: mutate_keys() changed the row count; the values would no longer match the rows."
    )
  }
  new_draws(keys, x$values, x$n_iter)
}

#' Left-join a lookup table onto the identifying columns
#'
#' @param x an `he_draws` object
#' @param y a lookup tibble
#' @param by join columns, passed to `dplyr::left_join()`
#' @return an `he_draws` object with the joined keys
#' @export
join_keys <- function(x, y, by) {
  assert_draws(x)
  keys <- dplyr::left_join(x$keys, y, by = by)
  if (nrow(keys) != nrow(x$keys)) {
    stop(
      "draws: join_keys() changed the row count (",
      nrow(x$keys),
      " to ",
      nrow(keys),
      "); the lookup table has more than one row per value of `by`."
    )
  }
  new_draws(keys, x$values, x$n_iter)
}

#' Replace all identifying columns
#'
#' @param x an `he_draws` object
#' @param keys replacement key tibble; must have `nrow(x$keys)` rows
#' @return an `he_draws` object with the new keys and the original values
#' @export
set_keys <- function(x, keys) {
  assert_draws(x)
  if (nrow(keys) != nrow(x$keys)) {
    stop(
      "draws: set_keys() needs ",
      nrow(x$keys),
      " rows, got ",
      nrow(keys),
      "; the values would no longer match the rows."
    )
  }
  new_draws(keys, x$values, x$n_iter)
}

#' Scale each row of a draws object by a factor
#'
#' @param x an `he_draws` object
#' @param v numeric vector of length `nrow(x$keys)`, or length 1
#' @return an `he_draws` object with scaled values
#' @export
scale_rows <- function(x, v) {
  assert_draws(x)
  if (length(v) != 1L && length(v) != nrow(x$values)) {
    stop(
      "draws: `v` must have length 1 or ",
      nrow(x$values),
      ", got ",
      length(v),
      "."
    )
  }
  new_draws(x$keys, x$values * as.double(v), x$n_iter)
}

#' Combine several draws objects
#'
#' @param ... two or more `he_draws` objects
#' @return a single `he_draws` object
#' @export
bind <- function(...) {
  parts <- list(...)
  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (length(parts) == 0L) {
    stop("draws: bind() needs at least one object.")
  }
  lapply(seq_along(parts), function(i) {
    assert_draws(parts[[i]], paste0("..", i))
  })
  n_iter <- unique(vapply(parts, function(p) p$n_iter, integer(1)))
  if (length(n_iter) != 1L) {
    stop(
      "draws: bind() needs a common n_iter, got ",
      paste(sort(n_iter), collapse = ", "),
      "."
    )
  }
  if (length(parts) == 1L) {
    return(parts[[1]])
  }
  new_draws(
    dplyr::bind_rows(lapply(parts, function(p) p$keys)),
    do.call(rbind, lapply(parts, function(p) p$values)),
    n_iter
  )
}

#' Incremental draws: intervention minus reference, for each simulation run
#'
#' @param x an `he_draws` object
#' @param reference_name value of `strategy_col` identifying the comparator
#' @param intervention_name value(s) of `strategy_col` identifying the intervention
#' @param strategy_col name of the strategy column
#' @param drop_cols identifying columns left out of the join, as in `add_incremental()`
#' @return an `he_draws_inc` object: identifying columns plus `reference`, `intervention`
#'   and `value` matrices
#' @export
incremental <- function(
  x,
  reference_name,
  intervention_name,
  strategy_col = "strategy",
  drop_cols = c("population", "vaccine_status")
) {
  assert_draws(x)
  if (!strategy_col %in% names(x$keys)) {
    stop("draws: `", strategy_col, "` not found in keys.")
  }
  join_columns <- setdiff(names(x$keys), c(strategy_col, drop_cols))
  strat <- as.character(x$keys[[strategy_col]])

  arm <- function(which_names) {
    keep <- strat %in% as.character(which_names)
    if (!any(keep)) {
      stop(
        "draws: no rows with ",
        strategy_col,
        " in ",
        paste(which_names, collapse = ", "),
        "."
      )
    }
    sum_by(filter_keys(x, keep), join_columns)
  }

  ref <- arm(reference_name)
  int <- arm(intervention_name)

  ref_idx <- dplyr::mutate(ref$keys, .ref = dplyr::row_number())
  int_idx <- dplyr::mutate(int$keys, .int = dplyr::row_number())
  aligned <- dplyr::full_join(ref_idx, int_idx, by = join_columns)

  na_row <- matrix(NA_real_, nrow = 1L, ncol = x$n_iter)
  take <- function(m, idx) {
    out <- matrix(NA_real_, nrow = length(idx), ncol = ncol(m))
    ok <- !is.na(idx)
    if (any(ok)) {
      out[ok, ] <- m[idx[ok], , drop = FALSE]
    }
    out
  }
  ref_mat <- take(ref$values, aligned$.ref)
  int_mat <- take(int$values, aligned$.int)

  structure(
    list(
      keys = tibble::as_tibble(aligned[join_columns]),
      reference = ref_mat,
      intervention = int_mat,
      value = int_mat - ref_mat,
      reference_name = reference_name,
      intervention_name = intervention_name,
      n_iter = x$n_iter
    ),
    class = "he_draws_inc"
  )
}

#' Expand an incremental draws object to the long table that add_incremental() returns
#'
#' @param x an `he_draws_inc` object
#' @return a long tibble with `reference`, `reference_name`, `intervention`,
#'   `intervention_name`, `value` and `iter`
#' @export
inc_as_long <- function(x) {
  if (!is_draws_inc(x)) {
    stop("draws: `x` must be an he_draws_inc object, got ", class(x)[1], ".")
  }
  n <- nrow(x$keys)
  out <- x$keys[rep.int(seq_len(n), rep.int(x$n_iter, n)), , drop = FALSE]
  out$iter <- rep.int(seq_len(x$n_iter), n)
  out$reference <- as.vector(t(x$reference))
  out$reference_name <- x$reference_name
  out$intervention <- as.vector(t(x$intervention))
  out$intervention_name <- paste(x$intervention_name, collapse = ", ")
  out$value <- as.vector(t(x$value))
  tibble::as_tibble(out)
}
