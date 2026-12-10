fingerprint_expr <- quote({
  files <- list.files(
    file.path(root, "IV.Functions"),
    pattern = "[.]R$",
    full.names = TRUE
  )
  hashes <- unname(tools::md5sum(files))
  names(hashes) <- basename(files)
  hashes
})

check_expr <- bquote({
  current <- .(fingerprint_expr)
  changed <- names(fingerprint)[
    names(fingerprint) %in%
      names(current) &
      fingerprint != current[names(fingerprint)]
  ]
  added <- setdiff(names(current), names(fingerprint))
  removed <- setdiff(names(fingerprint), names(current))
  if (length(c(changed, added, removed)) > 0L) {
    stop(
      "parallel_helper: the IV.Functions files under ",
      root,
      " differ from the ones the R session loaded its modules from, so a worker ",
      "would load different code from the parent (module '",
      module,
      "'). Changed: ",
      paste(changed, collapse = ", "),
      "; added: ",
      paste(added, collapse = ", "),
      "; removed: ",
      paste(removed, collapse = ", "),
      ". The session loaded its modules before those changes. Restart R, or ",
      "call box::purge_cache() and load the modules again, and close any open ",
      "cluster: future::plan(future::sequential)."
    )
  }
})

references <- new.env(parent = emptyenv())
local({
  box_path <- getOption("box.path")
  if (
    is.character(box_path) &&
      length(box_path) == 1L &&
      !is.na(box_path) &&
      dir.exists(file.path(box_path, "IV.Functions"))
  ) {
    root <- normalizePath(box_path, winslash = "/")
    assign(root, eval(fingerprint_expr), envir = references)
  }
})

load_module_expr <- quote(
  function(module, root, wd) {
    old_wd <- getwd()
    old_options <- options(box.path = root)
    on.exit({
      setwd(old_wd)
      options(old_options)
    })
    setwd(wd)
    scope <- new.env(parent = globalenv())
    eval(
      as.call(list(
        quote(box::use),
        call("/", quote(IV.Functions), as.name(module))
      )),
      scope
    )
    get(module, envir = scope, inherits = FALSE)
  }
)
load_module <- eval(load_module_expr)

#' Load a module function once per worker process
#'
#' @param module One non-empty string: a file name under `IV.Functions/` without `.R`.
#' @param fun One non-empty string: a function that module exports.
#' @return A `function(...)` that returns `<module>$<fun>(...)`. Its environment holds
#'   `module`, `fun`, `root` (`getOption("box.path")`, normalised), `wd` (the working
#'   directory), `parent_pid` and `fingerprint` (named MD5 of every
#'   `IV.Functions/*.R`) under the global environment.
#' @export
load_function <- function(module, fun) {
  for (arg in c("module", "fun")) {
    value <- get(arg)
    if (
      !is.character(value) ||
        length(value) != 1L ||
        is.na(value) ||
        !nzchar(value)
    ) {
      stop("parallel_helper: `", arg, "` must be one non-empty string.")
    }
  }
  box_path <- getOption("box.path")
  if (!is.character(box_path) || length(box_path) != 1L || is.na(box_path)) {
    stop(
      "parallel_helper: `getOption(\"box.path\")` must be set to the repository ",
      "root (one path) before load_function() is called."
    )
  }
  root <- normalizePath(box_path, winslash = "/")
  module_file <- file.path(root, "IV.Functions", paste0(module, ".R"))
  if (!file.exists(module_file)) {
    stop(
      "parallel_helper: module '",
      module,
      "' not found: ",
      module_file,
      " does not exist."
    )
  }
  wd <- getwd()
  parent_pid <- Sys.getpid()
  if (exists(root, envir = references, inherits = FALSE)) {
    fingerprint <- get(root, envir = references, inherits = FALSE)
    eval(check_expr)
  } else {
    fingerprint <- eval(fingerprint_expr)
    assign(root, fingerprint, envir = references)
  }

  mod <- load_module(module, root, wd)
  if (!is.function(get0(fun, envir = mod, inherits = FALSE))) {
    stop(
      "parallel_helper: module '",
      module,
      "' does not export a function named '",
      fun,
      "'."
    )
  }

  env <- new.env(parent = globalenv())
  for (name in c("module", "fun", "root", "wd", "parent_pid", "fingerprint")) {
    assign(name, get(name), envir = env)
  }
  loader <- function(...) NULL
  body(loader) <- utils::removeSource(bquote({
    load_module <- .(load_module_expr)
    if (Sys.getpid() == parent_pid) {
      mod <- load_module(module, root, wd)
    } else {
      self <- parent.env(environment())
      if (!exists(".parallel_helper_cache", envir = self, inherits = FALSE)) {
        assign(".parallel_helper_cache", new.env(parent = emptyenv()), self)
      }
      cache <- get(".parallel_helper_cache", envir = self, inherits = FALSE)
      if (!exists(module, envir = cache, inherits = FALSE)) {
        .(check_expr)
        assign(module, load_module(module, root, wd), envir = cache)
      }
      mod <- get(module, envir = cache, inherits = FALSE)
    }
    get(fun, envir = mod, inherits = FALSE)(...)
  }))
  environment(loader) <- env
  loader
}
