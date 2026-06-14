# Package-level initialization, logging, and parallel helpers.

.automlr_logger_env <- new.env(parent = emptyenv())
.automlr_parallel_env <- new.env(parent = emptyenv())
.automlr_parallel_env$enabled <- FALSE
.automlr_parallel_env$cores <- 2L
.automlr_parallel_env$old_plan <- NULL

.onLoad <- function(libname, pkgname) {
  assign("logger", NULL, envir = .automlr_logger_env)
  assign("log_path", NULL, envir = .automlr_logger_env)
  assign("logging_enabled", FALSE, envir = .automlr_logger_env)
  assign("enabled", FALSE, envir = .automlr_parallel_env)
  assign("cores", 2L, envir = .automlr_parallel_env)
  assign("old_plan", NULL, envir = .automlr_parallel_env)
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "AutoMLR loaded (", utils::packageVersion(pkgname), "). ",
    "Call initialize_auto_logging() to enable file logging, ",
    "start_parallel() to enable parallel execution."
  )
}

#' Enable file + console logging for the current R session.
#'
#' Writes a timestamped log file to `log_dir` (default:
#' `file.path(getwd(), "automlr_logs")`) and keeps at most `max_log_files`.
#'
#' @param log_dir Directory to write logs into.
#' @param max_log_files Retain only the N most recent logs.
#' @return Invisibly returns the `log4r` logger when available, otherwise
#'   `NULL`.
#' @export
initialize_auto_logging <- function(log_dir = NULL, max_log_files = 10) {
  if (!requireNamespace("log4r", quietly = TRUE)) {
    message("Optional package 'log4r' is not installed; file logging was not enabled.")
    return(invisible(NULL))
  }
  if (is.null(log_dir)) log_dir <- file.path(getwd(), "automlr_logs")
  if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

  files <- list.files(log_dir, pattern = "\\.log$", full.names = TRUE)
  if (length(files) > max_log_files) {
    ord <- order(file.info(files)$mtime)
    unlink(files[ord][seq_len(length(files) - max_log_files)])
  }

  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  log_path <- file.path(log_dir, paste0("automlr_", timestamp, ".log"))

  layout <- function(level, ...) {
    paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "][", level, "] ",
           paste(..., collapse = " "), "\n")
  }
  logger <- log4r::logger(
    threshold = "DEBUG",
    appenders = list(
      log4r::console_appender(layout = function(level, ...) paste0(paste(..., collapse = " "), "\n")),
      log4r::file_appender(file = log_path, append = FALSE, layout = layout)
    )
  )

  .automlr_logger_env$logger <- logger
  .automlr_logger_env$log_path <- log_path
  .automlr_logger_env$logging_enabled <- TRUE

  log_message("=== AutoMLR logging initialised ===")
  log_message("Log file: ", log_path)
  log_message("R: ", R.version.string)
  log_message("AutoMLR logging enabled. Log file: ", log_path)

  invisible(logger)
}

#' Disable AutoMLR auto logging.
#'
#' @return Invisibly returns `TRUE` when logging was disabled and `FALSE` when
#'   logging was already inactive.
#' @export
disable_auto_logging <- function() {
  if (!isTRUE(.automlr_logger_env$logging_enabled)) {
    message("AutoMLR logging was not enabled.")
    return(invisible(FALSE))
  }
  .automlr_logger_env$logging_enabled <- FALSE
  .automlr_logger_env$logger <- NULL
  .automlr_logger_env$log_path <- NULL
  message("AutoMLR logging disabled.")
  invisible(TRUE)
}

#' Internal logger. Writes to console (if no file logger active) + log file.
#' @noRd
log_message <- function(..., level = "INFO") {
  msg <- paste(..., collapse = "")
  if (isTRUE(.automlr_logger_env$logging_enabled) && !is.null(.automlr_logger_env$logger)) {
    logger <- .automlr_logger_env$logger
    switch(level,
           INFO  = log4r::info(logger, msg),
           DEBUG = log4r::debug(logger, msg),
           WARN  = log4r::warn(logger, msg),
           ERROR = log4r::error(logger, msg),
           log4r::info(logger, msg))
  } else {
    cat(msg, "\n", sep = "")
    utils::flush.console()
  }
}

.automlr_log <- function(..., verbose = TRUE, level = "INFO") {
  if (isTRUE(verbose)) log_message(..., level = level)
  invisible(NULL)
}

# ---- parallel -------------------------------------------------------------

is_parallel_enabled <- function() isTRUE(.automlr_parallel_env$enabled)

get_parallel_cores <- function() {
  cores <- .automlr_parallel_env$cores
  if (is.null(cores) || !is.finite(cores)) cores <- 2L
  max_cores <- parallel::detectCores()
  if (!is.na(max_cores) && cores > max_cores) {
    warning(sprintf("Requested %d cores, system has %d; using %d.",
                    cores, max_cores, max_cores))
    cores <- max_cores
  }
  as.integer(cores)
}

#' Start the parallel backend.
#'
#' Thin wrapper around `future::plan()` — see `?future::plan`. If the optional
#' `future` package is unavailable, AutoMLR keeps using sequential execution.
#'
#' @param cores Integer, number of workers.
#' @param strategy One of `"multisession"` (default, cross-platform) or
#'   `"multicore"` (Linux/macOS only).
#' @return Invisibly `TRUE` when the backend was started, or `FALSE` when the
#'   optional `future` package is unavailable.
#' @export
start_parallel <- function(cores = get_parallel_cores(),
                           strategy = c("multisession", "multicore")) {
  strategy <- match.arg(strategy)
  if (!requireNamespace("future", quietly = TRUE)) {
    .automlr_parallel_env$enabled <- FALSE
    log_message("Optional package 'future' is not installed; AutoMLR will run sequentially.",
                level = "WARN")
    return(invisible(FALSE))
  }
  if (strategy == "multicore" && .Platform$OS.type == "windows") {
    log_message("Windows does not support multicore; falling back to multisession.",
                level = "WARN")
    strategy <- "multisession"
  }

  if (!isTRUE(.automlr_parallel_env$enabled)) {
    .automlr_parallel_env$old_plan <- future::plan()
  }
  if (strategy == "multisession") {
    future::plan(future::multisession, workers = cores)
  } else {
    future::plan(future::multicore, workers = cores)
  }

  .automlr_parallel_env$enabled <- TRUE
  .automlr_parallel_env$cores <- as.integer(cores)
  log_message(sprintf("Parallel backend started: %d cores (%s)", cores, strategy))
  invisible(TRUE)
}

#' Stop the parallel backend.
#' @return Invisibly `TRUE` when a `future` backend was reset, or `FALSE` when
#'   the optional `future` package is unavailable.
#' @export
stop_parallel <- function() {
  if (!requireNamespace("future", quietly = TRUE)) {
    .automlr_parallel_env$enabled <- FALSE
    .automlr_parallel_env$old_plan <- NULL
    return(invisible(FALSE))
  }
  old_plan <- .automlr_parallel_env$old_plan
  if (is.null(old_plan)) {
    future::plan(future::sequential)
  } else {
    future::plan(old_plan)
  }
  .automlr_parallel_env$enabled <- FALSE
  .automlr_parallel_env$old_plan <- NULL
  log_message("Parallel backend stopped.")
  invisible(TRUE)
}

#' Parallel `lapply` that transparently falls back to sequential.
#'
#' @param X Input list / vector.
#' @param FUN Function.
#' @param ... Extra args to `FUN`.
#' @param cores Optionally override the global core count.
#' @return List of results.
#' @export
parallel_lapply <- function(X, FUN, ..., cores = NULL) {
  use_parallel <- is_parallel_enabled() || !is.null(cores)
  if (use_parallel) {
    if (!requireNamespace("future", quietly = TRUE) ||
        !requireNamespace("future.apply", quietly = TRUE)) {
      log_message("Optional packages 'future' and/or 'future.apply' are not installed. Falling back to sequential execution.",
                  level = "WARN")
      return(base::lapply(X, function(x) {
        tryCatch(FUN(x, ...),
                 error = function(e) list(error = conditionMessage(e), failed = TRUE))
      }))
    }
    if (!is.null(cores)) {
      old <- get_parallel_cores()
      .automlr_parallel_env$cores <- as.integer(cores)
      on.exit(.automlr_parallel_env$cores <- old, add = TRUE)
    }
    if (inherits(future::plan(), "sequential")) {
      start_parallel(cores = get_parallel_cores())
    }
    out <- tryCatch(
      future.apply::future_lapply(
        X, function(x) {
          tryCatch(FUN(x, ...),
                   error = function(e) list(error = conditionMessage(e), failed = TRUE))
        },
        future.seed = TRUE
      ),
      error = function(e) {
        log_message(sprintf("Parallel failed: %s. Falling back to sequential.", conditionMessage(e)),
                    level = "WARN")
        base::lapply(X, function(x) tryCatch(FUN(x, ...),
                                             error = function(e) list(error = conditionMessage(e), failed = TRUE)))
      })
    return(out)
  }
  base::lapply(X, function(x) {
    tryCatch(FUN(x, ...),
             error = function(e) list(error = conditionMessage(e), failed = TRUE))
  })
}
