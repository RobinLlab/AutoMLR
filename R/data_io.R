#' Prepare multi-cohort survival data from a single long-format table.
#'
#' Splits `data` by the `cohort` column and computes the **feature
#' intersection** across cohorts. Returns a tidy object for downstream fitting
#' plus diagnostic info for the user.
#'
#' @param data A data.frame with one row per sample.
#' @param cohort Name of the column identifying cohort membership.
#' @param time Name of the survival time column (numeric, > 0).
#' @param status Name of the event indicator column (0/1; 1 = event).
#' @param id Optional name of a sample-id column; just passed through.
#' @param drop_cohorts Optional character vector of cohorts to exclude.
#'
#' @return An S3 list of class `"automlr_input"` with components:
#' \describe{
#'   \item{cohorts}{Named list of per-cohort data frames restricted to
#'     `shared_features + time + status (+ id)`.}
#'   \item{shared_features}{Character vector of feature columns present in
#'     every cohort (the intersection).}
#'   \item{per_cohort_features}{Named list of each cohort's raw feature set.}
#'   \item{dropped_features}{Features present in at least one cohort but not
#'     all, therefore excluded from the intersection.}
#'   \item{summary}{data.frame: cohort, n_samples, n_events, median_time,
#'     n_raw_features, n_shared_features.}
#'   \item{meta}{Echo of column names used.}
#' }
#' @export
prepare_cohort_input <- function(data,
                                 cohort,
                                 time,
                                 status,
                                 id = NULL,
                                 drop_cohorts = NULL) {
  stopifnot(is.data.frame(data))
  for (col in c(cohort, time, status, id)) {
    if (!is.null(col) && !col %in% names(data)) {
      stop(sprintf("Column '%s' not found in `data`.", col), call. = FALSE)
    }
  }
  if (!is.numeric(data[[time]]) || any(data[[time]] <= 0, na.rm = TRUE)) {
    stop("`time` column must be numeric and strictly positive.", call. = FALSE)
  }
  st <- data[[status]]
  if (!all(stats::na.omit(st) %in% c(0, 1))) {
    stop("`status` column must be 0/1.", call. = FALSE)
  }

  if (!is.null(drop_cohorts)) {
    data <- data[!data[[cohort]] %in% drop_cohorts, , drop = FALSE]
  }
  data[[cohort]] <- as.character(data[[cohort]])
  cohort_levels <- sort(unique(data[[cohort]]))
  if (length(cohort_levels) < 1) {
    stop("No cohorts remaining after `drop_cohorts`.", call. = FALSE)
  }

  reserved <- c(cohort, time, status, id)
  per_cohort_raw <- lapply(cohort_levels, function(ch) {
    data[data[[cohort]] == ch, , drop = FALSE]
  })
  names(per_cohort_raw) <- cohort_levels

  per_cohort_features <- lapply(per_cohort_raw, function(df) {
    setdiff(names(df), reserved)
  })

  shared_features <- Reduce(intersect, per_cohort_features)
  all_features <- Reduce(union, per_cohort_features)
  dropped_features <- setdiff(all_features, shared_features)

  cohorts <- lapply(cohort_levels, function(ch) {
    df <- per_cohort_raw[[ch]]
    keep <- c(if (!is.null(id)) id, time, status, shared_features)
    df <- df[, keep, drop = FALSE]
    df
  })
  names(cohorts) <- cohort_levels

  summary_df <- data.frame(
    cohort = cohort_levels,
    n_samples = vapply(per_cohort_raw, nrow, integer(1)),
    n_events = vapply(per_cohort_raw, function(df) sum(df[[status]] == 1, na.rm = TRUE), integer(1)),
    median_time = vapply(per_cohort_raw, function(df) stats::median(df[[time]], na.rm = TRUE), numeric(1)),
    n_raw_features = vapply(per_cohort_features, length, integer(1)),
    n_shared_features = length(shared_features),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      cohorts = cohorts,
      shared_features = shared_features,
      per_cohort_features = per_cohort_features,
      dropped_features = dropped_features,
      summary = summary_df,
      meta = list(cohort = cohort, time = time, status = status, id = id)
    ),
    class = "automlr_input"
  )
}

#' Print a human-readable report of the cohort intersection.
#'
#' Tells the user:
#' - per-cohort sample/event counts and median follow-up,
#' - how many features each cohort has vs. the intersection,
#' - how many features were dropped because they were missing in some cohorts.
#'
#' @param input An object returned by `prepare_cohort_input()`.
#' @return Invisibly returns `input`.
#' @export
report_cohort_intersection <- function(input) {
  stopifnot(inherits(input, "automlr_input"))
  s <- input$summary
  n_shared <- length(input$shared_features)
  n_dropped <- length(input$dropped_features)

  cat("AutoMLR cohort intersection report\n")
  cat(strrep("-", 42), "\n", sep = "")
  cat(sprintf("Cohorts: %d (%s)\n",
              nrow(s), paste(s$cohort, collapse = ", ")))
  print(s, row.names = FALSE)
  cat("\n")
  cat(sprintf("Shared features (intersection): %d\n", n_shared))
  cat(sprintf("Features present in some but not all cohorts (dropped): %d\n",
              n_dropped))
  if (n_dropped > 0) {
    show_n <- min(n_dropped, 10L)
    cat(sprintf("  First %d dropped: %s%s\n",
                show_n,
                paste(utils::head(input$dropped_features, show_n), collapse = ", "),
                if (n_dropped > show_n) ", ..." else ""))
  }
  invisible(input)
}

#' Print method for `automlr_input`.
#' @param x An `automlr_input` object.
#' @param ... Ignored.
#' @export
#' @noRd
print.automlr_input <- function(x, ...) {
  cat("<automlr_input>\n")
  cat(sprintf("  cohorts: %d; shared features: %d; dropped features: %d\n",
              length(x$cohorts),
              length(x$shared_features),
              length(x$dropped_features)))
  invisible(x)
}

#' Extract modeling matrices from prepared survival input.
#'
#' Converts an object returned by `prepare_cohort_input()` into the `X`, `y`,
#' and cohort-label objects used by lower-level survival functions such as
#' `evaluate_algorithm_loocv()`, `evaluate_algorithms_loocv()`, and
#' `evaluate_surv_combinations()`.
#'
#' @param input An object returned by `prepare_cohort_input()`.
#' @return A list with components:
#' \describe{
#'   \item{X}{Numeric feature matrix restricted to shared features.}
#'   \item{y}{A `survival::Surv` outcome object.}
#'   \item{stability_groups}{Cohort labels aligned to rows of `X`.}
#'   \item{cohort}{Alias of `stability_groups`.}
#'   \item{data}{The combined modeling data frame.}
#' }
#' @export
automlr_input_to_surv_xy <- function(input) {
  .automlr_input_to_surv_xy(input)
}

.automlr_input_to_surv_xy <- function(input) {
  stopifnot(inherits(input, "automlr_input"))
  time_col <- input$meta$time
  status_col <- input$meta$status
  features <- input$shared_features
  if (length(features) == 0L) {
    stop("No shared features are available in `automlr_input`.", call. = FALSE)
  }

  rows <- Map(function(df, cohort_name) {
    df$.automlr_cohort <- cohort_name
    df
  }, input$cohorts, names(input$cohorts))
  data <- do.call(rbind, rows)
  row.names(data) <- make.unique(row.names(data))

  X <- as.matrix(data[, features, drop = FALSE])
  storage.mode(X) <- "double"
  y <- survival::Surv(as.numeric(data[[time_col]]), as.integer(data[[status_col]]))

  list(
    X = X,
    y = y,
    stability_groups = data$.automlr_cohort,
    cohort = data$.automlr_cohort,
    data = data
  )
}
