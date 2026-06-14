#' Prepare multi-cohort continuous-outcome data.
#'
#' Splits a long-format data frame by cohort, keeps numeric shared features,
#' and returns an object for continuous AutoMLR workflows.
#'
#' @param data A data.frame with one row per sample.
#' @param cohort Name of the cohort / dataset column.
#' @param outcome Name of the numeric outcome column.
#' @param id Optional sample-id column.
#' @param drop_cohorts Optional cohorts to exclude.
#' @return An object of class `"automlr_continuous_input"`.
#' @export
prepare_continuous_cohort_input <- function(data, cohort, outcome,
                                            id = NULL,
                                            drop_cohorts = NULL) {
  stopifnot(is.data.frame(data))
  for (col in c(cohort, outcome, id)) {
    if (!is.null(col) && !col %in% names(data)) {
      stop(sprintf("Column '%s' not found in `data`.", col), call. = FALSE)
    }
  }
  if (!is.null(drop_cohorts)) {
    data <- data[!data[[cohort]] %in% drop_cohorts, , drop = FALSE]
  }
  data[[cohort]] <- as.character(data[[cohort]])
  y <- suppressWarnings(as.numeric(data[[outcome]]))
  if (any(!is.finite(y))) {
    stop("`outcome` must be numeric and finite for continuous modeling.",
         call. = FALSE)
  }
  if (stats::sd(y) == 0) {
    stop("`outcome` must vary across samples.", call. = FALSE)
  }
  data[[outcome]] <- y
  cohort_levels <- sort(unique(data[[cohort]]))
  if (length(cohort_levels) < 1L) {
    stop("No cohorts remaining after `drop_cohorts`.", call. = FALSE)
  }
  reserved <- c(cohort, outcome, id)
  feature_pool <- setdiff(names(data), reserved)
  numeric_features <- feature_pool[vapply(data[feature_pool], function(x) {
    is.numeric(x) || is.integer(x) || is.logical(x)
  }, logical(1))]
  if (length(numeric_features) == 0L) {
    stop("No numeric feature columns are available for continuous modeling.",
         call. = FALSE)
  }
  per_cohort_raw <- lapply(cohort_levels, function(ch) {
    data[data[[cohort]] == ch, , drop = FALSE]
  })
  names(per_cohort_raw) <- cohort_levels
  per_cohort_features <- lapply(per_cohort_raw, function(df) {
    intersect(numeric_features, names(df))
  })
  shared_features <- Reduce(intersect, per_cohort_features)
  all_features <- Reduce(union, per_cohort_features)
  dropped_features <- unique(c(setdiff(feature_pool, numeric_features),
                               setdiff(all_features, shared_features)))
  if (length(shared_features) == 0L) {
    stop("No shared numeric features remain across cohorts.", call. = FALSE)
  }
  cohorts <- lapply(cohort_levels, function(ch) {
    df <- per_cohort_raw[[ch]]
    keep <- c(if (!is.null(id)) id, outcome, shared_features)
    df[, keep, drop = FALSE]
  })
  names(cohorts) <- cohort_levels
  summary_df <- data.frame(
    cohort = cohort_levels,
    n_samples = vapply(per_cohort_raw, nrow, integer(1)),
    outcome_mean = vapply(per_cohort_raw, function(df) mean(df[[outcome]]),
                          numeric(1)),
    outcome_sd = vapply(per_cohort_raw, function(df) stats::sd(df[[outcome]]),
                        numeric(1)),
    outcome_min = vapply(per_cohort_raw, function(df) min(df[[outcome]]),
                         numeric(1)),
    outcome_max = vapply(per_cohort_raw, function(df) max(df[[outcome]]),
                         numeric(1)),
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
      meta = list(cohort = cohort, outcome = outcome, id = id)
    ),
    class = "automlr_continuous_input"
  )
}

#' Print a continuous cohort-intersection report.
#' @param input An object returned by `prepare_continuous_cohort_input()`.
#' @return Invisibly returns `input`.
#' @export
report_continuous_cohort_intersection <- function(input) {
  stopifnot(inherits(input, "automlr_continuous_input"))
  s <- input$summary
  cat("AutoMLR continuous cohort intersection report\n")
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("Cohorts: %d (%s)\n",
              nrow(s), paste(s$cohort, collapse = ", ")))
  print(s, row.names = FALSE)
  cat("\n")
  cat(sprintf("Shared numeric features: %d\n", length(input$shared_features)))
  cat(sprintf("Dropped / non-shared / non-numeric features: %d\n",
              length(input$dropped_features)))
  invisible(input)
}

#' Print method for `automlr_continuous_input`.
#' @param x An `automlr_continuous_input` object.
#' @param ... Ignored.
#' @export
#' @noRd
print.automlr_continuous_input <- function(x, ...) {
  cat("<automlr_continuous_input>\n")
  cat(sprintf("  cohorts: %d; shared features: %d; dropped features: %d\n",
              length(x$cohorts),
              length(x$shared_features),
              length(x$dropped_features)))
  invisible(x)
}

#' Extract modeling matrices from prepared continuous input.
#'
#' Converts an object returned by `prepare_continuous_cohort_input()` into the
#' `X`, `y`, and cohort-label objects used by lower-level continuous-outcome
#' functions.
#'
#' @param input An object returned by `prepare_continuous_cohort_input()`.
#' @return A list with components `X` (numeric feature matrix), `y` (numeric
#'   outcome), `stability_groups` (cohort labels aligned to rows), `cohort`
#'   (alias of `stability_groups`), and `data` (combined modeling data frame).
#' @export
automlr_input_to_continuous_xy <- function(input) {
  .automlr_input_to_continuous_xy(input)
}

.automlr_input_to_continuous_xy <- function(input) {
  stopifnot(inherits(input, "automlr_continuous_input"))
  outcome_col <- input$meta$outcome
  features <- input$shared_features
  if (length(features) == 0L) {
    stop("No shared features are available in `automlr_continuous_input`.",
         call. = FALSE)
  }
  rows <- Map(function(df, cohort_name) {
    df$.automlr_cohort <- cohort_name
    df
  }, input$cohorts, names(input$cohorts))
  data <- do.call(rbind, rows)
  row.names(data) <- make.unique(row.names(data))
  X <- as.matrix(data[, features, drop = FALSE])
  storage.mode(X) <- "double"
  y <- as.numeric(data[[outcome_col]])
  list(X = X, y = y, stability_groups = data$.automlr_cohort,
       cohort = data$.automlr_cohort, data = data)
}
