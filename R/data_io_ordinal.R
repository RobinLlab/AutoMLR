#' Prepare multi-cohort ordinal-outcome data.
#'
#' Maps an ordered outcome to integer scores, keeps numeric shared features,
#' and returns an object for ordinal AutoMLR workflows.
#'
#' @param data A data.frame with one row per sample.
#' @param cohort Name of the cohort / dataset column.
#' @param outcome Name of the ordinal outcome column.
#' @param ordered_levels Optional ordered outcome levels from low to high.
#' @param id Optional sample-id column.
#' @param drop_cohorts Optional cohorts to exclude.
#' @return An object of class `"automlr_ordinal_input"`.
#' @export
prepare_ordinal_cohort_input <- function(data, cohort, outcome,
                                         ordered_levels = NULL,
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
  mapped <- .ordinal_map_outcome(data[[outcome]], ordered_levels = ordered_levels)
  data[[outcome]] <- mapped$code
  if (length(mapped$levels) < 3L) {
    stop("Ordinal workflows require at least three ordered outcome levels.",
         call. = FALSE)
  }
  cohort_levels <- sort(unique(data[[cohort]]))
  if (length(cohort_levels) < 1L) stop("No cohorts remaining.", call. = FALSE)
  reserved <- c(cohort, outcome, id)
  feature_pool <- setdiff(names(data), reserved)
  numeric_features <- feature_pool[vapply(data[feature_pool], function(x) {
    is.numeric(x) || is.integer(x) || is.logical(x)
  }, logical(1))]
  if (length(numeric_features) == 0L) {
    stop("No numeric feature columns are available for ordinal modeling.",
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
    n_levels_observed = vapply(per_cohort_raw, function(df) {
      length(unique(df[[outcome]]))
    }, integer(1)),
    outcome_mean_code = vapply(per_cohort_raw, function(df) mean(df[[outcome]]),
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
      levels = mapped$levels,
      meta = list(cohort = cohort, outcome = outcome, id = id,
                  ordered_levels = mapped$levels)
    ),
    class = "automlr_ordinal_input"
  )
}

.ordinal_map_outcome <- function(x, ordered_levels = NULL) {
  if (is.ordered(x) && is.null(ordered_levels)) {
    ordered_levels <- levels(x)
  }
  if (is.factor(x)) x <- as.character(x)
  if (is.null(ordered_levels)) {
    if (is.numeric(x) || is.integer(x)) {
      vals <- sort(unique(stats::na.omit(as.numeric(x))))
      ordered_levels <- as.character(vals)
      raw <- as.character(as.numeric(x))
    } else {
      raw <- as.character(x)
      ordered_levels <- sort(unique(raw[!is.na(raw)]))
    }
  } else {
    raw <- as.character(x)
    ordered_levels <- as.character(ordered_levels)
  }
  if (length(unique(ordered_levels)) != length(ordered_levels)) {
    stop("`ordered_levels` must not contain duplicates.", call. = FALSE)
  }
  code <- match(raw, ordered_levels)
  if (anyNA(code)) {
    bad <- unique(raw[is.na(code)])
    stop(sprintf("Outcome level(s) not found in `ordered_levels`: %s",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
  list(code = as.integer(code), levels = ordered_levels)
}

#' Print an ordinal cohort-intersection report.
#' @param input An object returned by `prepare_ordinal_cohort_input()`.
#' @return Invisibly returns `input`.
#' @export
report_ordinal_cohort_intersection <- function(input) {
  stopifnot(inherits(input, "automlr_ordinal_input"))
  cat("AutoMLR ordinal cohort intersection report\n")
  cat(strrep("-", 49), "\n", sep = "")
  cat(sprintf("Levels: %s\n", paste(input$levels, collapse = " < ")))
  print(input$summary, row.names = FALSE)
  invisible(input)
}

#' Print method for `automlr_ordinal_input`.
#' @param x An `automlr_ordinal_input` object.
#' @param ... Ignored.
#' @export
#' @noRd
print.automlr_ordinal_input <- function(x, ...) {
  cat("<automlr_ordinal_input>\n")
  cat(sprintf("  cohorts: %d; levels: %d; shared features: %d\n",
              length(x$cohorts), length(x$levels),
              length(x$shared_features)))
  invisible(x)
}

#' Extract modeling matrices from prepared ordinal input.
#'
#' Converts an object returned by `prepare_ordinal_cohort_input()` into the
#' `X`, `y`, and cohort-label objects used by lower-level ordinal-outcome
#' functions.
#'
#' @param input An object returned by `prepare_ordinal_cohort_input()`.
#' @return A list with components `X` (numeric feature matrix), `y` (integer
#'   ordinal outcome codes), `stability_groups` (cohort labels aligned to rows),
#'   `cohort` (alias of `stability_groups`), and `data` (combined modeling data
#'   frame).
#' @export
automlr_input_to_ordinal_xy <- function(input) {
  .automlr_input_to_ordinal_xy(input)
}

.automlr_input_to_ordinal_xy <- function(input) {
  stopifnot(inherits(input, "automlr_ordinal_input"))
  outcome_col <- input$meta$outcome
  features <- input$shared_features
  rows <- Map(function(df, cohort_name) {
    df$.automlr_cohort <- cohort_name
    df
  }, input$cohorts, names(input$cohorts))
  data <- do.call(rbind, rows)
  row.names(data) <- make.unique(row.names(data))
  X <- as.matrix(data[, features, drop = FALSE])
  storage.mode(X) <- "double"
  y <- as.integer(data[[outcome_col]])
  list(X = X, y = y, stability_groups = data$.automlr_cohort,
       cohort = data$.automlr_cohort, data = data)
}
