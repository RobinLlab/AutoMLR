#' Prepare multi-cohort binary-classification data.
#'
#' Splits a long-format data frame by cohort, maps the outcome to 0/1, keeps
#' numeric shared features across cohorts, and returns an object for binary
#' AutoMLR workflows.
#'
#' @param data A data.frame with one row per sample.
#' @param cohort Name of the cohort / dataset column.
#' @param outcome Name of the binary outcome column.
#' @param id Optional sample-id column.
#' @param positive_class Value in `outcome` that should be treated as the
#'   positive class. Defaults to `1`.
#' @param negative_class Optional value in `outcome` that should be treated as
#'   the negative class. When `NULL`, the remaining level is inferred only if
#'   the outcome has exactly two non-missing levels.
#' @param collapse_other Logical. If `TRUE`, all classes other than
#'   `positive_class` are treated as negative. Defaults to `FALSE` to avoid
#'   accidental multi-class collapse.
#' @param drop_cohorts Optional cohorts to exclude.
#' @return An object of class `"automlr_binary_input"`.
#' @export
prepare_binary_cohort_input <- function(data,
                                        cohort,
                                        outcome,
                                        id = NULL,
                                        positive_class = 1,
                                        negative_class = NULL,
                                        collapse_other = FALSE,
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
  cohort_levels <- sort(unique(data[[cohort]]))
  if (length(cohort_levels) < 1L) {
    stop("No cohorts remaining after `drop_cohorts`.", call. = FALSE)
  }

  y_raw <- data[[outcome]]
  y <- .binary_map_outcome(y_raw, positive_class = positive_class,
                           negative_class = negative_class,
                           collapse_other = collapse_other)
  if (anyNA(y)) {
    stop("`outcome` contains missing values after binary mapping.", call. = FALSE)
  }
  if (length(unique(y)) != 2L) {
    stop("`outcome` must contain both positive and negative classes.",
         call. = FALSE)
  }
  data[[outcome]] <- y

  reserved <- c(cohort, outcome, id)
  feature_pool <- setdiff(names(data), reserved)
  numeric_features <- feature_pool[vapply(data[feature_pool], function(x) {
    is.numeric(x) || is.integer(x) || is.logical(x)
  }, logical(1))]
  if (length(numeric_features) == 0L) {
    stop("No numeric feature columns are available for binary modeling.",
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
    n_positive = vapply(per_cohort_raw, function(df) sum(df[[outcome]] == 1L),
                        integer(1)),
    n_negative = vapply(per_cohort_raw, function(df) sum(df[[outcome]] == 0L),
                        integer(1)),
    n_raw_features = vapply(per_cohort_features, length, integer(1)),
    n_shared_features = length(shared_features),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  summary_df$positive_rate <- summary_df$n_positive /
    pmax(summary_df$n_samples, 1L)

  structure(
    list(
      cohorts = cohorts,
      shared_features = shared_features,
      per_cohort_features = per_cohort_features,
      dropped_features = dropped_features,
      summary = summary_df,
      meta = list(cohort = cohort, outcome = outcome, id = id,
                  positive_class = positive_class,
                  negative_class = attr(y, "negative_class") %||% negative_class,
                  collapse_other = isTRUE(collapse_other))
    ),
    class = "automlr_binary_input"
  )
}

.binary_map_outcome <- function(x, positive_class = 1,
                                negative_class = NULL,
                                collapse_other = FALSE) {
  if (is.logical(x) && as.character(positive_class) %in% c("TRUE", "1") &&
      (is.null(negative_class) || as.character(negative_class) %in% c("FALSE", "0"))) {
    out <- as.integer(x)
    attr(out, "negative_class") <- FALSE
    return(out)
  }
  if (is.factor(x)) x <- as.character(x)
  if (is.numeric(x) || is.integer(x)) {
    vals <- stats::na.omit(unique(x))
    if (is.null(negative_class) && !isTRUE(collapse_other) &&
        all(vals %in% c(0, 1)) && as.character(positive_class) == "1") {
      out <- as.integer(x == 1)
      attr(out, "negative_class") <- 0
      return(out)
    }
  }
  raw <- as.character(x)
  vals <- unique(raw[!is.na(raw)])
  pos <- as.character(positive_class)
  if (!pos %in% vals) {
    stop("`positive_class` was not found in `outcome`.", call. = FALSE)
  }
  neg <- if (is.null(negative_class)) {
    if (isTRUE(collapse_other)) {
      setdiff(vals, pos)
    } else {
      if (length(vals) != 2L) {
        stop("`outcome` must have exactly two non-missing levels unless `negative_class` is supplied or `collapse_other = TRUE`.",
             call. = FALSE)
      }
      setdiff(vals, pos)
    }
  } else {
    as.character(negative_class)
  }
  unknown <- setdiff(vals, c(pos, neg))
  if (length(unknown) > 0L && !isTRUE(collapse_other)) {
    stop(sprintf("Unexpected outcome level(s): %s. Supply `negative_class` or set `collapse_other = TRUE` intentionally.",
                 paste(unknown, collapse = ", ")),
         call. = FALSE)
  }
  out <- rep(NA_integer_, length(raw))
  out[raw %in% pos] <- 1L
  out[raw %in% neg | (isTRUE(collapse_other) & !(raw %in% pos))] <- 0L
  attr(out, "negative_class") <- paste(neg, collapse = "|")
  out
}

#' Print a binary cohort-intersection report.
#'
#' @param input An object returned by `prepare_binary_cohort_input()`.
#' @return Invisibly returns `input`.
#' @export
report_binary_cohort_intersection <- function(input) {
  stopifnot(inherits(input, "automlr_binary_input"))
  s <- input$summary
  cat("AutoMLR binary cohort intersection report\n")
  cat(strrep("-", 48), "\n", sep = "")
  cat(sprintf("Cohorts: %d (%s)\n",
              nrow(s), paste(s$cohort, collapse = ", ")))
  print(s, row.names = FALSE)
  cat("\n")
  cat(sprintf("Shared numeric features: %d\n", length(input$shared_features)))
  cat(sprintf("Dropped / non-shared / non-numeric features: %d\n",
              length(input$dropped_features)))
  invisible(input)
}

#' Print method for `automlr_binary_input`.
#' @param x An `automlr_binary_input` object.
#' @param ... Ignored.
#' @export
#' @noRd
print.automlr_binary_input <- function(x, ...) {
  cat("<automlr_binary_input>\n")
  cat(sprintf("  cohorts: %d; shared features: %d; dropped features: %d\n",
              length(x$cohorts),
              length(x$shared_features),
              length(x$dropped_features)))
  invisible(x)
}

#' Extract modeling matrices from prepared binary input.
#'
#' Converts an object returned by `prepare_binary_cohort_input()` into the `X`,
#' `y`, and cohort-label objects used by lower-level binary functions such as
#' `evaluate_binary_algorithm_loocv()`, `evaluate_binary_algorithms_loocv()`,
#' and `evaluate_binary_combinations()`.
#'
#' @param input An object returned by `prepare_binary_cohort_input()`.
#' @return A list with components `X` (numeric feature matrix), `y` (0/1
#'   outcome), `stability_groups` (cohort labels aligned to rows), `cohort`
#'   (alias of `stability_groups`), and `data` (combined modeling data frame).
#' @export
automlr_input_to_binary_xy <- function(input) {
  .automlr_input_to_binary_xy(input)
}

.automlr_input_to_binary_xy <- function(input) {
  stopifnot(inherits(input, "automlr_binary_input"))
  outcome_col <- input$meta$outcome
  features <- input$shared_features
  if (length(features) == 0L) {
    stop("No shared features are available in `automlr_binary_input`.",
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
  y <- as.integer(data[[outcome_col]])

  list(
    X = X,
    y = y,
    stability_groups = data$.automlr_cohort,
    cohort = data$.automlr_cohort,
    data = data
  )
}
