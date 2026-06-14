#' Recommend a survival C-index cutoff from candidate model results.
#'
#' Uses the finite leave-one-out cross-validation concordance index (C-index)
#' values in a survival candidate summary and returns the requested quantile as
#' a threshold for `"threshold"` strategy model selection.
#'
#' @param loocv_set An object returned by `evaluate_algorithms_loocv()`, or a
#'   data frame containing a numeric `cindex` column.
#' @param auto_quantile Numeric quantile in `[0, 1]`. Larger values are more
#'   selective; `0.50` uses the median candidate C-index.
#' @param minimum Lower bound for the returned threshold. Defaults to `0.5` so
#'   models below random concordance are not automatically accepted.
#' @return A numeric scalar giving the recommended minimum C-index.
#' @export
recommend_surv_cindex_threshold <- function(loocv_set,
                                            auto_quantile = 0.50,
                                            minimum = 0.50) {
  values <- .automlr_metric_values(loocv_set, "cindex", "loocv_set")
  .automlr_quantile_threshold(values, auto_quantile = auto_quantile,
                              minimum = minimum)
}

#' Recommend a binary AUC cutoff from candidate model results.
#'
#' Uses the finite receiver operating characteristic area under the curve (AUC)
#' values in a binary candidate summary and returns the requested quantile as a
#' threshold for `"threshold"` strategy model selection.
#'
#' @param loocv_set An object returned by `evaluate_binary_algorithms_loocv()`,
#'   or a data frame containing a numeric `auc` column.
#' @param auto_quantile Numeric quantile in `[0, 1]`. Larger values are more
#'   selective; `0.50` uses the median candidate AUC.
#' @param minimum Lower bound for the returned threshold. Defaults to `0.5`.
#' @return A numeric scalar giving the recommended minimum AUC.
#' @export
recommend_binary_auc_threshold <- function(loocv_set,
                                           auto_quantile = 0.50,
                                           minimum = 0.50) {
  values <- .automlr_metric_values(loocv_set, "auc", "loocv_set")
  .automlr_quantile_threshold(values, auto_quantile = auto_quantile,
                              minimum = minimum)
}

#' Recommend a continuous R-squared cutoff from candidate model results.
#'
#' Uses finite out-of-fold R-squared values and returns the requested quantile
#' as a threshold for `"threshold"` strategy model selection.
#'
#' @param resample_set An object returned by `evaluate_continuous_algorithms()`,
#'   or a data frame containing a numeric `r2` column.
#' @param auto_quantile Numeric quantile in `[0, 1]`. Larger values are more
#'   selective; `0.50` uses the median candidate R-squared.
#' @param minimum Lower bound for the returned threshold. Defaults to `0`.
#' @return A numeric scalar giving the recommended minimum R-squared.
#' @export
recommend_continuous_r2_threshold <- function(resample_set,
                                              auto_quantile = 0.50,
                                              minimum = 0) {
  values <- .automlr_metric_values(resample_set, "r2", "resample_set")
  .automlr_quantile_threshold(values, auto_quantile = auto_quantile,
                              minimum = minimum)
}

#' Recommend an ordinal kappa cutoff from candidate model results.
#'
#' Uses finite out-of-fold quadratic weighted kappa values and returns the
#' requested quantile as a threshold for `"threshold"` strategy model selection.
#'
#' @param resample_set An object returned by `evaluate_ordinal_algorithms()`, or
#'   a data frame containing a numeric `qwk` column.
#' @param auto_quantile Numeric quantile in `[0, 1]`. Larger values are more
#'   selective; `0.50` uses the median candidate kappa.
#' @param minimum Lower bound for the returned threshold. Defaults to `0`.
#' @return A numeric scalar giving the recommended minimum quadratic weighted
#'   kappa.
#' @export
recommend_ordinal_qwk_threshold <- function(resample_set,
                                            auto_quantile = 0.50,
                                            minimum = 0) {
  values <- .automlr_metric_values(resample_set, "qwk", "resample_set")
  .automlr_quantile_threshold(values, auto_quantile = auto_quantile,
                              minimum = minimum)
}

.automlr_metric_values <- function(object, metric, object_name) {
  tab <- if (is.data.frame(object)) object else object$summary
  if (!is.data.frame(tab)) {
    stop(sprintf("`%s` must be a data frame or contain a `summary` data frame.",
                 object_name),
         call. = FALSE)
  }
  if (!metric %in% names(tab)) {
    stop(sprintf("`%s` must contain a `%s` column.", object_name, metric),
         call. = FALSE)
  }
  as.numeric(tab[[metric]])
}

.automlr_validate_auto_quantile <- function(auto_quantile) {
  if (!is.numeric(auto_quantile) || length(auto_quantile) != 1L ||
      !is.finite(auto_quantile) || auto_quantile < 0 || auto_quantile > 1) {
    stop("`auto_quantile` must be a finite numeric scalar in [0, 1].",
         call. = FALSE)
  }
  as.numeric(auto_quantile)
}

.automlr_quantile_threshold <- function(values, auto_quantile = 0.50,
                                        minimum = -Inf) {
  auto_quantile <- .automlr_validate_auto_quantile(auto_quantile)
  values <- as.numeric(values)
  finite <- is.finite(values)
  if (!any(finite)) {
    return(NA_real_)
  }
  threshold <- as.numeric(stats::quantile(values[finite],
                                          probs = auto_quantile,
                                          na.rm = TRUE,
                                          names = FALSE,
                                          type = 7))
  if (is.finite(minimum)) {
    threshold <- max(threshold, as.numeric(minimum))
  }
  threshold
}

.automlr_threshold_info <- function(metric, method, threshold, auto_quantile,
                                    fallback_to_best = FALSE) {
  list(
    metric = metric,
    method = method,
    threshold = as.numeric(threshold),
    auto_quantile = if (is.null(auto_quantile)) NA_real_ else as.numeric(auto_quantile),
    fallback_to_best = isTRUE(fallback_to_best)
  )
}
