#' Default parameters for AutoMLR binary-classification workflows.
#'
#' The binary workflow mirrors the survival workflow, but uses cross-validated
#' ROC AUC as the primary selection metric and keeps PR-AUC, threshold metrics,
#' calibration, and cohort stability as diagnostics.
#'
#' @param seed Base random seed.
#' @param algorithms Character vector of binary algorithm keys. Defaults to all
#'   entries returned by `list_binary_algorithms()`.
#' @param loocv Logical, use leave-one-out cross-validation.
#' @param resampling Resampling scheme: `"loocv"`, `"kfold"`, or
#'   `"repeated_kfold"`.
#' @param k_folds Number of folds when `resampling` uses k-fold CV.
#' @param repeats Number of repeats for repeated k-fold CV.
#' @param min_auc_accept Minimum AUC accepted by threshold-style selection.
#' @param auto_min_auc Logical. If `TRUE` and `fit_binary_ensemble()` uses
#'   `strategy = "threshold"`, replace `min_auc_accept` with a recommended
#'   cutoff computed from candidate-model AUC values.
#' @param auto_quantile Quantile used when an automatic threshold is requested.
#'   `0.50` uses the median candidate metric; larger values are more selective.
#' @param positive_class Positive-class label used during data preparation.
#' @param threshold_methods Threshold summaries to export. Supported values are
#'   `"youden"` and `"fixed_0.5"`.
#' @param missing_fraction_cutoff Drop features with missing fraction above
#'   this cutoff before modeling.
#' @param screen_by_variance Logical, drop zero / low-variance features.
#' @param variance_quantile_cutoff Optional lower variance quantile to drop.
#' @param standardize_features Logical, center and scale features before
#'   modeling.
#' @param n_cores Integer, number of fold workers. `1` is sequential.
#' @param stability_resamples Number of optional stability subsamples.
#' @param stability_fraction Fraction of samples in each stability subsample.
#' @param stability_weight Penalty multiplier for stability-weighted ranking.
#' @param verbose Logical, print progress.
#' @return A named list.
#' @export
binarymlr_parameters <- function(
  seed = 123L,
  algorithms = NULL,
  loocv = TRUE,
  resampling = NULL,
  k_folds = 5L,
  repeats = 1L,
  min_auc_accept = 0.60,
  auto_min_auc = FALSE,
  auto_quantile = 0.50,
  positive_class = 1,
  threshold_methods = c("youden", "fixed_0.5"),
  missing_fraction_cutoff = 0.20,
  screen_by_variance = TRUE,
  variance_quantile_cutoff = 0,
  standardize_features = FALSE,
  n_cores = 1L,
  stability_resamples = 0L,
  stability_fraction = 0.80,
  stability_weight = 0.10,
  verbose = TRUE
) {
  if (!is.numeric(seed) || length(seed) != 1L) {
    stop("`seed` must be a length-1 integer.", call. = FALSE)
  }
  if (min_auc_accept < 0.5 || min_auc_accept >= 1) {
    stop("`min_auc_accept` must lie in [0.5, 1).", call. = FALSE)
  }
  auto_quantile <- .automlr_validate_auto_quantile(auto_quantile)
  if (stability_resamples < 0) {
    stop("`stability_resamples` must be non-negative.", call. = FALSE)
  }
  if (stability_fraction <= 0 || stability_fraction > 1) {
    stop("`stability_fraction` must lie in (0, 1].", call. = FALSE)
  }
  if (stability_weight < 0) {
    stop("`stability_weight` must be non-negative.", call. = FALSE)
  }
  resampling <- resampling %||% if (isTRUE(loocv)) "loocv" else "kfold"
  resampling <- match.arg(resampling, c("loocv", "kfold", "repeated_kfold"))
  if (k_folds < 2) {
    stop("`k_folds` must be at least 2.", call. = FALSE)
  }
  if (repeats < 1) {
    stop("`repeats` must be at least 1.", call. = FALSE)
  }
  if (missing_fraction_cutoff < 0 || missing_fraction_cutoff > 1) {
    stop("`missing_fraction_cutoff` must lie in [0, 1].", call. = FALSE)
  }
  if (variance_quantile_cutoff < 0 || variance_quantile_cutoff >= 1) {
    stop("`variance_quantile_cutoff` must lie in [0, 1).", call. = FALSE)
  }
  allowed_thresholds <- c("youden", "fixed_0.5")
  unknown_thresholds <- setdiff(threshold_methods, allowed_thresholds)
  if (length(unknown_thresholds) > 0L) {
    stop(sprintf("Unknown threshold method(s): %s",
                 paste(unknown_thresholds, collapse = ", ")),
         call. = FALSE)
  }

  algorithms <- algorithms %||% list_binary_algorithms()
  list(
    seed = as.integer(seed),
    algorithms = algorithms,
    loocv = isTRUE(loocv),
    resampling = resampling,
    k_folds = as.integer(k_folds),
    repeats = as.integer(repeats),
    min_auc_accept = as.numeric(min_auc_accept),
    auto_min_auc = isTRUE(auto_min_auc),
    auto_quantile = auto_quantile,
    positive_class = positive_class,
    threshold_methods = unique(threshold_methods),
    missing_fraction_cutoff = as.numeric(missing_fraction_cutoff),
    screen_by_variance = isTRUE(screen_by_variance),
    variance_quantile_cutoff = as.numeric(variance_quantile_cutoff),
    standardize_features = isTRUE(standardize_features),
    n_cores = max(1L, as.integer(n_cores)),
    stability_resamples = as.integer(stability_resamples),
    stability_fraction = as.numeric(stability_fraction),
    stability_weight = as.numeric(stability_weight),
    verbose = isTRUE(verbose)
  )
}
