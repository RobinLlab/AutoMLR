#' Default parameters for AutoMLR continuous-outcome workflows.
#'
#' @param seed Base random seed.
#' @param algorithms Character vector of continuous algorithm keys.
#' @param resampling Resampling scheme: `"loocv"`, `"kfold"`, or
#'   `"repeated_kfold"`.
#' @param k_folds Number of folds for k-fold CV.
#' @param repeats Number of repeats for repeated k-fold CV.
#' @param min_r2_accept Minimum R-squared accepted by threshold-style selection.
#' @param auto_min_r2 Logical. If `TRUE` and `fit_continuous_ensemble()` uses
#'   `strategy = "threshold"`, replace `min_r2_accept` with a recommended
#'   cutoff computed from candidate-model R-squared values.
#' @param auto_quantile Quantile used when an automatic threshold is requested.
#'   `0.50` uses the median candidate metric; larger values are more selective.
#' @param missing_fraction_cutoff Drop features above this missing fraction.
#' @param screen_by_variance Logical, drop zero / low-variance features.
#' @param variance_quantile_cutoff Optional lower variance quantile to drop.
#' @param standardize_features Logical, center and scale features.
#' @param n_cores Integer, number of fold workers.
#' @param stability_resamples Number of optional stability subsamples.
#' @param stability_fraction Fraction of samples in each stability subsample.
#' @param stability_weight Penalty multiplier for stability-aware ranking.
#' @param verbose Logical, print progress.
#' @return A named list.
#' @export
continuousmlr_parameters <- function(
  seed = 123L,
  algorithms = NULL,
  resampling = "loocv",
  k_folds = 5L,
  repeats = 1L,
  min_r2_accept = 0,
  auto_min_r2 = FALSE,
  auto_quantile = 0.50,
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
  resampling <- match.arg(resampling, c("loocv", "kfold", "repeated_kfold"))
  if (k_folds < 2) stop("`k_folds` must be at least 2.", call. = FALSE)
  if (repeats < 1) stop("`repeats` must be at least 1.", call. = FALSE)
  if (missing_fraction_cutoff < 0 || missing_fraction_cutoff > 1) {
    stop("`missing_fraction_cutoff` must lie in [0, 1].", call. = FALSE)
  }
  if (variance_quantile_cutoff < 0 || variance_quantile_cutoff >= 1) {
    stop("`variance_quantile_cutoff` must lie in [0, 1).", call. = FALSE)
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
  algorithms <- algorithms %||% list_continuous_algorithms()
  list(
    seed = as.integer(seed),
    algorithms = algorithms,
    resampling = resampling,
    k_folds = as.integer(k_folds),
    repeats = as.integer(repeats),
    min_r2_accept = as.numeric(min_r2_accept),
    auto_min_r2 = isTRUE(auto_min_r2),
    auto_quantile = auto_quantile,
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
