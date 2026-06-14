#' Default parameters for AutoMLR ordinal-outcome workflows.
#'
#' @param seed Base random seed.
#' @param algorithms Character vector of ordinal algorithm keys.
#' @param resampling Resampling scheme.
#' @param k_folds Number of folds for k-fold CV.
#' @param repeats Number of repeats for repeated k-fold CV.
#' @param min_qwk_accept Minimum quadratic weighted kappa for threshold strategy.
#' @param auto_min_qwk Logical. If `TRUE` and `fit_ordinal_ensemble()` uses
#'   `strategy = "threshold"`, replace `min_qwk_accept` with a recommended
#'   cutoff computed from candidate-model kappa values.
#' @param auto_quantile Quantile used when an automatic threshold is requested.
#'   `0.50` uses the median candidate metric; larger values are more selective.
#' @param missing_fraction_cutoff Drop features above this missing fraction.
#' @param screen_by_variance Logical, drop zero / low-variance features.
#' @param variance_quantile_cutoff Optional lower variance quantile to drop.
#' @param standardize_features Logical, center and scale features.
#' @param n_cores Integer, number of fold workers.
#' @param verbose Logical, print progress.
#' @return A named list.
#' @export
ordinalmlr_parameters <- function(
  seed = 123L,
  algorithms = NULL,
  resampling = "loocv",
  k_folds = 5L,
  repeats = 1L,
  min_qwk_accept = 0,
  auto_min_qwk = FALSE,
  auto_quantile = 0.50,
  missing_fraction_cutoff = 0.20,
  screen_by_variance = TRUE,
  variance_quantile_cutoff = 0,
  standardize_features = FALSE,
  n_cores = 1L,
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
  algorithms <- algorithms %||% list_ordinal_algorithms()
  list(seed = as.integer(seed), algorithms = algorithms,
       resampling = resampling, k_folds = as.integer(k_folds),
       repeats = as.integer(repeats), min_qwk_accept = as.numeric(min_qwk_accept),
       auto_min_qwk = isTRUE(auto_min_qwk), auto_quantile = auto_quantile,
       missing_fraction_cutoff = as.numeric(missing_fraction_cutoff),
       screen_by_variance = isTRUE(screen_by_variance),
       variance_quantile_cutoff = as.numeric(variance_quantile_cutoff),
       standardize_features = isTRUE(standardize_features),
       n_cores = max(1L, as.integer(n_cores)),
       verbose = isTRUE(verbose))
}

#' Return the ordinal-outcome algorithm registry.
#' @return A named list of algorithm specs.
#' @export
get_ordinal_registry <- function() get_continuous_registry()

#' List supported ordinal-outcome algorithms.
#' @return Character vector of algorithm keys.
#' @export
list_ordinal_algorithms <- function() list_continuous_algorithms()
