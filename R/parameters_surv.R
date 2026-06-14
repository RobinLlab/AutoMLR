#' Default parameters for AutoMLR survival pipeline.
#'
#' Returns a flat list of knobs consumed by data preparation, feature
#' screening, model fitting, and evaluation.
#'
#' @param seed Base random seed.
#' @param screen_by_univariate_cox Logical, run univariate Cox p-value screen.
#' @param univariate_cox_p_cutoff P-value cutoff for the univariate Cox screen.
#' @param screen_by_variance Logical, drop low-variance features.
#' @param variance_quantile_cutoff Drop features with variance below this
#'   quantile of all feature variances (e.g. 0.1 = drop bottom 10%).
#' @param loocv Logical, use LOOCV during model selection (V1 evaluation
#'   protocol; paper 1 recipe).
#' @param min_cindex_accept Minimum LOOCV C-index to accept a model.
#' @param auto_min_cindex Logical. If `TRUE` and `fit_surv_ensemble()` uses
#'   `strategy = "threshold"`, replace `min_cindex_accept` with a recommended
#'   cutoff computed from candidate-model LOOCV C-index values.
#' @param auto_quantile Quantile used when an automatic threshold is requested.
#'   `0.50` uses the median candidate metric; larger values are more selective.
#' @param eval_times Vector of time points (same unit as `time` column) at
#'   which to compute time-dependent AUC. Default ~1-, 3-, 5-year style.
#' @param time_unit Time unit for survival time and `eval_times`, one of
#'   `"auto"`, `"days"`, `"months"`, or `"years"`. `"auto"` infers the unit
#'   from the observed follow-up scale for plot labels only.
#' @param algorithms Character vector of algorithm keys to run; default = all
#'   10 in `list_surv_algorithms()`.
#' @param surv_svm_resampling Resampling method for survival support vector
#'   machine candidates. The default `"kfold"` avoids known single-row
#'   prediction failures from `survivalsvm` during LOOCV. Set `"loocv"` to use
#'   leave-one-out evaluation for this model as well.
#' @param surv_svm_k_folds Number of folds used when `surv_svm_resampling =
#'   "kfold"`.
#' @param n_cores Integer, workers for parallel execution. `1` = sequential.
#' @param stability_resamples Integer, number of repeated subsamples used for
#'   optional stability diagnostics. `0` disables resampling.
#' @param stability_fraction Fraction of samples used in each stability
#'   subsample.
#' @param stability_weight Non-negative penalty multiplier used only when a
#'   stability-weighted ranking or weight method is explicitly requested.
#' @param verbose Logical, print progress messages.
#'
#' @return A named list.
#' @export
automlr_parameters <- function(
  seed = 123L,
  screen_by_univariate_cox = TRUE,
  univariate_cox_p_cutoff = 0.05,
  screen_by_variance = TRUE,
  variance_quantile_cutoff = 0.10,
  loocv = TRUE,
  min_cindex_accept = 0.60,
  auto_min_cindex = FALSE,
  auto_quantile = 0.50,
  eval_times = c(365, 1095, 1825),
  time_unit = c("auto", "days", "months", "years"),
  algorithms = NULL,
  surv_svm_resampling = c("kfold", "loocv"),
  surv_svm_k_folds = 5L,
  n_cores = 1L,
  stability_resamples = 0L,
  stability_fraction = 0.80,
  stability_weight = 0.10,
  verbose = TRUE
) {
  time_unit <- match.arg(time_unit)
  surv_svm_resampling <- match.arg(surv_svm_resampling)
  if (!is.numeric(seed) || length(seed) != 1)
    stop("`seed` must be a length-1 integer.")
  if (univariate_cox_p_cutoff <= 0 || univariate_cox_p_cutoff >= 1)
    stop("`univariate_cox_p_cutoff` must lie in (0, 1).")
  if (variance_quantile_cutoff < 0 || variance_quantile_cutoff >= 1)
    stop("`variance_quantile_cutoff` must lie in [0, 1).")
  if (min_cindex_accept < 0.5 || min_cindex_accept >= 1)
    stop("`min_cindex_accept` must lie in [0.5, 1).")
  auto_quantile <- .automlr_validate_auto_quantile(auto_quantile)
  if (!is.numeric(eval_times) || any(eval_times <= 0))
    stop("`eval_times` must be positive numeric.")
  if (stability_resamples < 0)
    stop("`stability_resamples` must be non-negative.")
  if (stability_fraction <= 0 || stability_fraction > 1)
    stop("`stability_fraction` must lie in (0, 1].")
  if (stability_weight < 0)
    stop("`stability_weight` must be non-negative.")
  if (surv_svm_k_folds < 2)
    stop("`surv_svm_k_folds` must be at least 2.")

  algorithms <- algorithms %||% list_surv_algorithms()

  list(
    seed = as.integer(seed),
    screen_by_univariate_cox = isTRUE(screen_by_univariate_cox),
    univariate_cox_p_cutoff = univariate_cox_p_cutoff,
    screen_by_variance = isTRUE(screen_by_variance),
    variance_quantile_cutoff = variance_quantile_cutoff,
    loocv = isTRUE(loocv),
    min_cindex_accept = min_cindex_accept,
    auto_min_cindex = isTRUE(auto_min_cindex),
    auto_quantile = auto_quantile,
    eval_times = sort(unique(as.numeric(eval_times))),
    time_unit = time_unit,
    algorithms = algorithms,
    surv_svm_resampling = surv_svm_resampling,
    surv_svm_k_folds = as.integer(surv_svm_k_folds),
    n_cores = max(1L, as.integer(n_cores)),
    stability_resamples = as.integer(stability_resamples),
    stability_fraction = as.numeric(stability_fraction),
    stability_weight = as.numeric(stability_weight),
    verbose = isTRUE(verbose)
  )
}
