#' List ordinal-outcome model variants.
#' @param params Output of `ordinalmlr_parameters()`.
#' @param algorithms Ordinal algorithm keys.
#' @return A data.frame of concrete model variants.
#' @export
list_ordinal_model_variants <- function(params = ordinalmlr_parameters(),
                                        algorithms = params$algorithms) {
  .expand_continuous_model_variants(params = params, algorithms = algorithms)
}

#' Count ordinal model combinations without fitting.
#' @param params Output of `ordinalmlr_parameters()`.
#' @param algorithms Ordinal algorithm keys.
#' @param min_size Minimum combination size.
#' @param max_size Maximum combination size.
#' @param allow_same_algorithm Logical.
#' @return A list with candidate and combination counts.
#' @export
count_ordinal_combinations <- function(params = ordinalmlr_parameters(),
                                       algorithms = params$algorithms,
                                       min_size = 1L,
                                       max_size = 2L,
                                       allow_same_algorithm = FALSE) {
  count_continuous_combinations(params = params, algorithms = algorithms,
                                min_size = min_size, max_size = max_size,
                                allow_same_algorithm = allow_same_algorithm)
}

.ordinal_combo_weights <- function(keys, resample_set,
                                   weight_method = c("qwk", "equal", "inverse_mae")) {
  weight_method <- match.arg(weight_method)
  if (weight_method == "equal") weights <- rep(1, length(keys)) else {
    tab <- resample_set$summary
    rows <- tab[match(keys, tab$candidate_key), , drop = FALSE]
    if (weight_method == "inverse_mae") {
      weights <- 1 / pmax(rows$class_mae, .Machine$double.eps)
    } else {
      weights <- pmax(rows$qwk, 0)
    }
    if (!any(is.finite(weights) & weights > 0)) weights <- rep(1, length(keys))
  }
  weights[!is.finite(weights)] <- 0
  if (!any(weights > 0)) weights <- rep(1, length(keys))
  weights <- weights / sum(weights)
  names(weights) <- keys
  weights
}

.score_matrix_from_ordinal <- function(resample_set) {
  tab <- resample_set$summary
  keep <- tab$candidate_key[is.finite(tab$qwk)]
  if (length(keep) == 0L) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  score_mat <- vapply(keep, function(candidate_key) {
    as.numeric(resample_set$results[[candidate_key]]$pred)
  }, numeric(length(resample_set$results[[keep[1L]]]$pred)))
  if (is.null(dim(score_mat))) {
    score_mat <- matrix(score_mat, ncol = 1L, dimnames = list(NULL, keep))
  }
  score_mat
}

#' Evaluate all-subset ordinal score combinations.
#' @param resample_set Output of `evaluate_ordinal_algorithms()`.
#' @param y Ordinal integer outcome codes.
#' @param min_size Minimum member count.
#' @param max_size Maximum member count.
#' @param weight_method One of `"qwk"`, `"equal"`, or `"inverse_mae"`.
#' @param allow_same_algorithm Logical.
#' @param rank_by Ranking method.
#' @param top_n Number of rows to keep.
#' @return A list of class `"automlr_ordinal_combination_set"`.
#' @export
evaluate_ordinal_combinations <- function(resample_set, y,
                                          min_size = 1L,
                                          max_size = 2L,
                                          weight_method = c("qwk", "equal", "inverse_mae"),
                                          allow_same_algorithm = FALSE,
                                          rank_by = c("qwk", "class_mae"),
                                          top_n = 50L) {
  stopifnot(inherits(resample_set, "automlr_ordinal_resample_set"))
  y <- .ordinal_validate_y(y)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  score_mat <- .score_matrix_from_ordinal(resample_set)
  if (ncol(score_mat) == 0L) stop("No eligible ordinal scores.", call. = FALSE)
  min_size <- max(1L, as.integer(min_size))
  max_size <- min(as.integer(max_size), ncol(score_mat))
  combos <- unlist(lapply(seq.int(min_size, max_size), function(k) {
    utils::combn(colnames(score_mat), k, simplify = FALSE)
  }), recursive = FALSE)
  if (!isTRUE(allow_same_algorithm)) {
    algo_map <- resample_set$summary$algo_key
    names(algo_map) <- resample_set$summary$candidate_key
    combos <- combos[vapply(combos, function(keys) {
      !anyDuplicated(algo_map[keys])
    }, logical(1))]
  }
  rows <- lapply(combos, function(keys) {
    weights <- .ordinal_combo_weights(keys, resample_set, weight_method)
    score <- as.numeric(score_mat[, keys, drop = FALSE] %*% weights[keys])
    met <- .ordinal_metrics(y, score, max(y))
    data.frame(
      combination_key = paste(keys, collapse = "+"),
      algorithms = paste(keys, collapse = "|"),
      n_models = length(keys), weight_method = weight_method,
      qwk = met["qwk"], accuracy = met["accuracy"],
      balanced_accuracy = met["balanced_accuracy"],
      class_mae = met["class_mae"], score_rmse = met["score_rmse"],
      spearman = met["spearman"], n_complete = met["n_complete"],
      weights = paste(sprintf("%s=%.4f", names(weights), weights), collapse = "|"),
      stringsAsFactors = FALSE
    )
  })
  summary <- do.call(rbind, rows)
  summary$selection_score <- if (rank_by == "class_mae") -summary$class_mae else summary$qwk
  summary <- summary[order(-summary$selection_score, -summary$qwk,
                           summary$class_mae, summary$n_models,
                           summary$combination_key, na.last = TRUE), ]
  if (!is.null(top_n) && is.finite(top_n)) summary <- utils::head(summary, as.integer(top_n))
  row.names(summary) <- NULL
  structure(list(summary = summary, score_matrix = score_mat,
                 resample_set = resample_set, n_candidates = ncol(score_mat),
                 n_evaluated = length(combos), weight_method = weight_method,
                 rank_by = rank_by),
            class = "automlr_ordinal_combination_set")
}

#' Fit an ordinal-outcome ensemble.
#' @param X Feature matrix, or an `"automlr_ordinal_input"` object.
#' @param y Ordinal integer outcome codes. Leave `NULL` when `X` is an input object.
#' @param params Output of `ordinalmlr_parameters()`.
#' @param algorithms Ordinal algorithm keys.
#' @param min_qwk Minimum quadratic weighted kappa for threshold strategy.
#' @param auto_min_qwk Logical. If `TRUE`, compute `min_qwk` from the candidate
#'   kappa distribution using `auto_quantile`.
#' @param auto_quantile Quantile used for automatic threshold selection.
#' @param strategy `"best_subset"` or `"threshold"`.
#' @param min_models Minimum combination size.
#' @param max_models Maximum combination size.
#' @param weight_method One of `"qwk"`, `"equal"`, or `"inverse_mae"`.
#' @param allow_same_algorithm Logical.
#' @param rank_by Ranking method.
#' @param verbose Logical.
#' @return An object of class `"automlr_ordinal_ensemble"`.
#' @export
fit_ordinal_ensemble <- function(X, y = NULL,
                                 params = ordinalmlr_parameters(),
                                 algorithms = params$algorithms,
                                 min_qwk = params$min_qwk_accept,
                                 auto_min_qwk = params$auto_min_qwk %||% FALSE,
                                 auto_quantile = params$auto_quantile %||% 0.50,
                                 strategy = c("best_subset", "threshold"),
                                 min_models = 1L,
                                 max_models = 2L,
                                 weight_method = c("qwk", "equal", "inverse_mae"),
                                 allow_same_algorithm = FALSE,
                                 rank_by = c("qwk", "class_mae"),
                                 verbose = params$verbose) {
  strategy <- match.arg(strategy)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  input_meta <- NULL
  sample_ids <- NULL
  stability_groups <- NULL
  outcome_levels <- NULL
  if (inherits(X, "automlr_ordinal_input")) {
    if (!is.null(y)) stop("`y` must be NULL when `X` is an input object.", call. = FALSE)
    input_xy <- automlr_input_to_ordinal_xy(X)
    stability_groups <- input_xy$stability_groups
    outcome_levels <- X$levels
    if (!is.null(X$meta$id) && X$meta$id %in% names(input_xy$data)) {
      sample_ids <- as.character(input_xy$data[[X$meta$id]])
    }
    input_meta <- list(source = "automlr_ordinal_input", cohorts = names(X$cohorts),
                       cohort_summary = X$summary, n_samples = nrow(input_xy$X),
                       n_features = ncol(input_xy$X),
                       n_dropped_features = length(X$dropped_features),
                       outcome_levels = X$levels)
    X <- input_xy$X
    y <- input_xy$y
  }
  if (is.null(y)) stop("`y` must be provided unless `X` is an input object.", call. = FALSE)
  X <- as.matrix(X)
  y <- .ordinal_validate_y(y)
  n_levels <- max(y)
  if (is.null(outcome_levels)) outcome_levels <- as.character(seq_len(n_levels))
  if (is.null(sample_ids)) {
    sample_ids <- rownames(X)
    if (is.null(sample_ids) || any(!nzchar(sample_ids))) sample_ids <- as.character(seq_len(nrow(X)))
  }
  prep <- .binary_preprocess_fit(X, params = params)
  X <- prep$X
  eval <- evaluate_ordinal_algorithms(X, y, params = params,
                                      algorithms = algorithms,
                                      verbose = verbose)
  tab <- eval$summary
  finite <- is.finite(tab$qwk)
  if (!any(finite)) stop("No ordinal candidate produced finite OOF metrics.", call. = FALSE)
  selection_threshold <- .automlr_threshold_info(
    metric = "qwk", method = "not_used", threshold = NA_real_,
    auto_quantile = NULL
  )
  if (strategy == "best_subset") {
    combination_eval <- evaluate_ordinal_combinations(
      eval, y, min_size = min_models, max_size = max_models,
      weight_method = weight_method, allow_same_algorithm = allow_same_algorithm,
      rank_by = rank_by, top_n = Inf
    )
    best <- combination_eval$summary[1L, , drop = FALSE]
    selected <- strsplit(best$algorithms, "|", fixed = TRUE)[[1L]]
    weights <- .ordinal_combo_weights(selected, eval, weight_method)
  } else {
    threshold_method <- "fixed"
    threshold_quantile <- NULL
    if (isTRUE(auto_min_qwk)) {
      min_qwk <- recommend_ordinal_qwk_threshold(
        tab, auto_quantile = auto_quantile, minimum = 0
      )
      threshold_method <- "quantile"
      threshold_quantile <- auto_quantile
      if (isTRUE(verbose)) {
        log_message(sprintf("Auto-selected min_qwk = %.3f (quantile %.2f)",
                            min_qwk, auto_quantile))
      }
    }
    selected <- tab$candidate_key[finite & tab$qwk >= min_qwk]
    fallback_to_best <- length(selected) == 0L
    if (fallback_to_best) {
      selected <- tab$candidate_key[which.max(ifelse(finite, tab$qwk, -Inf))]
    }
    selection_threshold <- .automlr_threshold_info(
      metric = "qwk", method = threshold_method, threshold = min_qwk,
      auto_quantile = threshold_quantile,
      fallback_to_best = fallback_to_best
    )
    weights <- .ordinal_combo_weights(selected, eval, weight_method)
    score_mat <- .score_matrix_from_ordinal(eval)
    oof_score_tmp <- as.numeric(score_mat[, selected, drop = FALSE] %*% weights[selected])
    met <- .ordinal_metrics(y, oof_score_tmp, n_levels)
    combination_eval <- structure(
      list(summary = data.frame(
        combination_key = paste(selected, collapse = "+"),
        algorithms = paste(selected, collapse = "|"),
        n_models = length(selected), weight_method = weight_method,
        qwk = met["qwk"], accuracy = met["accuracy"],
        balanced_accuracy = met["balanced_accuracy"],
        class_mae = met["class_mae"], score_rmse = met["score_rmse"],
        spearman = met["spearman"], n_complete = met["n_complete"],
        weights = paste(sprintf("%s=%.4f", names(weights), weights), collapse = "|"),
        selection_score = if (rank_by == "class_mae") -met["class_mae"] else met["qwk"],
        stringsAsFactors = FALSE
      ), score_matrix = score_mat, resample_set = eval,
      n_candidates = ncol(score_mat), n_evaluated = 1L,
      weight_method = weight_method, rank_by = rank_by),
      class = "automlr_ordinal_combination_set")
  }
  reg <- get_continuous_registry()
  variants <- eval$variants
  models <- lapply(selected, function(candidate_key) {
    row <- variants[match(candidate_key, variants$candidate_key), , drop = FALSE]
    spec <- reg[[row$algo_key]]
    hparam <- .continuous_variant_hparam(variants, match(candidate_key, variants$candidate_key),
                                         reg, params)
    if (isTRUE(verbose)) log_message(sprintf("Fitting ordinal member %s", candidate_key))
    list(candidate_key = candidate_key, algo_key = row$algo_key,
         spec = spec, model = spec$fit(X, as.numeric(y), hparam),
         hparam = hparam)
  })
  names(models) <- selected
  train_member_score <- vapply(selected, function(candidate_key) {
    member <- models[[candidate_key]]
    as.numeric(member$spec$predict(member$model, X))
  }, numeric(nrow(X)))
  if (is.null(dim(train_member_score))) {
    train_member_score <- matrix(train_member_score, ncol = 1L,
                                 dimnames = list(NULL, selected))
  }
  train_score <- as.numeric(train_member_score %*% weights[colnames(train_member_score)])
  oof_mat <- .score_matrix_from_ordinal(eval)
  oof_score <- as.numeric(oof_mat[, selected, drop = FALSE] %*% weights[selected])
  structure(
    list(models = models, weights = weights, selected_candidates = selected,
         selected_algorithms = unique(vapply(models, `[[`, character(1), "algo_key")),
         evaluation = eval, combination_evaluation = combination_eval,
         selection_threshold = selection_threshold,
         strategy = strategy, weight_method = weight_method, rank_by = rank_by,
         outcome_levels = outcome_levels,
         training = list(X = X, y = y, stability_groups = stability_groups,
                         sample_id = sample_ids, score = train_score,
                         oof_score = oof_score,
                         class = .ordinal_score_to_class(train_score, n_levels),
                         oof_class = .ordinal_score_to_class(oof_score, n_levels),
                         member_score = train_member_score),
         feature_names = colnames(X), preprocessing = prep$preprocessor,
         preprocessing_audit = prep$audit, input = input_meta, params = params),
    class = "automlr_ordinal_ensemble")
}

.ordinal_predict_score_processed <- function(object, X) {
  X <- as.matrix(X)
  score_mat <- vapply(names(object$models), function(candidate_key) {
    member <- object$models[[candidate_key]]
    as.numeric(member$spec$predict(member$model, X))
  }, numeric(nrow(X)))
  if (is.null(dim(score_mat))) {
    score_mat <- matrix(score_mat, ncol = 1L,
                        dimnames = list(NULL, names(object$models)))
  }
  as.numeric(score_mat %*% object$weights[colnames(score_mat)])
}

#' Predict ordinal ensemble scores or classes.
#' @param object Object returned by `fit_ordinal_ensemble()`.
#' @param newX Feature matrix.
#' @param type `"score"`, `"code"`, or `"class"`.
#' @param ... Ignored.
#' @return Numeric scores/codes or class labels.
#' @export
predict.automlr_ordinal_ensemble <- function(object, newX,
                                             type = c("score", "code", "class"),
                                             ...) {
  stopifnot(inherits(object, "automlr_ordinal_ensemble"))
  type <- match.arg(type)
  newX <- .binary_preprocess_apply(newX, object$preprocessing)
  score <- .ordinal_predict_score_processed(object, newX)
  code <- .ordinal_score_to_class(score, length(object$outcome_levels))
  if (type == "score") return(score)
  if (type == "code") return(code)
  object$outcome_levels[code]
}
