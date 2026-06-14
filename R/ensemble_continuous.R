.expand_continuous_model_variants <- function(params = continuousmlr_parameters(),
                                              algorithms = params$algorithms) {
  reg <- get_continuous_registry()
  unknown <- setdiff(algorithms, names(reg))
  if (length(unknown) > 0L) {
    stop(sprintf("Unknown continuous algorithm(s): %s",
                 paste(unknown, collapse = ", ")), call. = FALSE)
  }
  rows <- lapply(algorithms, function(algo_key) {
    spec <- reg[[algo_key]]
    grid <- spec$grid(params)
    if (!is.data.frame(grid) || nrow(grid) == 0L) grid <- data.frame(.default = TRUE)
    do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
      hparam <- as.list(grid[i, , drop = FALSE])
      label <- if (identical(names(hparam), ".default")) "default" else .hparam_label(hparam)
      data.frame(candidate_key = sprintf("%s__v%02d", algo_key, i),
                 algo_key = algo_key, algo_label = spec$label,
                 variant_index = i, hparam_label = label,
                 stringsAsFactors = FALSE)
    }))
  })
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

#' List continuous-outcome model variants.
#' @param params Output of `continuousmlr_parameters()`.
#' @param algorithms Continuous algorithm keys.
#' @return A data.frame of concrete model variants.
#' @export
list_continuous_model_variants <- function(params = continuousmlr_parameters(),
                                           algorithms = params$algorithms) {
  .expand_continuous_model_variants(params = params, algorithms = algorithms)
}

#' Count continuous model combinations without fitting.
#' @param params Output of `continuousmlr_parameters()`.
#' @param algorithms Continuous algorithm keys.
#' @param min_size Minimum combination size.
#' @param max_size Maximum combination size.
#' @param allow_same_algorithm Logical.
#' @return A list with candidate and combination counts.
#' @export
count_continuous_combinations <- function(params = continuousmlr_parameters(),
                                          algorithms = params$algorithms,
                                          min_size = 1L,
                                          max_size = 2L,
                                          allow_same_algorithm = FALSE) {
  variants <- list_continuous_model_variants(params = params,
                                             algorithms = algorithms)
  n <- nrow(variants)
  min_size <- max(1L, as.integer(min_size))
  max_size <- min(as.integer(max_size), n)
  by_size <- if (n == 0L || min_size > max_size) {
    integer(0)
  } else {
    stats::setNames(vapply(seq.int(min_size, max_size), function(k) {
      combos <- utils::combn(seq_len(n), k, simplify = FALSE)
      if (!isTRUE(allow_same_algorithm)) {
        combos <- combos[vapply(combos, function(idx) {
          !anyDuplicated(variants$algo_key[idx])
        }, logical(1))]
      }
      length(combos)
    }, integer(1)), seq.int(min_size, max_size))
  }
  list(n_candidates = n, min_size = min_size, max_size = max_size,
       allow_same_algorithm = isTRUE(allow_same_algorithm),
       combinations_by_size = by_size, n_combinations = sum(by_size),
       variants = variants)
}

.continuous_variant_hparam <- function(variants, i, reg, params) {
  row <- variants[i, , drop = FALSE]
  grid <- reg[[row$algo_key]]$grid(params)
  if (is.data.frame(grid) && nrow(grid) >= row$variant_index) {
    hp <- as.list(grid[row$variant_index, , drop = FALSE])
    if (identical(names(hp), ".default")) return(list())
    hp
  } else list()
}

.pred_matrix_from_continuous <- function(resample_set) {
  tab <- resample_set$summary
  keep <- tab$candidate_key[is.finite(tab$rmse)]
  if (length(keep) == 0L) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  pred_mat <- vapply(keep, function(candidate_key) {
    as.numeric(resample_set$results[[candidate_key]]$pred)
  }, numeric(length(resample_set$results[[keep[1L]]]$pred)))
  if (is.null(dim(pred_mat))) {
    pred_mat <- matrix(pred_mat, ncol = 1L, dimnames = list(NULL, keep))
  }
  pred_mat
}

.continuous_combo_weights <- function(keys, resample_set,
                                      weight_method = c("inverse_rmse", "equal", "r2")) {
  weight_method <- match.arg(weight_method)
  if (weight_method == "equal") weights <- rep(1, length(keys)) else {
    tab <- resample_set$summary
    rows <- tab[match(keys, tab$candidate_key), , drop = FALSE]
    if (weight_method == "r2") {
      weights <- pmax(rows$r2, 0)
    } else {
      weights <- 1 / pmax(rows$rmse, .Machine$double.eps)
    }
    if (!any(is.finite(weights) & weights > 0)) weights <- rep(1, length(keys))
  }
  weights[!is.finite(weights)] <- 0
  if (!any(weights > 0)) weights <- rep(1, length(keys))
  weights <- weights / sum(weights)
  names(weights) <- keys
  weights
}

.combine_continuous_pred <- function(pred_mat, weights) {
  weights <- weights[colnames(pred_mat)]
  as.numeric(pred_mat %*% weights)
}

#' Evaluate all-subset continuous prediction combinations.
#' @param resample_set Output of `evaluate_continuous_algorithms()`.
#' @param y Numeric outcome.
#' @param min_size Minimum member count.
#' @param max_size Maximum member count.
#' @param weight_method One of `"inverse_rmse"`, `"equal"`, or `"r2"`.
#' @param allow_same_algorithm Logical.
#' @param max_failed_fraction Maximum sample prediction failure fraction.
#' @param min_pred_sd Minimum prediction standard deviation.
#' @param rank_by Ranking method.
#' @param top_n Number of rows to keep.
#' @return A list of class `"automlr_continuous_combination_set"`.
#' @export
evaluate_continuous_combinations <- function(resample_set, y,
                                             min_size = 1L,
                                             max_size = 2L,
                                             weight_method = c("inverse_rmse", "equal", "r2"),
                                             allow_same_algorithm = FALSE,
                                             max_failed_fraction = 0.20,
                                             min_pred_sd = 1e-8,
                                             rank_by = c("rmse", "r2"),
                                             top_n = 50L) {
  stopifnot(inherits(resample_set, "automlr_continuous_resample_set"))
  y <- .continuous_validate_y(y)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  tab <- resample_set$summary
  eligible <- is.finite(tab$rmse) & tab$failure_rate <= max_failed_fraction &
    is.finite(tab$pred_sd) & tab$pred_sd > min_pred_sd
  filtered <- resample_set
  filtered$summary <- tab[eligible, , drop = FALSE]
  filtered$results <- resample_set$results[filtered$summary$candidate_key]
  pred_mat <- .pred_matrix_from_continuous(filtered)
  if (ncol(pred_mat) == 0L) stop("No eligible continuous predictions.", call. = FALSE)
  min_size <- max(1L, as.integer(min_size))
  max_size <- min(as.integer(max_size), ncol(pred_mat))
  combos <- unlist(lapply(seq.int(min_size, max_size), function(k) {
    utils::combn(colnames(pred_mat), k, simplify = FALSE)
  }), recursive = FALSE)
  if (!isTRUE(allow_same_algorithm)) {
    algo_map <- filtered$summary$algo_key
    names(algo_map) <- filtered$summary$candidate_key
    combos <- combos[vapply(combos, function(keys) {
      !anyDuplicated(algo_map[keys])
    }, logical(1))]
  }
  rows <- lapply(combos, function(keys) {
    weights <- .continuous_combo_weights(keys, filtered, weight_method)
    pred <- .combine_continuous_pred(pred_mat[, keys, drop = FALSE], weights)
    met <- .continuous_metrics(y, pred)
    data.frame(
      combination_key = paste(keys, collapse = "+"),
      algorithms = paste(keys, collapse = "|"),
      n_models = length(keys),
      weight_method = weight_method,
      rmse = met["rmse"], mae = met["mae"], r2 = met["r2"],
      pearson = met["pearson"], spearman = met["spearman"],
      n_complete = met["n_complete"],
      weights = paste(sprintf("%s=%.4f", names(weights), weights), collapse = "|"),
      stringsAsFactors = FALSE
    )
  })
  summary <- do.call(rbind, rows)
  summary$selection_score <- if (rank_by == "r2") summary$r2 else -summary$rmse
  summary <- summary[order(-summary$selection_score, summary$rmse, -summary$r2,
                           summary$n_models, summary$combination_key,
                           na.last = TRUE), ]
  if (!is.null(top_n) && is.finite(top_n)) {
    summary <- utils::head(summary, as.integer(top_n))
  }
  row.names(summary) <- NULL
  structure(list(summary = summary, pred_matrix = pred_mat,
                 resample_set = filtered, n_candidates = ncol(pred_mat),
                 n_evaluated = length(combos), weight_method = weight_method,
                 rank_by = rank_by),
            class = "automlr_continuous_combination_set")
}

#' Fit a continuous-outcome prediction ensemble.
#' @param X Feature matrix, or an `"automlr_continuous_input"` object.
#' @param y Numeric outcome. Leave `NULL` when `X` is an input object.
#' @param params Output of `continuousmlr_parameters()`.
#' @param algorithms Continuous algorithm keys.
#' @param min_r2 Minimum R-squared for threshold strategy.
#' @param auto_min_r2 Logical. If `TRUE`, compute `min_r2` from the candidate
#'   R-squared distribution using `auto_quantile`.
#' @param auto_quantile Quantile used for automatic threshold selection.
#' @param strategy `"best_subset"` or `"threshold"`.
#' @param min_models Minimum combination size.
#' @param max_models Maximum combination size.
#' @param weight_method One of `"inverse_rmse"`, `"equal"`, or `"r2"`.
#' @param allow_same_algorithm Logical.
#' @param max_failed_fraction Maximum failed sample fraction.
#' @param rank_by Ranking method.
#' @param verbose Logical.
#' @return An object of class `"automlr_continuous_ensemble"`.
#' @export
fit_continuous_ensemble <- function(X, y = NULL,
                                    params = continuousmlr_parameters(),
                                    algorithms = params$algorithms,
                                    min_r2 = params$min_r2_accept,
                                    auto_min_r2 = params$auto_min_r2 %||% FALSE,
                                    auto_quantile = params$auto_quantile %||% 0.50,
                                    strategy = c("best_subset", "threshold"),
                                    min_models = 1L,
                                    max_models = 2L,
                                    weight_method = c("inverse_rmse", "equal", "r2"),
                                    allow_same_algorithm = FALSE,
                                    max_failed_fraction = 0.20,
                                    rank_by = c("rmse", "r2"),
                                    verbose = params$verbose) {
  strategy <- match.arg(strategy)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  input_meta <- NULL
  sample_ids <- NULL
  stability_groups <- NULL
  if (inherits(X, "automlr_continuous_input")) {
    if (!is.null(y)) stop("`y` must be NULL when `X` is an input object.", call. = FALSE)
    input_xy <- automlr_input_to_continuous_xy(X)
    stability_groups <- input_xy$stability_groups
    if (!is.null(X$meta$id) && X$meta$id %in% names(input_xy$data)) {
      sample_ids <- as.character(input_xy$data[[X$meta$id]])
    }
    input_meta <- list(source = "automlr_continuous_input",
                       cohorts = names(X$cohorts),
                       cohort_summary = X$summary,
                       n_samples = nrow(input_xy$X),
                       n_features = ncol(input_xy$X),
                       n_dropped_features = length(X$dropped_features))
    X <- input_xy$X
    y <- input_xy$y
  }
  if (is.null(y)) stop("`y` must be provided unless `X` is an input object.", call. = FALSE)
  X <- as.matrix(X)
  y <- .continuous_validate_y(y)
  if (is.null(sample_ids)) {
    sample_ids <- rownames(X)
    if (is.null(sample_ids) || any(!nzchar(sample_ids))) sample_ids <- as.character(seq_len(nrow(X)))
  }
  prep <- .binary_preprocess_fit(X, params = params)
  X <- prep$X
  if (!is.null(input_meta)) {
    input_meta$n_model_features <- ncol(X)
    input_meta$n_preprocess_dropped_features <- sum(!prep$audit$kept)
  }
  eval <- evaluate_continuous_algorithms(X, y, params = params,
                                         algorithms = algorithms,
                                         verbose = verbose)
  tab <- eval$summary
  finite <- is.finite(tab$rmse)
  if (!any(finite)) stop("No continuous candidate produced finite OOF metrics.", call. = FALSE)
  selection_threshold <- .automlr_threshold_info(
    metric = "r2", method = "not_used", threshold = NA_real_,
    auto_quantile = NULL
  )
  if (strategy == "best_subset") {
    combination_eval <- evaluate_continuous_combinations(
      eval, y, min_size = min_models, max_size = max_models,
      weight_method = weight_method, allow_same_algorithm = allow_same_algorithm,
      max_failed_fraction = max_failed_fraction, rank_by = rank_by, top_n = Inf
    )
    best <- combination_eval$summary[1L, , drop = FALSE]
    selected <- strsplit(best$algorithms, "|", fixed = TRUE)[[1L]]
    weights <- .continuous_combo_weights(selected, eval, weight_method)
  } else {
    threshold_method <- "fixed"
    threshold_quantile <- NULL
    if (isTRUE(auto_min_r2)) {
      min_r2 <- recommend_continuous_r2_threshold(
        tab, auto_quantile = auto_quantile, minimum = 0
      )
      threshold_method <- "quantile"
      threshold_quantile <- auto_quantile
      if (isTRUE(verbose)) {
        log_message(sprintf("Auto-selected min_r2 = %.3f (quantile %.2f)",
                            min_r2, auto_quantile))
      }
    }
    selected <- tab$candidate_key[finite & is.finite(tab$r2) & tab$r2 >= min_r2]
    fallback_to_best <- length(selected) == 0L
    if (fallback_to_best) {
      if (any(is.finite(tab$r2))) {
        selected <- tab$candidate_key[which.max(ifelse(is.finite(tab$r2), tab$r2, -Inf))]
      } else {
        selected <- tab$candidate_key[which.min(ifelse(finite, tab$rmse, Inf))]
      }
    }
    selection_threshold <- .automlr_threshold_info(
      metric = "r2", method = threshold_method, threshold = min_r2,
      auto_quantile = threshold_quantile,
      fallback_to_best = fallback_to_best
    )
    weights <- .continuous_combo_weights(selected, eval, weight_method)
    pred_mat <- .pred_matrix_from_continuous(eval)
    oof_pred <- .combine_continuous_pred(pred_mat[, selected, drop = FALSE], weights[selected])
    met <- .continuous_metrics(y, oof_pred)
    combination_eval <- structure(
      list(summary = data.frame(
        combination_key = paste(selected, collapse = "+"),
        algorithms = paste(selected, collapse = "|"),
        n_models = length(selected), weight_method = weight_method,
        rmse = met["rmse"], mae = met["mae"], r2 = met["r2"],
        pearson = met["pearson"], spearman = met["spearman"],
        n_complete = met["n_complete"],
        weights = paste(sprintf("%s=%.4f", names(weights), weights), collapse = "|"),
        selection_score = if (rank_by == "r2") met["r2"] else -met["rmse"],
        stringsAsFactors = FALSE
      ), pred_matrix = pred_mat, resample_set = eval,
      n_candidates = ncol(pred_mat), n_evaluated = 1L,
      weight_method = weight_method, rank_by = rank_by),
      class = "automlr_continuous_combination_set")
  }
  reg <- get_continuous_registry()
  variants <- eval$variants
  models <- lapply(selected, function(candidate_key) {
    row <- variants[match(candidate_key, variants$candidate_key), , drop = FALSE]
    spec <- reg[[row$algo_key]]
    hparam <- .continuous_variant_hparam(variants, match(candidate_key, variants$candidate_key),
                                         reg, params)
    if (isTRUE(verbose)) log_message(sprintf("Fitting continuous member %s", candidate_key))
    list(candidate_key = candidate_key, algo_key = row$algo_key,
         spec = spec, model = spec$fit(X, y, hparam), hparam = hparam)
  })
  names(models) <- selected
  train_member_pred <- vapply(selected, function(candidate_key) {
    member <- models[[candidate_key]]
    as.numeric(member$spec$predict(member$model, X))
  }, numeric(nrow(X)))
  if (is.null(dim(train_member_pred))) {
    train_member_pred <- matrix(train_member_pred, ncol = 1L,
                                dimnames = list(NULL, selected))
  }
  train_pred <- .combine_continuous_pred(train_member_pred, weights[colnames(train_member_pred)])
  oof_mat <- .pred_matrix_from_continuous(eval)
  oof_pred <- .combine_continuous_pred(oof_mat[, selected, drop = FALSE], weights[selected])
  structure(
    list(models = models, weights = weights, selected_candidates = selected,
         selected_algorithms = unique(vapply(models, `[[`, character(1), "algo_key")),
         evaluation = eval, combination_evaluation = combination_eval,
         selection_threshold = selection_threshold,
         strategy = strategy, weight_method = weight_method, rank_by = rank_by,
         training = list(X = X, y = y, stability_groups = stability_groups,
                         sample_id = sample_ids, prediction = train_pred,
                         oof_prediction = oof_pred,
                         member_prediction = train_member_pred),
         feature_names = colnames(X), preprocessing = prep$preprocessor,
         preprocessing_audit = prep$audit, input = input_meta, params = params),
    class = "automlr_continuous_ensemble")
}

.continuous_predict_processed <- function(object, X) {
  X <- as.matrix(X)
  pred_mat <- vapply(names(object$models), function(candidate_key) {
    member <- object$models[[candidate_key]]
    as.numeric(member$spec$predict(member$model, X))
  }, numeric(nrow(X)))
  if (is.null(dim(pred_mat))) {
    pred_mat <- matrix(pred_mat, ncol = 1L,
                       dimnames = list(NULL, names(object$models)))
  }
  .combine_continuous_pred(pred_mat, object$weights[colnames(pred_mat)])
}

#' Predict continuous ensemble values.
#' @param object Object returned by `fit_continuous_ensemble()`.
#' @param newX Feature matrix.
#' @param ... Ignored.
#' @return Numeric vector.
#' @export
predict.automlr_continuous_ensemble <- function(object, newX, ...) {
  stopifnot(inherits(object, "automlr_continuous_ensemble"))
  newX <- .binary_preprocess_apply(newX, object$preprocessing)
  .continuous_predict_processed(object, newX)
}
