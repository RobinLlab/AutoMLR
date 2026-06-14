.expand_binary_model_variants <- function(params = binarymlr_parameters(),
                                          algorithms = params$algorithms) {
  reg <- get_binary_registry()
  unknown <- setdiff(algorithms, names(reg))
  if (length(unknown) > 0L) {
    stop(sprintf("Unknown binary algorithm(s): %s",
                 paste(unknown, collapse = ", ")),
         call. = FALSE)
  }
  rows <- lapply(algorithms, function(algo_key) {
    spec <- reg[[algo_key]]
    grid <- spec$grid(params)
    if (!is.data.frame(grid) || nrow(grid) == 0L) {
      grid <- data.frame(.default = TRUE)
    }
    do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
      hparam <- as.list(grid[i, , drop = FALSE])
      label <- if (identical(names(hparam), ".default")) "default" else {
        .hparam_label(hparam)
      }
      data.frame(
        candidate_key = sprintf("%s__v%02d", algo_key, i),
        algo_key = algo_key,
        algo_label = spec$label,
        variant_index = i,
        hparam_label = label,
        stringsAsFactors = FALSE
      )
    }))
  })
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

#' List binary-classification model variants.
#'
#' @param params Output of `binarymlr_parameters()`.
#' @param algorithms Binary algorithm keys.
#' @return A data.frame of concrete model variants.
#' @export
list_binary_model_variants <- function(params = binarymlr_parameters(),
                                       algorithms = params$algorithms) {
  .expand_binary_model_variants(params = params, algorithms = algorithms)
}

#' Count binary model combinations without fitting.
#'
#' @param params Output of `binarymlr_parameters()`.
#' @param algorithms Binary algorithm keys.
#' @param min_size Minimum combination size.
#' @param max_size Maximum combination size.
#' @param allow_same_algorithm Logical, allow same base algorithm variants in
#'   one combination.
#' @return A list with candidate and combination counts.
#' @export
count_binary_combinations <- function(params = binarymlr_parameters(),
                                      algorithms = params$algorithms,
                                      min_size = 1L,
                                      max_size = 2L,
                                      allow_same_algorithm = FALSE) {
  variants <- list_binary_model_variants(params = params,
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
  list(
    n_candidates = n,
    min_size = min_size,
    max_size = max_size,
    allow_same_algorithm = isTRUE(allow_same_algorithm),
    combinations_by_size = by_size,
    n_combinations = sum(by_size),
    variants = variants
  )
}

.binary_variant_hparam <- function(variants, i, reg, params) {
  row <- variants[i, , drop = FALSE]
  grid <- reg[[row$algo_key]]$grid(params)
  if (is.data.frame(grid) && nrow(grid) >= row$variant_index) {
    hp <- as.list(grid[row$variant_index, , drop = FALSE])
    if (identical(names(hp), ".default")) return(list())
    hp
  } else {
    list()
  }
}

.standardize_prob <- function(prob) {
  .binary_safe_prob(prob)
}

.prob_matrix_from_binary_loocv <- function(loocv_set) {
  tab <- loocv_set$summary
  keep <- tab$candidate_key[is.finite(tab$auc)]
  if (length(keep) == 0L) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  prob_mat <- vapply(keep, function(candidate_key) {
    .standardize_prob(loocv_set$results[[candidate_key]]$prob)
  }, numeric(length(loocv_set$results[[keep[1L]]]$prob)))
  if (is.null(dim(prob_mat))) {
    prob_mat <- matrix(prob_mat, ncol = 1L, dimnames = list(NULL, keep))
  }
  prob_mat
}

.binary_combo_weights <- function(keys, loocv_set, weight_method) {
  weight_method <- match.arg(weight_method, c("auc", "equal", "auc_stability"))
  if (weight_method == "equal") {
    weights <- rep(1, length(keys))
  } else {
    tab <- loocv_set$summary
    auc <- tab$auc[match(keys, tab$candidate_key)]
    weights <- pmax(auc - 0.5, 0)
    if (weight_method == "auc_stability" && "stability_score" %in% names(tab)) {
      stability <- tab$stability_score[match(keys, tab$candidate_key)]
      stability <- ifelse(is.finite(stability), pmax(stability, 0), 0)
      weights <- weights * stability
    }
    if (!any(weights > 0)) weights <- rep(1, length(keys))
  }
  weights <- weights / sum(weights)
  names(weights) <- keys
  weights
}

.combine_prob <- function(prob_mat, weights) {
  weights <- weights[colnames(prob_mat)]
  .binary_safe_prob(as.numeric(prob_mat %*% weights))
}

.complete_binary_loocv_summary <- function(loocv_set) {
  tab <- loocv_set$summary
  if (!"failure_rate" %in% names(tab)) {
    tab$failure_rate <- pmin(1, tab$n_failed / pmax(tab$n_folds, 1))
  }
  if (!"prob_sd" %in% names(tab)) {
    tab$prob_sd <- vapply(tab$candidate_key, function(key) {
      stats::sd(loocv_set$results[[key]]$prob, na.rm = TRUE)
    }, numeric(1))
  }
  tab
}

.binary_member_combo_diagnostics <- function(keys, tab) {
  rows <- tab[match(keys, tab$candidate_key), , drop = FALSE]
  c(
    mean_member_auc = mean(rows$auc, na.rm = TRUE),
    mean_member_pr_auc = mean(rows$pr_auc, na.rm = TRUE),
    mean_failure_rate = mean(rows$failure_rate, na.rm = TRUE),
    max_failure_rate = max(rows$failure_rate, na.rm = TRUE),
    mean_prob_sd = mean(rows$prob_sd, na.rm = TRUE)
  )
}

#' Evaluate all-subset binary probability combinations.
#'
#' @param loocv_set Output of `evaluate_binary_algorithms_loocv()`.
#' @param y Binary 0/1 outcome.
#' @param min_size Minimum member count.
#' @param max_size Maximum member count.
#' @param weight_method One of `"auc"`, `"equal"`, or `"auc_stability"`.
#' @param allow_same_algorithm Logical.
#' @param max_failed_fraction Maximum LOOCV failure fraction.
#' @param min_prob_sd Minimum probability standard deviation.
#' @param stability_groups Optional cohort labels.
#' @param stability_resamples Optional stability resamples.
#' @param stability_fraction Stability subsample fraction.
#' @param rank_by Ranking method.
#' @param stability_weight Stability penalty multiplier.
#' @param top_n Number of rows to keep.
#' @return A list of class `"automlr_binary_combination_set"`.
#' @export
evaluate_binary_combinations <- function(loocv_set, y,
                                         min_size = 1L,
                                         max_size = 2L,
                                         weight_method = c("auc", "equal", "auc_stability"),
                                         allow_same_algorithm = FALSE,
                                         max_failed_fraction = 0.20,
                                         min_prob_sd = 1e-8,
                                         stability_groups = NULL,
                                         stability_resamples = loocv_set$params$stability_resamples %||% 0L,
                                         stability_fraction = loocv_set$params$stability_fraction %||% 0.80,
                                         rank_by = c("auc", "stability_weighted"),
                                         stability_weight = loocv_set$params$stability_weight %||% 0.10,
                                         top_n = 50L) {
  stopifnot(inherits(loocv_set, "automlr_binary_loocv_set"))
  y <- .binary_validate_y(y)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  tab <- .complete_binary_loocv_summary(loocv_set)
  eligible <- is.finite(tab$auc) &
    tab$failure_rate <= max_failed_fraction &
    is.finite(tab$prob_sd) &
    tab$prob_sd > min_prob_sd
  filtered_set <- loocv_set
  filtered_set$summary <- tab[eligible, , drop = FALSE]
  filtered_set$results <- loocv_set$results[filtered_set$summary$candidate_key]
  prob_mat <- .prob_matrix_from_binary_loocv(filtered_set)
  if (ncol(prob_mat) == 0L) {
    stop("No eligible binary probabilities available for combinations.",
         call. = FALSE)
  }

  min_size <- max(1L, as.integer(min_size))
  max_size <- min(as.integer(max_size), ncol(prob_mat))
  if (min_size > max_size) {
    stop("`min_size` cannot exceed `max_size` after filtering.",
         call. = FALSE)
  }
  combos <- unlist(lapply(seq.int(min_size, max_size), function(k) {
    utils::combn(colnames(prob_mat), k, simplify = FALSE)
  }), recursive = FALSE)
  if (!isTRUE(allow_same_algorithm)) {
    algo_map <- filtered_set$summary$algo_key
    names(algo_map) <- filtered_set$summary$candidate_key
    combos <- combos[vapply(combos, function(keys) {
      !anyDuplicated(algo_map[keys])
    }, logical(1))]
  }
  if (length(combos) == 0L) {
    stop("No eligible binary combinations remain after filtering.",
         call. = FALSE)
  }
  rows <- lapply(combos, function(keys) {
    sub_mat <- prob_mat[, keys, drop = FALSE]
    weights <- .binary_combo_weights(keys, loocv_set, weight_method)
    combined <- .combine_prob(sub_mat, weights)
    member_diag <- .binary_member_combo_diagnostics(keys, filtered_set$summary)
    stability_diag <- .binary_stability_diagnostics(
      y, combined, groups = stability_groups,
      n_resamples = stability_resamples,
      fraction = stability_fraction,
      seed = derive_seed(loocv_set$params$seed %||% 1L,
                         paste(keys, collapse = "+"),
                         "binary_combo_stability")
    )
    base_algo <- filtered_set$summary$algo_key[
      match(keys, filtered_set$summary$candidate_key)
    ]
    base <- data.frame(
      combination_key = paste(keys, collapse = "+"),
      algorithms = paste(keys, collapse = "|"),
      n_models = length(keys),
      n_base_algorithms = length(unique(base_algo)),
      weight_method = weight_method,
      auc = binary_auc(y, combined),
      pr_auc = binary_pr_auc(y, combined),
      brier = binary_brier(y, combined),
      n_complete = sum(stats::complete.cases(combined, y)),
      weights = paste(sprintf("%s=%.4f", names(weights), weights),
                      collapse = "|"),
      stringsAsFactors = FALSE
    )
    cbind(base, as.data.frame(as.list(c(member_diag, stability_diag)),
                              stringsAsFactors = FALSE))
  })
  summary <- do.call(rbind, rows)
  stability_penalty <- ifelse(is.finite(summary$stability_auc_sd),
                              summary$stability_auc_sd, 0)
  summary$selection_score <- if (rank_by == "stability_weighted") {
    summary$auc - stability_weight * stability_penalty
  } else {
    summary$auc
  }
  stable_tiebreak <- ifelse(is.finite(summary$stability_score),
                            summary$stability_score, -Inf)
  summary <- summary[order(-summary$selection_score, -summary$auc,
                           -stable_tiebreak, summary$n_models,
                           summary$combination_key, na.last = TRUE), ]
  if (!is.null(top_n) && is.finite(top_n)) {
    summary <- utils::head(summary, as.integer(top_n))
  }
  row.names(summary) <- NULL
  structure(
    list(
      summary = summary,
      prob_matrix = prob_mat,
      loocv_set = filtered_set,
      n_candidates = ncol(prob_mat),
      n_evaluated = length(combos),
      weight_method = weight_method,
      rank_by = rank_by
    ),
    class = "automlr_binary_combination_set"
  )
}

#' Fit a binary probability ensemble.
#'
#' @param X Feature matrix, or an `"automlr_binary_input"` object.
#' @param y Binary 0/1 outcome. Leave `NULL` when `X` is an input object.
#' @param params Output of `binarymlr_parameters()`.
#' @param algorithms Binary algorithm keys.
#' @param min_auc Minimum AUC for threshold strategy.
#' @param auto_min_auc Logical. If `TRUE`, compute `min_auc` from the candidate
#'   AUC distribution using `auto_quantile`.
#' @param auto_quantile Quantile used for automatic threshold selection.
#' @param strategy `"best_subset"` or `"threshold"`.
#' @param min_models Minimum combination size.
#' @param max_models Maximum combination size.
#' @param weight_method One of `"auc"`, `"equal"`, or `"auc_stability"`.
#' @param allow_same_algorithm Logical.
#' @param max_failed_fraction Maximum fold-failure fraction.
#' @param stability_groups Optional cohort labels.
#' @param stability_resamples Stability resamples.
#' @param stability_fraction Stability subsample fraction.
#' @param rank_by Ranking method.
#' @param stability_weight Stability penalty.
#' @param threshold_method Threshold used for final class labels.
#' @param verbose Logical.
#' @return An object of class `"automlr_binary_ensemble"`.
#' @export
fit_binary_ensemble <- function(X, y = NULL,
                                params = binarymlr_parameters(),
                                algorithms = params$algorithms,
                                min_auc = params$min_auc_accept,
                                auto_min_auc = params$auto_min_auc %||% FALSE,
                                auto_quantile = params$auto_quantile %||% 0.50,
                                strategy = c("best_subset", "threshold"),
                                min_models = 1L,
                                max_models = 2L,
                                weight_method = c("auc", "equal", "auc_stability"),
                                allow_same_algorithm = FALSE,
                                max_failed_fraction = 0.20,
                                stability_groups = NULL,
                                stability_resamples = params$stability_resamples %||% 0L,
                                stability_fraction = params$stability_fraction %||% 0.80,
                                rank_by = c("auc", "stability_weighted"),
                                stability_weight = params$stability_weight %||% 0.10,
                                threshold_method = "youden",
                                verbose = params$verbose) {
  strategy <- match.arg(strategy)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)

  input_meta <- NULL
  sample_ids <- NULL
  if (inherits(X, "automlr_binary_input")) {
    if (!is.null(y)) {
      stop("`y` must be NULL when `X` is an `automlr_binary_input` object.",
           call. = FALSE)
    }
    input_xy <- automlr_input_to_binary_xy(X)
    if (is.null(stability_groups)) stability_groups <- input_xy$stability_groups
    if (!is.null(X$meta$id) && X$meta$id %in% names(input_xy$data)) {
      sample_ids <- as.character(input_xy$data[[X$meta$id]])
    }
    input_meta <- list(
      source = "automlr_binary_input",
      cohorts = names(X$cohorts),
      cohort_summary = X$summary,
      n_samples = nrow(input_xy$X),
      n_positive = sum(X$summary$n_positive, na.rm = TRUE),
      n_negative = sum(X$summary$n_negative, na.rm = TRUE),
      n_features = ncol(input_xy$X),
      n_dropped_features = length(X$dropped_features)
    )
    X <- input_xy$X
    y <- input_xy$y
  }
  if (is.null(y)) {
    stop("`y` must be provided unless `X` is an `automlr_binary_input` object.",
         call. = FALSE)
  }
  X <- as.matrix(X)
  y <- .binary_validate_y(y)
  if (is.null(sample_ids)) {
    sample_ids <- rownames(X)
    if (is.null(sample_ids) || any(!nzchar(sample_ids))) {
      sample_ids <- as.character(seq_len(nrow(X)))
    }
  }
  prep <- .binary_preprocess_fit(X, params = params)
  X <- prep$X
  if (!is.null(input_meta)) {
    input_meta$n_model_features <- ncol(X)
    input_meta$n_preprocess_dropped_features <- sum(!prep$audit$kept)
  }

  eval <- evaluate_binary_algorithms_loocv(
    X, y, params = params, algorithms = algorithms,
    stability_groups = stability_groups,
    stability_resamples = stability_resamples,
    stability_fraction = stability_fraction,
    verbose = verbose
  )
  tab <- eval$summary
  finite <- is.finite(tab$auc)
  if (!any(finite)) {
    stop("No binary candidate produced a finite LOOCV AUC.", call. = FALSE)
  }

  combination_eval <- NULL
  selection_threshold <- .automlr_threshold_info(
    metric = "auc", method = "not_used", threshold = NA_real_,
    auto_quantile = NULL
  )
  if (strategy == "best_subset") {
    combination_eval <- evaluate_binary_combinations(
      eval, y,
      min_size = min_models,
      max_size = max_models,
      weight_method = weight_method,
      allow_same_algorithm = allow_same_algorithm,
      max_failed_fraction = max_failed_fraction,
      stability_groups = stability_groups,
      stability_resamples = stability_resamples,
      stability_fraction = stability_fraction,
      rank_by = rank_by,
      stability_weight = stability_weight,
      top_n = Inf
    )
    best <- combination_eval$summary[1L, , drop = FALSE]
    selected <- strsplit(best$algorithms, "|", fixed = TRUE)[[1L]]
    weights <- .binary_combo_weights(selected, eval, weight_method)
  } else {
    threshold_method <- "fixed"
    threshold_quantile <- NULL
    if (isTRUE(auto_min_auc)) {
      min_auc <- recommend_binary_auc_threshold(
        tab, auto_quantile = auto_quantile, minimum = 0.50
      )
      threshold_method <- "quantile"
      threshold_quantile <- auto_quantile
      if (isTRUE(verbose)) {
        log_message(sprintf("Auto-selected min_auc = %.3f (quantile %.2f)",
                            min_auc, auto_quantile))
      }
    }
    selected <- tab$candidate_key[finite & tab$auc >= min_auc]
    fallback_to_best <- length(selected) == 0L
    if (fallback_to_best) {
      selected <- tab$candidate_key[which.max(ifelse(finite, tab$auc, -Inf))]
    }
    selection_threshold <- .automlr_threshold_info(
      metric = "auc", method = threshold_method, threshold = min_auc,
      auto_quantile = threshold_quantile,
      fallback_to_best = fallback_to_best
    )
    weights <- .binary_combo_weights(selected, eval, weight_method)
  }

  reg <- get_binary_registry()
  variants <- eval$variants
  models <- lapply(selected, function(candidate_key) {
    row <- variants[match(candidate_key, variants$candidate_key), , drop = FALSE]
    spec <- reg[[row$algo_key]]
    hparam <- .binary_variant_hparam(variants, match(candidate_key, variants$candidate_key),
                                     reg, params)
    if (isTRUE(verbose)) log_message(sprintf("Fitting binary member %s", candidate_key))
    list(
      candidate_key = candidate_key,
      algo_key = row$algo_key,
      spec = spec,
      model = spec$fit(X, y, hparam),
      hparam = hparam
    )
  })
  names(models) <- selected

  train_member_prob <- vapply(selected, function(candidate_key) {
    member <- models[[candidate_key]]
    as.numeric(member$spec$predict(member$model, X))
  }, numeric(nrow(X)))
  if (is.null(dim(train_member_prob))) {
    train_member_prob <- matrix(train_member_prob, ncol = 1L,
                                dimnames = list(NULL, selected))
  }
  train_prob <- .combine_prob(train_member_prob,
                              weights[colnames(train_member_prob)])
  oof_mat <- .prob_matrix_from_binary_loocv(eval)
  oof_prob <- .combine_prob(oof_mat[, selected, drop = FALSE],
                            weights[selected])
  threshold <- .binary_threshold_from_method(y, oof_prob, threshold_method)
  if (is.null(combination_eval)) {
    member_diag <- .binary_member_combo_diagnostics(selected,
                                                    .complete_binary_loocv_summary(eval))
    stability_diag <- .binary_stability_diagnostics(
      y, oof_prob, groups = stability_groups,
      n_resamples = stability_resamples,
      fraction = stability_fraction,
      seed = derive_seed(params$seed %||% 1L, paste(selected, collapse = "+"),
                         "binary_threshold_combo_stability")
    )
    base_algo <- tab$algo_key[match(selected, tab$candidate_key)]
    summary <- data.frame(
      combination_key = paste(selected, collapse = "+"),
      algorithms = paste(selected, collapse = "|"),
      n_models = length(selected),
      n_base_algorithms = length(unique(base_algo)),
      weight_method = weight_method,
      auc = binary_auc(y, oof_prob),
      pr_auc = binary_pr_auc(y, oof_prob),
      brier = binary_brier(y, oof_prob),
      n_complete = sum(stats::complete.cases(oof_prob, y)),
      weights = paste(sprintf("%s=%.4f", names(weights), weights),
                      collapse = "|"),
      stringsAsFactors = FALSE
    )
    summary <- cbind(summary, as.data.frame(as.list(c(member_diag, stability_diag)),
                                            stringsAsFactors = FALSE))
    summary$selection_score <- summary$auc
    combination_eval <- structure(
      list(
        summary = summary,
        prob_matrix = oof_mat,
        loocv_set = eval,
        n_candidates = ncol(oof_mat),
        n_evaluated = 1L,
        weight_method = weight_method,
        rank_by = rank_by
      ),
      class = "automlr_binary_combination_set"
    )
  }

  structure(
    list(
      models = models,
      weights = weights,
      selected_candidates = selected,
      selected_algorithms = unique(vapply(models, `[[`, character(1), "algo_key")),
      evaluation = eval,
      combination_evaluation = combination_eval,
      selection_threshold = selection_threshold,
      strategy = strategy,
      weight_method = weight_method,
      rank_by = rank_by,
      threshold = threshold,
      threshold_method = threshold_method,
      training = list(X = X, y = y, stability_groups = stability_groups,
                      sample_id = sample_ids,
                      probability = train_prob,
                      oof_probability = oof_prob,
                      member_probability = train_member_prob),
      feature_names = colnames(X),
      preprocessing = prep$preprocessor,
      preprocessing_audit = prep$audit,
      input = input_meta,
      params = params
    ),
    class = "automlr_binary_ensemble"
  )
}

#' Predict binary ensemble probabilities or classes.
#'
#' @param object Object returned by `fit_binary_ensemble()`.
#' @param newX Feature matrix.
#' @param type `"prob"` for positive-class probability or `"class"` for 0/1.
#' @param threshold Optional class threshold.
#' @param ... Ignored.
#' @return Numeric vector.
#' @export
predict.automlr_binary_ensemble <- function(object, newX,
                                            type = c("prob", "class"),
                                            threshold = object$threshold,
                                            ...) {
  stopifnot(inherits(object, "automlr_binary_ensemble"))
  type <- match.arg(type)
  newX <- .binary_preprocess_apply(newX, object$preprocessing)
  prob <- .binary_predict_processed(object, newX)
  if (type == "class") return(as.integer(prob >= threshold))
  prob
}

.binary_predict_processed <- function(object, X) {
  prob_mat <- vapply(names(object$models), function(candidate_key) {
    member <- object$models[[candidate_key]]
    as.numeric(member$spec$predict(member$model, X))
  }, numeric(nrow(X)))
  if (is.null(dim(prob_mat))) {
    prob_mat <- matrix(prob_mat, ncol = 1L,
                       dimnames = list(NULL, names(object$models)))
  }
  .combine_prob(prob_mat, object$weights[colnames(prob_mat)])
}
