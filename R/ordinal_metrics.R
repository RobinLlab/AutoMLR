.ordinal_validate_y <- function(y) {
  y <- as.integer(y)
  if (anyNA(y) || any(y < 1L)) {
    stop("Ordinal outcome `y` must be positive integer level codes.",
         call. = FALSE)
  }
  if (length(unique(y)) < 3L) {
    stop("Ordinal outcome `y` must contain at least three levels.",
         call. = FALSE)
  }
  y
}

.ordinal_score_to_class <- function(score, n_levels) {
  as.integer(pmin(pmax(round(as.numeric(score)), 1L), n_levels))
}

#' Accuracy for ordinal class predictions.
#' @param y Observed positive integer level codes.
#' @param pred_class Predicted positive integer level codes.
#' @return A numeric scalar.
#' @export
ordinal_accuracy <- function(y, pred_class) {
  y <- as.integer(y); pred_class <- as.integer(pred_class)
  ok <- !is.na(y) & !is.na(pred_class)
  if (!any(ok)) return(NA_real_)
  mean(y[ok] == pred_class[ok])
}

#' Mean absolute class error for ordinal predictions.
#' @param y Observed positive integer level codes.
#' @param pred_class Predicted positive integer level codes.
#' @return A numeric scalar.
#' @export
ordinal_mae <- function(y, pred_class) {
  y <- as.integer(y); pred_class <- as.integer(pred_class)
  ok <- !is.na(y) & !is.na(pred_class)
  if (!any(ok)) return(NA_real_)
  mean(abs(y[ok] - pred_class[ok]))
}

#' Balanced accuracy for ordinal class predictions.
#' @param y Observed positive integer level codes.
#' @param pred_class Predicted positive integer level codes.
#' @return A numeric scalar.
#' @export
ordinal_balanced_accuracy <- function(y, pred_class) {
  y <- as.integer(y); pred_class <- as.integer(pred_class)
  lev <- sort(unique(y))
  vals <- vapply(lev, function(cls) {
    idx <- y == cls
    if (!any(idx)) NA_real_ else mean(pred_class[idx] == cls, na.rm = TRUE)
  }, numeric(1))
  mean(vals, na.rm = TRUE)
}

#' Quadratic weighted kappa for ordinal predictions.
#' @param y Observed positive integer level codes.
#' @param pred_class Predicted positive integer level codes.
#' @param n_levels Number of ordered outcome levels.
#' @return A numeric scalar.
#' @export
ordinal_qwk <- function(y, pred_class, n_levels = max(y, pred_class, na.rm = TRUE)) {
  y <- as.integer(y); pred_class <- as.integer(pred_class)
  ok <- !is.na(y) & !is.na(pred_class)
  y <- y[ok]; pred_class <- pred_class[ok]
  if (length(y) == 0L) return(NA_real_)
  O <- table(factor(y, levels = seq_len(n_levels)),
             factor(pred_class, levels = seq_len(n_levels)))
  O <- as.matrix(O)
  hist_y <- rowSums(O)
  hist_p <- colSums(O)
  E <- outer(hist_y, hist_p) / sum(O)
  W <- outer(seq_len(n_levels), seq_len(n_levels), function(a, b) {
    (a - b)^2 / max((n_levels - 1)^2, 1)
  })
  denom <- sum(W * E)
  if (!is.finite(denom) || denom == 0) return(NA_real_)
  1 - sum(W * O) / denom
}

.ordinal_metrics <- function(y, score, n_levels) {
  cls <- .ordinal_score_to_class(score, n_levels)
  c(qwk = ordinal_qwk(y, cls, n_levels),
    accuracy = ordinal_accuracy(y, cls),
    balanced_accuracy = ordinal_balanced_accuracy(y, cls),
    class_mae = ordinal_mae(y, cls),
    score_rmse = continuous_rmse(y, score),
    spearman = continuous_cor(y, score, "spearman"),
    n_complete = sum(is.finite(score) & !is.na(y)))
}

.ordinal_make_resampling_plan <- function(y, params = ordinalmlr_parameters()) {
  y <- .ordinal_validate_y(y)
  n <- length(y)
  resampling <- params$resampling %||% "loocv"
  if (resampling == "loocv") {
    folds <- lapply(seq_len(n), function(i) list(
      id = sprintf("LOOCV_%03d", i), repeat_id = 1L, fold = i, test = i
    ))
  } else {
    class_counts <- table(y)
    k <- min(as.integer(params$k_folds %||% 5L), min(class_counts))
    k <- max(2L, k)
    reps <- if (resampling == "repeated_kfold") as.integer(params$repeats %||% 1L) else 1L
    folds <- list()
    for (r in seq_len(reps)) {
      set.seed(derive_seed(params$seed %||% 1L, r, "ordinal_kfold"))
      by_class <- split(seq_along(y), y)
      buckets <- vector("list", k)
      for (cls in names(by_class)) {
        idx <- sample(by_class[[cls]])
        split_idx <- split(idx, rep(seq_len(k), length.out = length(idx)))
        for (j in seq_len(k)) buckets[[j]] <- c(buckets[[j]], split_idx[[j]])
      }
      for (j in seq_len(k)) {
        folds[[length(folds) + 1L]] <- list(
          id = sprintf("R%02d_F%02d", r, j),
          repeat_id = r, fold = j, test = sort(buckets[[j]])
        )
      }
    }
  }
  manifest <- do.call(rbind, lapply(folds, function(fold) {
    data.frame(fold_id = fold$id, repeat_id = fold$repeat_id,
               fold = fold$fold, sample_index = fold$test,
               stringsAsFactors = FALSE)
  }))
  list(resampling = resampling, folds = folds, manifest = manifest)
}

#' Evaluate ordinal model variants by out-of-fold performance.
#'
#' Ordinal outcomes are encoded as ordered integer scores and fitted with the
#' continuous-model registry; predictions are rounded back to ordered classes
#' for QWK, accuracy, balanced accuracy, and class MAE.
#'
#' @param X Feature matrix.
#' @param y Ordinal positive integer outcome codes.
#' @param params Output of `ordinalmlr_parameters()`.
#' @param algorithms Algorithm keys.
#' @param verbose Logical.
#' @return A list of class `"automlr_ordinal_resample_set"`.
#' @export
evaluate_ordinal_algorithms <- function(X, y,
                                        params = ordinalmlr_parameters(),
                                        algorithms = params$algorithms,
                                        verbose = params$verbose) {
  y <- .ordinal_validate_y(y)
  cont_params <- params
  cont_params$algorithms <- algorithms
  plan <- .ordinal_make_resampling_plan(y, params)
  cont_plan <- plan
  cont <- evaluate_continuous_algorithms(X, as.numeric(y), params = cont_params,
                                         algorithms = algorithms,
                                         verbose = verbose)
  # Replace the unstratified continuous manifest with the ordinal manifest when
  # k-fold resampling was requested.
  if ((params$resampling %||% "loocv") != "loocv") {
    reg <- get_continuous_registry()
    X <- as.matrix(X)
    variants <- .expand_continuous_model_variants(params = cont_params,
                                                  algorithms = algorithms)
    hparams <- lapply(seq_len(nrow(variants)), function(i) {
      .continuous_variant_hparam(variants, i, reg, cont_params)
    })
    results <- vector("list", nrow(variants))
    names(results) <- variants$candidate_key
    for (i in seq_len(nrow(variants))) {
      row <- variants[i, , drop = FALSE]
      if (isTRUE(verbose)) log_message(sprintf("Evaluating %s", row$candidate_key))
      results[[row$candidate_key]] <- tryCatch(
        .continuous_resampled_score(
          X, as.numeric(y), reg[[row$algo_key]]$fit,
          reg[[row$algo_key]]$predict, hparam = hparams[[i]],
          seed = params$seed, verbose = FALSE,
          n_cores = params$n_cores %||% 1L,
          resampling_plan = cont_plan
        ),
        error = function(e) list(pred = rep(NA_real_, nrow(X)),
                                 errors = conditionMessage(e),
                                 n_failed = nrow(X), n_folds = length(plan$folds),
                                 elapsed_sec = NA_real_,
                                 resampling = plan$resampling)
      )
      results[[row$candidate_key]]$candidate_key <- row$candidate_key
      results[[row$candidate_key]]$algo_key <- row$algo_key
      results[[row$candidate_key]]$algo_label <- reg[[row$algo_key]]$label
    }
    cont$results <- results
    cont$resampling_manifest <- plan$manifest
  }
  n_levels <- max(y)
  metrics <- lapply(cont$results, function(res) .ordinal_metrics(y, res$pred, n_levels))
  metric_df <- as.data.frame(do.call(rbind, metrics), stringsAsFactors = FALSE)
  cont$summary$qwk <- metric_df$qwk
  cont$summary$accuracy <- metric_df$accuracy
  cont$summary$balanced_accuracy <- metric_df$balanced_accuracy
  cont$summary$class_mae <- metric_df$class_mae
  cont$summary$score_rmse <- metric_df$score_rmse
  cont$summary$spearman <- metric_df$spearman
  cont$summary <- cont$summary[order(-cont$summary$qwk, cont$summary$class_mae,
                                     cont$summary$candidate_key,
                                     na.last = TRUE), ]
  class(cont) <- "automlr_ordinal_resample_set"
  cont$n_levels <- n_levels
  cont
}
