.continuous_validate_y <- function(y) {
  y <- as.numeric(y)
  if (any(!is.finite(y))) {
    stop("Continuous outcome `y` must be numeric and finite.", call. = FALSE)
  }
  if (length(y) < 3L || stats::sd(y) == 0) {
    stop("Continuous outcome `y` must contain at least 3 varying values.",
         call. = FALSE)
  }
  y
}

#' Root mean squared error for continuous predictions.
#' @param y Observed numeric outcome.
#' @param pred Predicted numeric outcome.
#' @return A numeric scalar.
#' @export
continuous_rmse <- function(y, pred) {
  y <- as.numeric(y); pred <- as.numeric(pred)
  ok <- is.finite(y) & is.finite(pred)
  if (!any(ok)) return(NA_real_)
  sqrt(mean((y[ok] - pred[ok])^2))
}

#' Mean absolute error for continuous predictions.
#' @param y Observed numeric outcome.
#' @param pred Predicted numeric outcome.
#' @return A numeric scalar.
#' @export
continuous_mae <- function(y, pred) {
  y <- as.numeric(y); pred <- as.numeric(pred)
  ok <- is.finite(y) & is.finite(pred)
  if (!any(ok)) return(NA_real_)
  mean(abs(y[ok] - pred[ok]))
}

#' Coefficient of determination for continuous predictions.
#' @param y Observed numeric outcome.
#' @param pred Predicted numeric outcome.
#' @return A numeric scalar.
#' @export
continuous_r2 <- function(y, pred) {
  y <- as.numeric(y); pred <- as.numeric(pred)
  ok <- is.finite(y) & is.finite(pred)
  if (sum(ok) < 2L) return(NA_real_)
  denom <- sum((y[ok] - mean(y[ok]))^2)
  if (!is.finite(denom) || denom == 0) return(NA_real_)
  1 - sum((y[ok] - pred[ok])^2) / denom
}

#' Correlation between observed and predicted continuous outcomes.
#' @param y Observed numeric outcome.
#' @param pred Predicted numeric outcome.
#' @param method Correlation method.
#' @return A numeric scalar.
#' @export
continuous_cor <- function(y, pred, method = c("pearson", "spearman")) {
  method <- match.arg(method)
  y <- as.numeric(y); pred <- as.numeric(pred)
  ok <- is.finite(y) & is.finite(pred)
  if (sum(ok) < 3L) return(NA_real_)
  suppressWarnings(stats::cor(y[ok], pred[ok], method = method))
}

.continuous_metrics <- function(y, pred) {
  c(
    rmse = continuous_rmse(y, pred),
    mae = continuous_mae(y, pred),
    r2 = continuous_r2(y, pred),
    pearson = continuous_cor(y, pred, "pearson"),
    spearman = continuous_cor(y, pred, "spearman"),
    n_complete = sum(is.finite(y) & is.finite(pred))
  )
}

.continuous_make_resampling_plan <- function(y, params = continuousmlr_parameters()) {
  y <- .continuous_validate_y(y)
  n <- length(y)
  resampling <- params$resampling %||% "loocv"
  if (resampling == "loocv") {
    folds <- lapply(seq_len(n), function(i) list(
      id = sprintf("LOOCV_%03d", i), repeat_id = 1L, fold = i, test = i
    ))
  } else {
    k <- min(max(2L, as.integer(params$k_folds %||% 5L)), n)
    reps <- if (resampling == "repeated_kfold") {
      as.integer(params$repeats %||% 1L)
    } else {
      1L
    }
    folds <- list()
    for (r in seq_len(reps)) {
      set.seed(derive_seed(params$seed %||% 1L, r, "continuous_kfold"))
      idx <- sample.int(n)
      split_idx <- split(idx, rep(seq_len(k), length.out = n))
      for (j in seq_len(k)) {
        folds[[length(folds) + 1L]] <- list(
          id = sprintf("R%02d_F%02d", r, j),
          repeat_id = r,
          fold = j,
          test = sort(split_idx[[j]])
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

.continuous_resampled_score <- function(X, y, fit_fn, predict_fn,
                                        hparam = list(), seed = NULL,
                                        verbose = FALSE, n_cores = 1L,
                                        resampling_plan = NULL) {
  X <- as.matrix(X)
  y <- .continuous_validate_y(y)
  if (nrow(X) != length(y)) stop("nrow(X) must equal length(y).", call. = FALSE)
  if (is.null(resampling_plan)) {
    resampling_plan <- .continuous_make_resampling_plan(
      y, continuousmlr_parameters(seed = seed %||% 123L, verbose = FALSE)
    )
  }
  folds <- resampling_plan$folds
  pred_sum <- rep(0, length(y))
  pred_n <- rep(0L, length(y))
  errors <- character(0)
  fold_seeds <- if (!is.null(seed)) {
    vapply(seq_along(folds), function(i) derive_seed(seed, folds[[i]]$id,
                                                     "continuous_resample_fold"),
           integer(1))
  } else rep(NA_integer_, length(folds))
  t0 <- Sys.time()
  step <- max(1L, length(folds) %/% 10L)
  fold_eval <- function(i) {
    fold <- folds[[i]]
    test <- fold$test
    train <- setdiff(seq_len(nrow(X)), test)
    tryCatch({
      if (!is.na(fold_seeds[i])) set.seed(fold_seeds[i])
      model <- fit_fn(X[train, , drop = FALSE], y[train], hparam)
      list(index = test,
           pred = as.numeric(predict_fn(model, X[test, , drop = FALSE])))
    }, error = function(e) {
      list(index = test, pred = rep(NA_real_, length(test)),
           error = sprintf("fold %s: %s", fold$id, conditionMessage(e)))
    })
  }
  fold_results <- if (n_cores > 1L) {
    parallel_lapply(seq_along(folds), fold_eval, cores = n_cores)
  } else {
    out <- vector("list", length(folds))
    for (i in seq_along(folds)) {
      out[[i]] <- fold_eval(i)
      if (verbose && (i %% step == 0L || i == length(folds))) {
        log_message(sprintf("  %s %d/%d folds done",
                            resampling_plan$resampling, i, length(folds)))
      }
    }
    out
  }
  for (res in fold_results) {
    if (isTRUE(res$failed)) {
      errors[length(errors) + 1L] <- res$error
      next
    }
    ok <- is.finite(res$pred)
    pred_sum[res$index[ok]] <- pred_sum[res$index[ok]] + res$pred[ok]
    pred_n[res$index[ok]] <- pred_n[res$index[ok]] + 1L
    if (!is.null(res$error)) errors[length(errors) + 1L] <- res$error
  }
  pred <- rep(NA_real_, length(y))
  ok <- pred_n > 0L
  pred[ok] <- pred_sum[ok] / pred_n[ok]
  metrics <- .continuous_metrics(y, pred)
  c(as.list(metrics), list(
    pred = pred,
    n_folds = length(folds),
    n_failed = sum(!is.finite(pred)),
    errors = errors,
    elapsed_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
    resampling = resampling_plan$resampling
  ))
}

#' Evaluate one continuous algorithm by out-of-fold performance.
#' @param algo_key Algorithm key.
#' @param X Feature matrix.
#' @param y Numeric outcome.
#' @param params Output of `continuousmlr_parameters()`.
#' @param hparam Optional hyperparameters.
#' @param candidate_key Optional variant identifier.
#' @param verbose Logical.
#' @param resampling_plan Optional internal resampling plan.
#' @return A list with OOF predictions and metrics.
#' @export
evaluate_continuous_algorithm <- function(algo_key, X, y,
                                          params = continuousmlr_parameters(),
                                          hparam = NULL,
                                          candidate_key = NULL,
                                          verbose = FALSE,
                                          resampling_plan = NULL) {
  reg <- get_continuous_registry()
  if (!algo_key %in% names(reg)) {
    stop(sprintf("Unknown continuous algorithm '%s'. Known: %s",
                 algo_key, paste(names(reg), collapse = ", ")),
         call. = FALSE)
  }
  spec <- reg[[algo_key]]
  if (is.null(hparam)) {
    grid <- spec$grid(params)
    hparam <- if (is.data.frame(grid) && nrow(grid) > 0L) {
      as.list(grid[1L, , drop = FALSE])
    } else list()
  }
  candidate_key <- candidate_key %||% algo_key
  if (is.null(resampling_plan)) {
    resampling_plan <- .continuous_make_resampling_plan(y, params)
  }
  res <- .continuous_resampled_score(
    X, y, spec$fit, spec$predict, hparam = hparam,
    seed = params$seed, verbose = verbose,
    n_cores = params$n_cores %||% 1L,
    resampling_plan = resampling_plan
  )
  c(list(candidate_key = candidate_key, algo_key = algo_key,
         algo_label = spec$label, hparam = hparam), res)
}

#' Evaluate continuous model variants by out-of-fold performance.
#' @param X Feature matrix.
#' @param y Numeric outcome.
#' @param params Output of `continuousmlr_parameters()`.
#' @param algorithms Algorithm keys.
#' @param verbose Logical.
#' @return A list of class `"automlr_continuous_resample_set"`.
#' @export
evaluate_continuous_algorithms <- function(X, y,
                                           params = continuousmlr_parameters(),
                                           algorithms = params$algorithms,
                                           verbose = params$verbose) {
  reg <- get_continuous_registry()
  X <- as.matrix(X)
  y <- .continuous_validate_y(y)
  variants <- .expand_continuous_model_variants(params = params,
                                                algorithms = algorithms)
  hparams <- lapply(seq_len(nrow(variants)), function(i) {
    .continuous_variant_hparam(variants, i, reg, params)
  })
  resampling_plan <- .continuous_make_resampling_plan(y, params)
  results <- vector("list", nrow(variants))
  names(results) <- variants$candidate_key
  for (i in seq_len(nrow(variants))) {
    row <- variants[i, , drop = FALSE]
    if (isTRUE(verbose)) log_message(sprintf("Evaluating %s", row$candidate_key))
    results[[row$candidate_key]] <- tryCatch(
      evaluate_continuous_algorithm(
        row$algo_key, X, y, params = params, hparam = hparams[[i]],
        candidate_key = row$candidate_key, verbose = FALSE,
        resampling_plan = resampling_plan
      ),
      error = function(e) list(
        candidate_key = row$candidate_key,
        algo_key = row$algo_key,
        algo_label = reg[[row$algo_key]]$label,
        hparam = hparams[[i]],
        rmse = NA_real_, mae = NA_real_, r2 = NA_real_,
        pearson = NA_real_, spearman = NA_real_, n_complete = 0,
        pred = rep(NA_real_, nrow(X)), n_folds = length(resampling_plan$folds),
        n_failed = nrow(X), errors = conditionMessage(e),
        elapsed_sec = NA_real_, resampling = resampling_plan$resampling
      )
    )
  }
  summary <- data.frame(
    candidate_key = vapply(results, `[[`, character(1), "candidate_key"),
    algo_key = vapply(results, `[[`, character(1), "algo_key"),
    algo_label = vapply(results, `[[`, character(1), "algo_label"),
    hparam_label = variants$hparam_label[match(names(results),
                                               variants$candidate_key)],
    rmse = vapply(results, `[[`, numeric(1), "rmse"),
    mae = vapply(results, `[[`, numeric(1), "mae"),
    r2 = vapply(results, `[[`, numeric(1), "r2"),
    pearson = vapply(results, `[[`, numeric(1), "pearson"),
    spearman = vapply(results, `[[`, numeric(1), "spearman"),
    n_complete = vapply(results, function(x) as.numeric(x$n_complete), numeric(1)),
    n_folds = vapply(results, `[[`, integer(1), "n_folds"),
    n_failed = vapply(results, `[[`, integer(1), "n_failed"),
    failure_rate = vapply(results, function(x) x$n_failed / length(y),
                          numeric(1)),
    pred_sd = vapply(results, function(x) stats::sd(x$pred, na.rm = TRUE),
                     numeric(1)),
    elapsed_sec = vapply(results, function(x) as.numeric(x$elapsed_sec),
                         numeric(1)),
    resampling = vapply(results, function(x) x$resampling %||% resampling_plan$resampling,
                        character(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  summary <- summary[order(summary$rmse, -summary$r2,
                           summary$candidate_key, na.last = TRUE), ]
  structure(
    list(summary = summary, results = results, variants = variants,
         params = params, resampling_manifest = resampling_plan$manifest),
    class = "automlr_continuous_resample_set"
  )
}
