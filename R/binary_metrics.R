.binary_validate_y <- function(y) {
  y <- as.integer(y)
  if (!all(stats::na.omit(y) %in% c(0L, 1L))) {
    stop("Binary outcome `y` must be coded as 0/1.", call. = FALSE)
  }
  if (length(unique(stats::na.omit(y))) != 2L) {
    stop("Binary outcome `y` must contain both classes.", call. = FALSE)
  }
  y
}

#' ROC AUC for binary outcomes.
#'
#' @param y Binary 0/1 outcome.
#' @param prob Predicted probability for the positive class.
#' @return Scalar ROC AUC, or `NA_real_` when not estimable.
#' @export
binary_auc <- function(y, prob) {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  n_pos <- sum(y == 1L)
  n_neg <- sum(y == 0L)
  if (n_pos == 0L || n_neg == 0L) return(NA_real_)
  ranks <- rank(prob, ties.method = "average")
  auc <- (sum(ranks[y == 1L]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
  as.numeric(auc)
}

#' Precision-recall AUC for binary outcomes.
#'
#' @param y Binary 0/1 outcome.
#' @param prob Predicted probability for the positive class.
#' @return Scalar PR-AUC, or `NA_real_` when not estimable.
#' @export
binary_pr_auc <- function(y, prob) {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  n_pos <- sum(y == 1L)
  if (n_pos == 0L || length(y) < 2L) return(NA_real_)
  ord <- order(-prob, seq_along(prob))
  y <- y[ord]
  tp <- cumsum(y == 1L)
  fp <- cumsum(y == 0L)
  recall <- tp / n_pos
  precision <- tp / pmax(tp + fp, 1L)
  recall <- c(0, recall)
  precision <- c(1, precision)
  sum(diff(recall) * (precision[-1L] + precision[-length(precision)]) / 2)
}

binary_brier <- function(y, prob) {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  if (sum(ok) == 0L) return(NA_real_)
  mean((prob[ok] - y[ok])^2)
}

binary_threshold_metrics <- function(y, prob, threshold = 0.5) {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  if (length(y) == 0L) {
    return(data.frame(threshold = threshold, accuracy = NA_real_,
                      balanced_accuracy = NA_real_, sensitivity = NA_real_,
                      specificity = NA_real_, precision = NA_real_,
                      f1 = NA_real_, mcc = NA_real_,
                      tp = NA_integer_, fp = NA_integer_,
                      tn = NA_integer_, fn = NA_integer_))
  }
  pred <- as.integer(prob >= threshold)
  tp <- sum(pred == 1L & y == 1L)
  fp <- sum(pred == 1L & y == 0L)
  tn <- sum(pred == 0L & y == 0L)
  fn <- sum(pred == 0L & y == 1L)
  sens <- if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_
  spec <- if ((tn + fp) > 0L) tn / (tn + fp) else NA_real_
  prec <- if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_
  f1 <- if (is.finite(prec) && is.finite(sens) && (prec + sens) > 0) {
    2 * prec * sens / (prec + sens)
  } else {
    NA_real_
  }
  denom <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- if (is.finite(denom) && denom > 0) {
    (tp * tn - fp * fn) / denom
  } else {
    NA_real_
  }
  data.frame(
    threshold = threshold,
    accuracy = (tp + tn) / length(y),
    balanced_accuracy = mean(c(sens, spec), na.rm = TRUE),
    sensitivity = sens,
    specificity = spec,
    precision = prec,
    f1 = f1,
    mcc = mcc,
    tp = tp, fp = fp, tn = tn, fn = fn,
    stringsAsFactors = FALSE
  )
}

.binary_best_youden_threshold <- function(y, prob) {
  prob <- as.numeric(prob)
  y <- as.integer(y)
  ok <- is.finite(prob) & !is.na(y)
  prob <- prob[ok]
  y <- y[ok]
  if (length(prob) == 0L || length(unique(y)) != 2L) return(0.5)
  thresholds <- sort(unique(prob))
  vals <- vapply(thresholds, function(th) {
    met <- binary_threshold_metrics(y, prob, threshold = th)
    met$sensitivity + met$specificity - 1
  }, numeric(1))
  best <- thresholds[which.max(vals)]
  if (!is.finite(best)) 0.5 else as.numeric(best)
}

.binary_threshold_from_method <- function(y, prob, method) {
  switch(method,
         youden = .binary_best_youden_threshold(y, prob),
         fixed_0.5 = 0.5,
         0.5)
}

.binary_roc_curve <- function(y, prob, model = "model", cohort = "Overall") {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  thresholds <- sort(unique(c(Inf, prob, -Inf)), decreasing = TRUE)
  rows <- lapply(thresholds, function(th) {
    pred <- as.integer(prob >= th)
    tp <- sum(pred == 1L & y == 1L)
    fp <- sum(pred == 1L & y == 0L)
    tn <- sum(pred == 0L & y == 0L)
    fn <- sum(pred == 0L & y == 1L)
    data.frame(
      model = model,
      cohort = cohort,
      threshold = th,
      false_positive_rate = if ((fp + tn) > 0L) fp / (fp + tn) else NA_real_,
      sensitivity = if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.binary_pr_curve <- function(y, prob, model = "model", cohort = "Overall") {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  thresholds <- sort(unique(c(Inf, prob, -Inf)), decreasing = TRUE)
  rows <- lapply(thresholds, function(th) {
    pred <- as.integer(prob >= th)
    tp <- sum(pred == 1L & y == 1L)
    fp <- sum(pred == 1L & y == 0L)
    fn <- sum(pred == 0L & y == 1L)
    data.frame(
      model = model,
      cohort = cohort,
      threshold = th,
      recall = if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_,
      precision = if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.binary_calibration_table <- function(y, prob, groups = 5L,
                                      model = "model", cohort = "Overall") {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  if (length(prob) == 0L) return(data.frame())
  q <- unique(stats::quantile(prob, probs = seq(0, 1, length.out = groups + 1L),
                              na.rm = TRUE, type = 8))
  if (length(q) < 2L) {
    bin <- rep(1L, length(prob))
  } else {
    bin <- cut(prob, breaks = q, include.lowest = TRUE, labels = FALSE)
  }
  rows <- lapply(sort(unique(bin)), function(b) {
    idx <- which(bin == b)
    data.frame(
      model = model,
      cohort = cohort,
      bin = b,
      n = length(idx),
      predicted = mean(prob[idx], na.rm = TRUE),
      observed = mean(y[idx] == 1L, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.binary_stability_diagnostics <- function(y, prob, groups = NULL,
                                          n_resamples = 0L,
                                          fraction = 0.80,
                                          seed = NULL) {
  values <- numeric(0)
  if (!is.null(groups)) {
    groups <- as.factor(groups)
    for (level in levels(groups)) {
      idx <- which(groups == level)
      val <- binary_auc(y[idx], prob[idx])
      if (is.finite(val)) values <- c(values, val)
    }
  }
  n_resamples <- max(0L, as.integer(n_resamples))
  if (n_resamples > 0L) {
    n <- length(prob)
    size <- max(2L, min(n, floor(n * fraction)))
    if (!is.null(seed)) set.seed(as.integer(seed))
    for (b in seq_len(n_resamples)) {
      idx <- sample.int(n, size = size, replace = FALSE)
      val <- binary_auc(y[idx], prob[idx])
      if (is.finite(val)) values <- c(values, val)
    }
  }
  if (length(values) == 0L) {
    return(c(stability_n = 0, stability_auc_mean = NA_real_,
             stability_auc_sd = NA_real_, stability_auc_min = NA_real_,
             stability_score = NA_real_))
  }
  sd_val <- if (length(values) > 1L) stats::sd(values) else 0
  mean_val <- mean(values)
  c(stability_n = length(values),
    stability_auc_mean = mean_val,
    stability_auc_sd = sd_val,
    stability_auc_min = min(values),
    stability_score = mean_val - sd_val)
}

.binary_make_resampling_plan <- function(y, params = binarymlr_parameters()) {
  y <- .binary_validate_y(y)
  n <- length(y)
  resampling <- params$resampling %||% "loocv"
  if (resampling == "loocv") {
    folds <- lapply(seq_len(n), function(i) list(
      id = sprintf("LOOCV_%03d", i), repeat_id = 1L, fold = i,
      test = i
    ))
  } else {
    class_counts <- table(y)
    k <- min(as.integer(params$k_folds %||% 5L), min(class_counts))
    k <- max(2L, k)
    reps <- if (resampling == "repeated_kfold") {
      as.integer(params$repeats %||% 1L)
    } else {
      1L
    }
    folds <- list()
    for (r in seq_len(reps)) {
      set.seed(derive_seed(params$seed %||% 1L, r, "binary_kfold"))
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
          repeat_id = r,
          fold = j,
          test = sort(buckets[[j]])
        )
      }
    }
  }
  manifest <- do.call(rbind, lapply(folds, function(fold) {
    data.frame(
      fold_id = fold$id,
      repeat_id = fold$repeat_id,
      fold = fold$fold,
      sample_index = fold$test,
      stringsAsFactors = FALSE
    )
  }))
  list(resampling = resampling, folds = folds, manifest = manifest)
}

.binary_resampled_auc <- function(X, y, fit_fn, predict_fn,
                                  hparam = list(), seed = NULL,
                                  verbose = FALSE, n_cores = 1L,
                                  resampling_plan = NULL) {
  stopifnot(is.matrix(X) || is.data.frame(X))
  X <- as.matrix(X)
  y <- .binary_validate_y(y)
  if (nrow(X) != length(y)) stop("nrow(X) must equal length(y).", call. = FALSE)
  if (is.null(resampling_plan)) {
    resampling_plan <- .binary_make_resampling_plan(
      y, binarymlr_parameters(seed = seed %||% 123L, verbose = FALSE)
    )
  }
  folds <- resampling_plan$folds
  prob_sum <- rep(0, length(y))
  prob_n <- rep(0L, length(y))
  errors <- character(0)
  fold_seeds <- if (!is.null(seed)) {
    vapply(seq_along(folds), function(i) derive_seed(seed, folds[[i]]$id,
                                                     "binary_resample_fold"),
           integer(1))
  } else {
    rep(NA_integer_, length(folds))
  }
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
           prob = as.numeric(predict_fn(model, X[test, , drop = FALSE])))
    }, error = function(e) {
      list(index = test, prob = rep(NA_real_, length(test)),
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
    ok <- is.finite(res$prob)
    prob_sum[res$index[ok]] <- prob_sum[res$index[ok]] + res$prob[ok]
    prob_n[res$index[ok]] <- prob_n[res$index[ok]] + 1L
    if (!is.null(res$error)) errors[length(errors) + 1L] <- res$error
  }
  prob <- rep(NA_real_, length(y))
  ok <- prob_n > 0L
  prob[ok] <- prob_sum[ok] / prob_n[ok]
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  list(
    auc = binary_auc(y, prob),
    pr_auc = binary_pr_auc(y, prob),
    brier = binary_brier(y, prob),
    prob = prob,
    n_folds = length(folds),
    n_failed = sum(!is.finite(prob)),
    errors = errors,
    elapsed_sec = elapsed,
    resampling = resampling_plan$resampling
  )
}

#' Leave-one-out cross-validation AUC for one binary algorithm.
#'
#' @param X Numeric feature matrix.
#' @param y Binary 0/1 outcome.
#' @param fit_fn Function `(X_train, y_train, hparam) -> model`.
#' @param predict_fn Function `(model, X_test) -> positive-class probability`.
#' @param hparam Hyperparameter list.
#' @param seed Optional seed.
#' @param verbose Logical.
#' @param n_cores Integer number of fold workers.
#' @return A list with AUC, PR-AUC, Brier score, probabilities, and failures.
#' @export
loocv_auc <- function(X, y, fit_fn, predict_fn,
                      hparam = list(), seed = NULL, verbose = FALSE,
                      n_cores = 1L) {
  plan <- .binary_make_resampling_plan(
    y, binarymlr_parameters(seed = seed %||% 123L, resampling = "loocv",
                            verbose = FALSE)
  )
  .binary_resampled_auc(X, y, fit_fn, predict_fn, hparam = hparam,
                        seed = seed, verbose = verbose, n_cores = n_cores,
                        resampling_plan = plan)
}

#' Evaluate one binary algorithm by LOOCV AUC.
#' @param algo_key Algorithm key.
#' @param X Feature matrix.
#' @param y Binary 0/1 outcome.
#' @param params Output of `binarymlr_parameters()`.
#' @param hparam Optional hyperparameters.
#' @param candidate_key Optional variant identifier.
#' @param verbose Logical.
#' @param resampling_plan Optional internal resampling plan.
#' @return A list with LOOCV results and metadata.
#' @export
evaluate_binary_algorithm_loocv <- function(algo_key, X, y,
                                            params = binarymlr_parameters(),
                                            hparam = NULL,
                                            candidate_key = NULL,
                                            verbose = FALSE,
                                            resampling_plan = NULL) {
  reg <- get_binary_registry()
  if (!algo_key %in% names(reg)) {
    stop(sprintf("Unknown binary algorithm '%s'. Known: %s",
                 algo_key, paste(names(reg), collapse = ", ")),
         call. = FALSE)
  }
  spec <- reg[[algo_key]]
  if (is.null(hparam)) {
    grid <- spec$grid(params)
    hparam <- if (is.data.frame(grid) && nrow(grid) > 0L) {
      as.list(grid[1L, , drop = FALSE])
    } else {
      list()
    }
  }
  candidate_key <- candidate_key %||% algo_key
  if (is.null(resampling_plan)) {
    resampling_plan <- .binary_make_resampling_plan(y, params)
  }
  res <- .binary_resampled_auc(
    X, y, spec$fit, spec$predict,
    hparam = hparam, seed = params$seed,
    verbose = verbose,
    n_cores = params$n_cores %||% 1L,
    resampling_plan = resampling_plan
  )
  c(list(candidate_key = candidate_key, algo_key = algo_key,
         algo_label = spec$label, hparam = hparam), res)
}

#' Evaluate binary model variants by LOOCV AUC.
#'
#' @param X Feature matrix.
#' @param y Binary 0/1 outcome.
#' @param params Output of `binarymlr_parameters()`.
#' @param algorithms Algorithm keys.
#' @param stability_groups Optional cohort labels.
#' @param stability_resamples Optional stability resamples.
#' @param stability_fraction Stability subsample fraction.
#' @param verbose Logical.
#' @return A list of class `"automlr_binary_loocv_set"`.
#' @export
evaluate_binary_algorithms_loocv <- function(X, y,
                                             params = binarymlr_parameters(),
                                             algorithms = params$algorithms,
                                             stability_groups = NULL,
                                             stability_resamples = params$stability_resamples %||% 0L,
                                             stability_fraction = params$stability_fraction %||% 0.80,
                                             verbose = params$verbose) {
  reg <- get_binary_registry()
  X <- as.matrix(X)
  y <- .binary_validate_y(y)
  resampling_plan <- .binary_make_resampling_plan(y, params)
  variants <- .expand_binary_model_variants(params = params,
                                            algorithms = algorithms)
  hparams <- lapply(seq_len(nrow(variants)), function(i) {
    .binary_variant_hparam(variants, i, reg, params)
  })
  results <- vector("list", nrow(variants))
  names(results) <- variants$candidate_key
  for (i in seq_len(nrow(variants))) {
    row <- variants[i, , drop = FALSE]
    if (isTRUE(verbose)) {
      log_message(sprintf("Evaluating %s (%s)", row$candidate_key,
                          row$hparam_label))
    }
    results[[row$candidate_key]] <- tryCatch(
      evaluate_binary_algorithm_loocv(
        row$algo_key, X, y, params = params, hparam = hparams[[i]],
        candidate_key = row$candidate_key, verbose = FALSE,
        resampling_plan = resampling_plan
      ),
      error = function(e) list(
        candidate_key = row$candidate_key,
        algo_key = row$algo_key,
        algo_label = reg[[row$algo_key]]$label,
        hparam = hparams[[i]],
        auc = NA_real_,
        pr_auc = NA_real_,
        brier = NA_real_,
        prob = rep(NA_real_, nrow(X)),
        n_folds = nrow(X),
        n_failed = nrow(X),
        errors = conditionMessage(e),
        elapsed_sec = NA_real_,
        resampling = resampling_plan$resampling
      )
    )
  }
  stability <- lapply(results, function(res) {
    .binary_stability_diagnostics(
      y, res$prob, groups = stability_groups,
      n_resamples = stability_resamples,
      fraction = stability_fraction,
      seed = derive_seed(params$seed %||% 1L, res$candidate_key,
                         "binary_single_stability")
    )
  })
  stability_df <- as.data.frame(do.call(rbind, stability),
                                stringsAsFactors = FALSE)
  summary <- data.frame(
    candidate_key = vapply(results, `[[`, character(1), "candidate_key"),
    algo_key = vapply(results, `[[`, character(1), "algo_key"),
    algo_label = vapply(results, `[[`, character(1), "algo_label"),
    hparam_label = variants$hparam_label[match(names(results),
                                               variants$candidate_key)],
    auc = vapply(results, `[[`, numeric(1), "auc"),
    pr_auc = vapply(results, `[[`, numeric(1), "pr_auc"),
    brier = vapply(results, `[[`, numeric(1), "brier"),
    n_folds = vapply(results, `[[`, integer(1), "n_folds"),
    n_failed = vapply(results, `[[`, integer(1), "n_failed"),
    failure_rate = vapply(results, function(x) {
      denom <- length(x$prob %||% numeric(0))
      if (denom == 0L) denom <- x$n_folds %||% 1L
      x$n_failed / denom
    }, numeric(1)),
    prob_sd = vapply(results, function(x) stats::sd(x$prob, na.rm = TRUE),
                     numeric(1)),
    elapsed_sec = vapply(results, function(x) as.numeric(x$elapsed_sec),
                         numeric(1)),
    resampling = vapply(results, function(x) x$resampling %||% resampling_plan$resampling,
                        character(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  summary <- cbind(summary, stability_df)
  summary <- summary[order(-summary$auc, -summary$stability_score,
                           summary$candidate_key, na.last = TRUE), ]
  structure(
    list(summary = summary, results = results, variants = variants,
         params = params, resampling_manifest = resampling_plan$manifest),
    class = "automlr_binary_loocv_set"
  )
}
