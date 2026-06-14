#' Harrell's C-index from (time, status, risk) triples.
#'
#' Thin wrapper around `survival::concordance()` with `reverse = TRUE`,
#' i.e. higher `risk` is interpreted as higher hazard.
#'
#' Returns `NA_real_` if there are fewer than 2 non-missing risks or no events.
#' @noRd
cindex_harrell <- function(time, status, risk) {
  stopifnot(length(time) == length(status), length(time) == length(risk))
  ok <- !is.na(risk) & !is.na(time) & !is.na(status)
  if (sum(ok) < 2L) return(NA_real_)
  if (sum(status[ok] == 1, na.rm = TRUE) < 1L) return(NA_real_)
  cc <- survival::concordance(
    survival::Surv(time[ok], status[ok]) ~ risk[ok],
    reverse = TRUE
  )
  as.numeric(cc$concordance)
}

#' Leave-one-out cross-validation C-index for one survival algorithm.
#'
#' Loops over every sample, fits the model on the remaining `n-1`, predicts
#' the held-out one, then computes Harrell's C-index on the full vector of
#' held-out risk scores. Any fold that errors records `NA` for that sample
#' and the error message; the C-index is computed on the remaining folds.
#'
#' @param X Numeric matrix or data.frame of features (`n x p`).
#' @param y A `survival::Surv` object of length `n`.
#' @param fit_fn Function `(X_train, y_train, hparam) -> model`.
#' @param predict_fn Function `(model, X_test) -> numeric risk score` (one per
#'   row of `X_test`). Higher score = higher hazard.
#' @param hparam Named list of hyperparameters passed to `fit_fn`. Use `list()`
#'   for algorithms that tune internally.
#' @param seed Integer seed set once before the loop for reproducibility;
#'   `NULL` leaves the RNG untouched.
#' @param verbose Logical, print a progress message every ~10%.
#' @param n_cores Integer, number of workers for fold-level parallelism.
#'
#' @return A list with components:
#' \describe{
#'   \item{cindex}{Scalar Harrell's C-index on the aggregated predictions.}
#'   \item{risk}{Numeric vector of length `n` with per-sample LOOCV risk
#'     scores (`NA` where the fold errored).}
#'   \item{n_folds}{`n`.}
#'   \item{n_failed}{Number of folds that errored.}
#'   \item{errors}{Character vector of error messages (may be length 0).}
#'   \item{elapsed_sec}{Wall-clock seconds.}
#' }
#' @export
loocv_cindex <- function(X, y, fit_fn, predict_fn,
                         hparam = list(), seed = NULL, verbose = FALSE,
                         n_cores = 1L) {
  stopifnot(is.matrix(X) || is.data.frame(X), inherits(y, "Surv"))
  X <- as.matrix(X)
  n <- nrow(X)
  if (n != length(y)) stop("nrow(X) must equal length(y).")
  n_cores <- max(1L, as.integer(n_cores))

  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  risk <- rep(NA_real_, n)
  errors <- character(0)
  fold_seeds <- if (!is.null(seed)) {
    vapply(seq_len(n), function(i) derive_seed(seed, i, "loocv_fold"), integer(1))
  } else {
    rep(NA_integer_, n)
  }

  t0 <- Sys.time()
  step <- max(1L, n %/% 10L)
  fold_eval <- function(i) {
    X_tr <- X[-i, , drop = FALSE]
    y_tr <- y[-i]
    X_te <- X[i, , drop = FALSE]

    tryCatch({
      if (!is.na(fold_seeds[i])) set.seed(fold_seeds[i])
      model <- fit_fn(X_tr, y_tr, hparam)
      list(index = i, risk = as.numeric(predict_fn(model, X_te))[1L])
    }, error = function(e) {
      list(index = i, risk = NA_real_,
           error = sprintf("fold %d: %s", i, conditionMessage(e)))
    })
  }

  fold_results <- if (n_cores > 1L) {
    .automlr_log(sprintf("  LOOCV %d folds on %d cores", n, n_cores),
                 verbose = verbose)
    parallel_lapply(seq_len(n), fold_eval, cores = n_cores)
  } else {
    out <- vector("list", n)
    for (i in seq_len(n)) {
      out[[i]] <- fold_eval(i)
      if (verbose && (i %% step == 0L || i == n)) {
        log_message(sprintf("  LOOCV %d/%d done", i, n))
      }
    }
    out
  }

  for (res in fold_results) {
    if (isTRUE(res$failed)) {
      errors[length(errors) + 1L] <- res$error
      next
    }
    risk[res$index] <- res$risk
    if (!is.null(res$error)) errors[length(errors) + 1L] <- res$error
  }
  t1 <- Sys.time()

  list(
    cindex = cindex_harrell(time_vec, status_vec, risk),
    risk = risk,
    n_folds = n,
    n_failed = sum(is.na(risk)),
    errors = errors,
    elapsed_sec = as.numeric(difftime(t1, t0, units = "secs"))
  )
}

#' Run LOOCV for a named algorithm in the registry.
#'
#' Convenience wrapper: looks up `algo_key` in `get_surv_registry()`, takes the
#' first row of `grid(params)` as the hyperparameters, and calls
#' `loocv_cindex()`.
#'
#' @param algo_key Character, one of `list_surv_algorithms()`.
#' @param X Feature matrix.
#' @param y `survival::Surv` object.
#' @param params Output of `automlr_parameters()`; used to pick the grid row.
#' @param hparam Optional named list of hyperparameters. If `NULL`, the first
#'   row of the registry grid is used.
#' @param candidate_key Optional identifier for this algorithm + hyperparameter
#'   variant.
#' @param verbose Logical.
#' @return A list — the output of `loocv_cindex()` plus `algo_key`,
#'   `algo_label`, `candidate_key`, and `hparam` used.
#' @export
evaluate_algorithm_loocv <- function(algo_key, X, y, params = automlr_parameters(),
                                     hparam = NULL, candidate_key = NULL,
                                     verbose = FALSE) {
  reg <- get_surv_registry()
  if (!algo_key %in% names(reg))
    stop(sprintf("Unknown algorithm '%s'. Known: %s",
                 algo_key, paste(names(reg), collapse = ", ")),
         call. = FALSE)
  spec <- reg[[algo_key]]

  if (is.null(hparam)) {
    grid <- spec$grid(params)
    hparam <- if (is.data.frame(grid) && nrow(grid) > 0) as.list(grid[1L, , drop = FALSE]) else list()
  }
  candidate_key <- candidate_key %||% algo_key

  if (identical(algo_key, "surv_svm") &&
      identical(params$surv_svm_resampling %||% "kfold", "kfold")) {
    plan <- .surv_make_kfold_plan(
      y,
      k_folds = params$surv_svm_k_folds %||% 5L,
      seed = derive_seed(params$seed %||% 1L, candidate_key, "surv_svm_kfold")
    )
    res <- .surv_resampled_cindex(
      X, y, spec$fit, spec$predict,
      hparam = hparam, seed = params$seed, verbose = verbose,
      n_cores = params$n_cores %||% 1L,
      resampling_plan = plan
    )
  } else {
    res <- loocv_cindex(X, y, spec$fit, spec$predict,
                        hparam = hparam, seed = params$seed, verbose = verbose,
                        n_cores = params$n_cores %||% 1L)
    res$resampling <- "loocv"
  }
  c(list(candidate_key = candidate_key, algo_key = algo_key,
         algo_label = spec$label, hparam = hparam), res)
}

.surv_make_kfold_plan <- function(y, k_folds = 5L, seed = 123L) {
  stopifnot(inherits(y, "Surv"))
  n <- length(y)
  if (n < 4L) {
    folds <- lapply(seq_len(n), function(i) list(id = sprintf("LOOCV_%03d", i),
                                                 test = i))
    return(list(resampling = "loocv", folds = folds))
  }
  k <- min(as.integer(k_folds %||% 5L), floor(n / 2))
  k <- max(2L, k)
  status <- as.integer(y[, "status"])
  buckets <- vector("list", k)
  set.seed(seed %||% 123L)
  by_status <- split(seq_len(n), status)
  for (idx in by_status) {
    idx <- sample(idx)
    grp <- split(idx, rep(seq_len(k), length.out = length(idx)))
    for (j in seq_len(k)) {
      buckets[[j]] <- c(buckets[[j]], if (j <= length(grp)) grp[[j]] else integer(0))
    }
  }
  folds <- lapply(seq_len(k), function(j) {
    list(id = sprintf("K%02d", j), test = sort(buckets[[j]]))
  })
  folds <- folds[vapply(folds, function(fold) length(fold$test) > 0L, logical(1))]
  list(resampling = "kfold", folds = folds)
}

.surv_resampled_cindex <- function(X, y, fit_fn, predict_fn,
                                   hparam = list(), seed = NULL,
                                   verbose = FALSE, n_cores = 1L,
                                   resampling_plan = NULL) {
  stopifnot(is.matrix(X) || is.data.frame(X), inherits(y, "Surv"))
  X <- as.matrix(X)
  if (nrow(X) != length(y)) stop("nrow(X) must equal length(y).", call. = FALSE)
  if (is.null(resampling_plan)) {
    resampling_plan <- .surv_make_kfold_plan(y, k_folds = 5L,
                                             seed = seed %||% 123L)
  }
  folds <- resampling_plan$folds
  risk <- rep(NA_real_, length(y))
  errors <- character(0)
  fold_seeds <- if (!is.null(seed)) {
    vapply(seq_along(folds), function(i) derive_seed(seed, folds[[i]]$id,
                                                     "surv_resample_fold"),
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
      pred <- as.numeric(predict_fn(model, X[test, , drop = FALSE]))
      if (length(pred) != length(test)) {
        stop("Prediction length did not match held-out fold size.", call. = FALSE)
      }
      list(index = test, risk = pred)
    }, error = function(e) {
      list(index = test, risk = rep(NA_real_, length(test)),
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
    risk[res$index] <- res$risk
    if (!is.null(res$error)) errors[length(errors) + 1L] <- res$error
  }
  list(
    cindex = cindex_harrell(as.numeric(y[, "time"]), as.integer(y[, "status"]), risk),
    risk = risk,
    n_folds = length(folds),
    n_failed = sum(!is.finite(risk)),
    errors = errors,
    elapsed_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
    resampling = resampling_plan$resampling
  )
}
