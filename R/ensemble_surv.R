.hparam_label <- function(hparam) {
  if (length(hparam) == 0) return("default")
  paste(sprintf("%s=%s", names(hparam), unlist(hparam, use.names = FALSE)),
        collapse = ",")
}

.expand_model_variants <- function(params = automlr_parameters(),
                                   algorithms = params$algorithms) {
  reg <- get_surv_registry()
  unknown <- setdiff(algorithms, names(reg))
  if (length(unknown) > 0) {
    stop(sprintf("Unknown algorithm(s): %s", paste(unknown, collapse = ", ")),
         call. = FALSE)
  }

  rows <- lapply(algorithms, function(algo_key) {
    spec <- reg[[algo_key]]
    grid <- spec$grid(params)
    if (!is.data.frame(grid) || nrow(grid) == 0) grid <- data.frame(.default = TRUE)
    do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
      hparam <- as.list(grid[i, , drop = FALSE])
      data.frame(
        candidate_key = sprintf("%s__v%02d", algo_key, i),
        algo_key = algo_key,
        algo_label = spec$label,
        variant_index = i,
        hparam_label = .hparam_label(hparam),
        stringsAsFactors = FALSE
      )
    }))
  })
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

#' List concrete model variants generated from algorithm grids.
#'
#' Each row is one candidate model that can enter a model combination. Multiple
#' rows can come from the same base algorithm when its registry grid contains
#' multiple hyperparameter settings.
#'
#' @param params Output of `automlr_parameters()`.
#' @param algorithms Character vector of registry keys.
#' @return A data.frame of candidate model variants.
#' @export
list_model_variants <- function(params = automlr_parameters(),
                                algorithms = params$algorithms) {
  .expand_model_variants(params = params, algorithms = algorithms)
}

#' Count model combinations without fitting models.
#'
#' @param params Output of `automlr_parameters()`.
#' @param algorithms Character vector of registry keys.
#' @param min_size Minimum combination size.
#' @param max_size Maximum combination size.
#' @param allow_same_algorithm Logical, allow two variants from the same base
#'   algorithm to appear in one combination.
#' @return A list with candidate and combination counts.
#' @export
count_surv_combinations <- function(params = automlr_parameters(),
                                    algorithms = params$algorithms,
                                    min_size = 2L,
                                    max_size = 2L,
                                    allow_same_algorithm = FALSE) {
  variants <- list_model_variants(params = params, algorithms = algorithms)
  n <- nrow(variants)
  min_size <- max(1L, as.integer(min_size))
  max_size <- min(as.integer(max_size), n)
  by_size <- if (n == 0 || min_size > max_size) {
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

#' Evaluate multiple survival model variants by LOOCV C-index.
#'
#' @param X Feature matrix, or an `"automlr_input"` object returned by
#'   `prepare_cohort_input()`.
#' @param y `survival::Surv` object. Leave `NULL` when `X` is an
#'   `"automlr_input"` object.
#' @param params Output of `automlr_parameters()`.
#' @param algorithms Character vector of registry keys to expand and evaluate.
#' @param stability_groups Optional group/queue labels used to compute
#'   per-candidate stability diagnostics from out-of-fold risks.
#' @param stability_resamples Number of repeated subsamples for stability
#'   diagnostics.
#' @param stability_fraction Fraction of samples in each stability subsample.
#' @param verbose Logical.
#' @return A list of class `"automlr_loocv_set"` with a summary table and raw
#'   per-candidate results.
#' @export
evaluate_algorithms_loocv <- function(X, y, params = automlr_parameters(),
                                      algorithms = params$algorithms,
                                      stability_groups = NULL,
                                      stability_resamples = params$stability_resamples %||% 0L,
                                      stability_fraction = params$stability_fraction %||% 0.80,
                                      verbose = params$verbose) {
  reg <- get_surv_registry()
  X <- as.matrix(X)
  variants <- .expand_model_variants(params = params, algorithms = algorithms)
  hparams <- lapply(seq_len(nrow(variants)), function(i) {
    .variant_hparam(variants, i, reg, params)
  })

  group_keys <- vapply(seq_len(nrow(variants)), function(i) {
    row <- variants[i, , drop = FALSE]
    .glmnet_group_key(row$algo_key, hparams[[i]]) %||% row$candidate_key
  }, character(1))
  groups <- split(seq_len(nrow(variants)), group_keys)

  results <- vector("list", nrow(variants))
  names(results) <- variants$candidate_key
  for (idx in groups) {
    row <- variants[idx[1L], , drop = FALSE]
    algo_key <- row$algo_key
    if (isTRUE(verbose)) {
      log_message(sprintf("Evaluating %s (%s)", row$candidate_key,
                          if (length(idx) > 1L) "shared LOOCV fit" else row$hparam_label))
    }
    group_res <- if (algo_key %in% c("lasso_cox", "ridge_cox", "enet_cox")) {
      .evaluate_glmnet_group_loocv(idx, variants, hparams, X, y, params, reg,
                                   verbose = FALSE)
    } else {
      out <- lapply(idx, function(i) {
        row_i <- variants[i, , drop = FALSE]
        hp <- hparams[[i]]
        tryCatch(
          evaluate_algorithm_loocv(
            row_i$algo_key, X, y, params = params, hparam = hp,
            candidate_key = row_i$candidate_key, verbose = FALSE
          ),
          error = function(e) list(
            candidate_key = row_i$candidate_key,
            algo_key = row_i$algo_key,
            algo_label = reg[[row_i$algo_key]]$label,
            hparam = hp,
            cindex = NA_real_,
            risk = rep(NA_real_, nrow(X)),
            n_folds = nrow(X),
            n_failed = nrow(X),
            errors = conditionMessage(e),
            elapsed_sec = NA_real_,
            resampling = "failed"
          )
        )
      })
      names(out) <- variants$candidate_key[idx]
      out
    }
    results[names(group_res)] <- group_res
  }

  stability <- lapply(results, function(res) {
    .stability_diagnostics(
      y, res$risk,
      groups = stability_groups,
      n_resamples = stability_resamples,
      fraction = stability_fraction,
      seed = derive_seed(params$seed %||% 1L, res$candidate_key, "single_stability")
    )
  })
  stability_df <- as.data.frame(do.call(rbind, stability), stringsAsFactors = FALSE)

  summary <- data.frame(
    candidate_key = vapply(results, `[[`, character(1), "candidate_key"),
    algo_key = vapply(results, `[[`, character(1), "algo_key"),
    algo_label = vapply(results, `[[`, character(1), "algo_label"),
    hparam_label = variants$hparam_label[match(names(results), variants$candidate_key)],
    cindex = vapply(results, `[[`, numeric(1), "cindex"),
    n_folds = vapply(results, `[[`, integer(1), "n_folds"),
    n_failed = vapply(results, `[[`, integer(1), "n_failed"),
    resampling = vapply(results, function(x) x$resampling %||% "loocv", character(1)),
    failure_rate = vapply(results, function(x) {
      denom <- length(x$risk %||% numeric(0))
      if (denom == 0L) denom <- x$n_folds %||% 1L
      x$n_failed / denom
    }, numeric(1)),
    risk_sd = vapply(results, function(x) stats::sd(x$risk, na.rm = TRUE), numeric(1)),
    elapsed_sec = vapply(results, function(x) as.numeric(x$elapsed_sec), numeric(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  summary <- cbind(summary, stability_df)
  summary <- summary[order(-summary$cindex, -summary$stability_score,
                           summary$candidate_key, na.last = TRUE), ]

  structure(
    list(summary = summary, results = results, variants = variants, params = params),
    class = "automlr_loocv_set"
  )
}

.standardize_risk <- function(risk) {
  out <- as.numeric(risk)
  ok <- is.finite(out)
  scale <- stats::sd(out[ok], na.rm = TRUE)
  if (sum(ok) < 2L || !is.finite(scale) || scale == 0) {
    out[ok] <- 0
    return(out)
  }
  center <- stats::median(out[ok], na.rm = TRUE)
  if (!is.finite(center)) center <- 0
  out[ok] <- (out[ok] - center) / scale
  out
}

.risk_matrix_from_loocv <- function(loocv_set) {
  tab <- loocv_set$summary
  key_col <- if ("candidate_key" %in% names(tab)) "candidate_key" else "algo_key"
  keep <- tab[[key_col]][is.finite(tab$cindex)]
  if (length(keep) == 0) return(matrix(numeric(0), nrow = 0, ncol = 0))
  risk_mat <- vapply(keep, function(candidate_key) {
    .standardize_risk(loocv_set$results[[candidate_key]]$risk)
  }, numeric(length(loocv_set$results[[keep[1L]]]$risk)))
  if (is.null(dim(risk_mat))) {
    risk_mat <- matrix(risk_mat, ncol = 1L, dimnames = list(NULL, keep))
  }
  risk_mat
}

.combo_weights <- function(algo_keys, loocv_set, weight_method) {
  weight_method <- match.arg(weight_method, c("cindex", "equal", "cindex_stability"))
  if (weight_method == "equal") {
    weights <- rep(1, length(algo_keys))
  } else {
    tab <- loocv_set$summary
    key_col <- if ("candidate_key" %in% names(tab)) "candidate_key" else "algo_key"
    cidx <- tab$cindex[match(algo_keys, tab[[key_col]])]
    weights <- pmax(cidx - 0.5, 0)
    if (weight_method == "cindex_stability" && "stability_score" %in% names(tab)) {
      stability <- tab$stability_score[match(algo_keys, tab[[key_col]])]
      stability <- ifelse(is.finite(stability), pmax(stability, 0), 0)
      weights <- weights * stability
    }
    if (!any(weights > 0)) weights <- rep(1, length(algo_keys))
  }
  weights <- weights / sum(weights)
  names(weights) <- algo_keys
  weights
}

.combine_risk <- function(risk_mat, weights) {
  weights <- weights[colnames(risk_mat)]
  as.numeric(risk_mat %*% weights)
}

.variant_hparam <- function(variants, i, reg, params) {
  row <- variants[i, , drop = FALSE]
  grid <- reg[[row$algo_key]]$grid(params)
  if (is.data.frame(grid) && nrow(grid) >= row$variant_index) {
    as.list(grid[row$variant_index, , drop = FALSE])
  } else {
    list()
  }
}

.glmnet_group_key <- function(algo_key, hparam) {
  if (!algo_key %in% c("lasso_cox", "ridge_cox", "enet_cox")) return(NA_character_)
  fit_hparam <- hparam
  fit_hparam$lambda <- NULL
  if (length(fit_hparam) == 0) return(algo_key)
  paste(algo_key,
        paste(sprintf("%s=%s", names(fit_hparam), unlist(fit_hparam, use.names = FALSE)),
              collapse = ","),
        sep = "::")
}

.evaluate_glmnet_group_loocv <- function(indices, variants, hparams, X, y, params,
                                         reg, verbose = FALSE) {
  rows <- variants[indices, , drop = FALSE]
  keys <- rows$candidate_key
  algo_key <- rows$algo_key[1L]
  spec <- reg[[algo_key]]
  n <- nrow(X)
  m <- length(indices)
  risk_mat <- matrix(NA_real_, nrow = n, ncol = m, dimnames = list(NULL, keys))
  errors <- stats::setNames(vector("list", m), keys)
  base_hparam <- hparams[[indices[1L]]]
  n_cores <- max(1L, as.integer(params$n_cores %||% 1L))
  fold_seeds <- if (!is.null(params$seed)) {
    vapply(seq_len(n), function(i) {
      derive_seed(params$seed, paste(algo_key, i), "glmnet_group_loocv")
    }, integer(1))
  } else {
    rep(NA_integer_, n)
  }

  if (isTRUE(verbose)) {
    log_message(sprintf("Evaluating %s shared fit group (%d variant%s)",
                        algo_key, m, if (m == 1L) "" else "s"))
  }

  t0 <- Sys.time()
  fold_eval <- function(i) {
    tryCatch({
      if (!is.na(fold_seeds[i])) set.seed(fold_seeds[i])
      model <- spec$fit(X[-i, , drop = FALSE], y[-i], base_hparam)
      fold_risk <- rep(NA_real_, m)
      fold_errors <- rep(NA_character_, m)
      for (j in seq_len(m)) {
        hp <- hparams[[indices[j]]]
        member_model <- list(fit = model$fit, lambda = hp$lambda %||% model$lambda)
        fold_risk[j] <- tryCatch(
          as.numeric(spec$predict(member_model, X[i, , drop = FALSE]))[1L],
          error = function(e) {
            fold_errors[j] <<- conditionMessage(e)
            NA_real_
          }
        )
      }
      list(index = i, risks = fold_risk, errors = fold_errors)
    }, error = function(e) {
      list(index = i, risks = rep(NA_real_, m),
           errors = rep(conditionMessage(e), m))
    })
  }

  fold_results <- if (n_cores > 1L) {
    parallel_lapply(seq_len(n), fold_eval, cores = n_cores)
  } else {
    lapply(seq_len(n), fold_eval)
  }

  for (res in fold_results) {
    if (isTRUE(res$failed)) {
      for (j in seq_len(m)) errors[[j]][length(errors[[j]]) + 1L] <- res$error
      next
    }
    risk_mat[res$index, ] <- res$risks
    for (j in seq_len(m)) {
      if (!is.na(res$errors[j])) {
        errors[[j]][length(errors[[j]]) + 1L] <-
          sprintf("fold %d: %s", res$index, res$errors[j])
      }
    }
  }
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])

  out <- lapply(seq_len(m), function(j) {
    hp <- hparams[[indices[j]]]
    list(
      candidate_key = keys[j],
      algo_key = algo_key,
      algo_label = spec$label,
      hparam = hp,
      cindex = cindex_harrell(time_vec, status_vec, risk_mat[, j]),
      risk = risk_mat[, j],
      n_folds = n,
      n_failed = sum(is.na(risk_mat[, j])),
      errors = unlist(errors[[j]], use.names = FALSE),
      elapsed_sec = elapsed,
      resampling = "loocv"
    )
  })
  names(out) <- keys
  out
}

.stability_diagnostics <- function(y, risk, groups = NULL, n_resamples = 0L,
                                   fraction = 0.80, seed = NULL) {
  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  values <- numeric(0)

  if (!is.null(groups)) {
    groups <- as.factor(groups)
    for (level in levels(groups)) {
      idx <- which(groups == level)
      val <- cindex_harrell(time_vec[idx], status_vec[idx], risk[idx])
      if (is.finite(val)) values <- c(values, val)
    }
  }

  n_resamples <- max(0L, as.integer(n_resamples))
  if (n_resamples > 0L) {
    n <- length(risk)
    size <- max(2L, min(n, floor(n * fraction)))
    if (!is.null(seed)) set.seed(as.integer(seed))
    for (b in seq_len(n_resamples)) {
      idx <- sample.int(n, size = size, replace = FALSE)
      val <- cindex_harrell(time_vec[idx], status_vec[idx], risk[idx])
      if (is.finite(val)) values <- c(values, val)
    }
  }

  if (length(values) == 0L) {
    return(c(stability_n = 0, stability_cindex_mean = NA_real_,
             stability_cindex_sd = NA_real_, stability_cindex_min = NA_real_,
             stability_score = NA_real_))
  }
  sd_val <- if (length(values) > 1L) stats::sd(values) else 0
  mean_val <- mean(values)
  c(stability_n = length(values),
    stability_cindex_mean = mean_val,
    stability_cindex_sd = sd_val,
    stability_cindex_min = min(values),
    stability_score = mean_val - sd_val)
}

.time_auc_diagnostics <- function(y, risk, times = NULL) {
  if (is.null(times) || length(times) == 0L) return(numeric(0))
  labels <- paste0("auc_t", gsub("[^0-9A-Za-z]+", "_", as.character(times)))
  out <- stats::setNames(rep(NA_real_, length(times)), labels)
  if (!requireNamespace("timeROC", quietly = TRUE)) return(out)

  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  ok <- is.finite(time_vec) & !is.na(status_vec) & is.finite(risk)
  if (sum(ok) < 3L || sum(status_vec[ok] == 1L) < 1L) return(out)
  tr <- tryCatch(
    timeROC::timeROC(T = time_vec[ok], delta = status_vec[ok],
                     marker = risk[ok], cause = 1, times = times,
                     iid = FALSE),
    error = function(e) NULL
  )
  if (is.null(tr) || is.null(tr$AUC)) return(out)
  out[seq_along(tr$AUC)] <- as.numeric(tr$AUC)
  out
}

.member_combo_diagnostics <- function(keys, tab) {
  key_col <- if ("candidate_key" %in% names(tab)) "candidate_key" else "algo_key"
  rows <- tab[match(keys, tab[[key_col]]), , drop = FALSE]
  c(
    mean_member_cindex = mean(rows$cindex, na.rm = TRUE),
    mean_failure_rate = mean(rows$failure_rate, na.rm = TRUE),
    max_failure_rate = max(rows$failure_rate, na.rm = TRUE),
    mean_risk_sd = mean(rows$risk_sd, na.rm = TRUE)
  )
}

.complete_loocv_summary <- function(loocv_set) {
  tab <- loocv_set$summary
  key_col <- if ("candidate_key" %in% names(tab)) "candidate_key" else "algo_key"
  keys <- tab[[key_col]]
  if (!"failure_rate" %in% names(tab)) {
    if (all(c("n_failed", "n_folds") %in% names(tab))) {
      tab$failure_rate <- pmin(1, tab$n_failed / pmax(tab$n_folds, 1))
    } else {
      tab$failure_rate <- 0
    }
  }
  if (!"risk_sd" %in% names(tab)) {
    tab$risk_sd <- vapply(keys, function(key) {
      risk <- loocv_set$results[[key]]$risk
      stats::sd(risk, na.rm = TRUE)
    }, numeric(1))
  }
  tab
}

#' Evaluate all-subset survival model combinations.
#'
#' Builds combinations from the out-of-fold risk scores in
#' `evaluate_algorithms_loocv()`. For each subset, member risks are
#' standardized and averaged using equal weights or C-index-derived weights;
#' the resulting combination is scored by Harrell's C-index.
#'
#' @param loocv_set Output of `evaluate_algorithms_loocv()`.
#' @param y A `survival::Surv` object used to score combined risks.
#' @param min_size Minimum number of member model variants in a combination.
#' @param max_size Maximum number of member model variants in a combination.
#' @param weight_method One of `"cindex"`, `"equal"`, or
#'   `"cindex_stability"`.
#' @param allow_same_algorithm Logical, allow two variants from the same base
#'   algorithm to appear in one combination.
#' @param max_failed_fraction Maximum allowed LOOCV fold failure fraction for a
#'   candidate to enter combinations.
#' @param min_risk_sd Minimum standard deviation of LOOCV risk scores for a
#'   candidate to enter combinations.
#' @param stability_groups Optional group/queue labels used for combination
#'   stability diagnostics.
#' @param stability_resamples Number of repeated subsamples for stability
#'   diagnostics.
#' @param stability_fraction Fraction of samples in each stability subsample.
#' @param rank_by Ranking method. `"cindex"` keeps C-index as the primary
#'   selection criterion; `"stability_weighted"` subtracts a stability penalty.
#' @param stability_weight Non-negative multiplier for the stability penalty
#'   when `rank_by = "stability_weighted"`.
#' @param diagnostic_times Optional time points for time-dependent AUC
#'   diagnostics. Requires the suggested `timeROC` package.
#' @param top_n Number of top rows to keep in the returned summary.
#' @return A list of class `"automlr_combination_set"`.
#' @export
evaluate_surv_combinations <- function(loocv_set, y, min_size = 1L,
                                       max_size = 2L,
                                       weight_method = c("cindex", "equal", "cindex_stability"),
                                       allow_same_algorithm = FALSE,
                                       max_failed_fraction = 0.20,
                                       min_risk_sd = 1e-8,
                                       stability_groups = NULL,
                                       stability_resamples = loocv_set$params$stability_resamples %||% 0L,
                                       stability_fraction = loocv_set$params$stability_fraction %||% 0.80,
                                       rank_by = c("cindex", "stability_weighted"),
                                       stability_weight = loocv_set$params$stability_weight %||% 0.10,
                                       diagnostic_times = NULL,
                                       top_n = 50L) {
  stopifnot(inherits(loocv_set, "automlr_loocv_set"), inherits(y, "Surv"))
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  tab <- .complete_loocv_summary(loocv_set)
  key_col <- if ("candidate_key" %in% names(tab)) "candidate_key" else "algo_key"
  eligible <- is.finite(tab$cindex) &
    tab$failure_rate <= max_failed_fraction &
    is.finite(tab$risk_sd) &
    tab$risk_sd > min_risk_sd
  filtered_set <- loocv_set
  filtered_set$summary <- tab[eligible, , drop = FALSE]
  filtered_set$results <- loocv_set$results[filtered_set$summary[[key_col]]]

  risk_mat <- .risk_matrix_from_loocv(filtered_set)
  if (ncol(risk_mat) == 0) {
    stop("No eligible single-model LOOCV risks available for combinations.",
         call. = FALSE)
  }

  min_size <- max(1L, as.integer(min_size))
  max_size <- min(as.integer(max_size), ncol(risk_mat))
  if (min_size > max_size) {
    stop("`min_size` cannot exceed `max_size` after available-model filtering.",
         call. = FALSE)
  }

  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  combos <- unlist(lapply(seq.int(min_size, max_size), function(k) {
    utils::combn(colnames(risk_mat), k, simplify = FALSE)
  }), recursive = FALSE)
  if (!isTRUE(allow_same_algorithm)) {
    algo_map <- if ("algo_key" %in% names(filtered_set$summary)) {
      filtered_set$summary$algo_key
    } else {
      filtered_set$summary[[key_col]]
    }
    names(algo_map) <- filtered_set$summary[[key_col]]
    combos <- combos[vapply(combos, function(keys) {
      !anyDuplicated(algo_map[keys])
    }, logical(1))]
  }
  if (length(combos) == 0) {
    stop("No eligible combinations remain after filtering.", call. = FALSE)
  }

  rows <- lapply(combos, function(algo_keys) {
    sub_mat <- risk_mat[, algo_keys, drop = FALSE]
    weights <- .combo_weights(algo_keys, loocv_set, weight_method)
    combined <- .combine_risk(sub_mat, weights)
    member_diag <- .member_combo_diagnostics(algo_keys, filtered_set$summary)
    stability_diag <- .stability_diagnostics(
      y, combined,
      groups = stability_groups,
      n_resamples = stability_resamples,
      fraction = stability_fraction,
      seed = derive_seed(loocv_set$params$seed %||% 1L,
                         paste(algo_keys, collapse = "+"),
                         "combo_stability")
    )
    auc_diag <- .time_auc_diagnostics(y, combined, times = diagnostic_times)
    base <- data.frame(
      combination_key = paste(algo_keys, collapse = "+"),
      algorithms = paste(algo_keys, collapse = "|"),
      n_models = length(algo_keys),
      n_base_algorithms = length(unique(filtered_set$summary$algo_key[
        match(algo_keys, filtered_set$summary[[key_col]])
      ])),
      weight_method = weight_method,
      cindex = cindex_harrell(time_vec, status_vec, combined),
      n_complete = sum(stats::complete.cases(combined, time_vec, status_vec)),
      weights = paste(sprintf("%s=%.4f", names(weights), weights), collapse = "|"),
      stringsAsFactors = FALSE
    )
    cbind(base, as.data.frame(as.list(c(member_diag, stability_diag, auc_diag)),
                              stringsAsFactors = FALSE))
  })
  summary <- do.call(rbind, rows)
  stability_penalty <- ifelse(is.finite(summary$stability_cindex_sd),
                              summary$stability_cindex_sd, 0)
  summary$selection_score <- if (rank_by == "stability_weighted") {
    summary$cindex - stability_weight * stability_penalty
  } else {
    summary$cindex
  }
  stable_tiebreak <- ifelse(is.finite(summary$stability_score),
                            summary$stability_score, -Inf)
  summary <- summary[order(-summary$selection_score, -summary$cindex,
                           -stable_tiebreak, summary$n_models,
                           summary$combination_key, na.last = TRUE), ]
  if (!is.null(top_n) && is.finite(top_n)) {
    summary <- utils::head(summary, as.integer(top_n))
  }
  row.names(summary) <- NULL

  structure(
    list(
      summary = summary,
      risk_matrix = risk_mat,
      loocv_set = filtered_set,
      n_candidates = ncol(risk_mat),
      n_evaluated = length(combos),
      weight_method = weight_method,
      rank_by = rank_by,
      diagnostic_times = diagnostic_times
    ),
    class = "automlr_combination_set"
  )
}

#' Fit a weighted ensemble of survival-risk models.
#'
#' The ensemble first estimates each candidate model's LOOCV C-index. With the
#' default `"best_subset"` strategy, it enumerates model subsets up to
#' `max_models` variants and chooses the subset with the highest combined
#' LOOCV C-index. With `"threshold"`, it keeps all single models meeting
#' `min_cindex` (or the best finite model if none meet it).
#'
#' @param X Feature matrix, or an `"automlr_input"` object returned by
#'   `prepare_cohort_input()`.
#' @param y `survival::Surv` object. Leave `NULL` when `X` is an
#'   `"automlr_input"` object.
#' @param params Output of `automlr_parameters()`.
#' @param algorithms Character vector of registry keys.
#' @param min_cindex Minimum C-index for automatic inclusion.
#' @param auto_min_cindex Logical. If `TRUE`, compute `min_cindex` from the
#'   candidate LOOCV C-index distribution using `auto_quantile`.
#' @param auto_quantile Quantile used for automatic threshold selection.
#' @param strategy One of `"best_subset"` or `"threshold"`.
#' @param min_models Minimum subset size for `"best_subset"`.
#' @param max_models Maximum subset size for `"best_subset"`.
#' @param weight_method One of `"cindex"`, `"equal"`, or
#'   `"cindex_stability"`.
#' @param allow_same_algorithm Logical, allow multiple variants from the same
#'   base algorithm in one selected combination.
#' @param max_failed_fraction Maximum allowed LOOCV fold failure fraction for
#'   candidates entering combination search.
#' @param stability_groups Optional group/queue labels used for stability
#'   diagnostics.
#' @param stability_resamples Number of repeated subsamples for stability
#'   diagnostics.
#' @param stability_fraction Fraction of samples in each stability subsample.
#' @param rank_by Ranking method passed to `evaluate_surv_combinations()`.
#' @param stability_weight Non-negative stability penalty multiplier used when
#'   `rank_by = "stability_weighted"`.
#' @param diagnostic_times Optional time points for time-dependent AUC
#'   diagnostics in the combination table.
#' @param verbose Logical.
#' @return A list of class `"automlr_surv_ensemble"`.
#' @export
fit_surv_ensemble <- function(X, y = NULL, params = automlr_parameters(),
                              algorithms = params$algorithms,
                              min_cindex = params$min_cindex_accept,
                              auto_min_cindex = params$auto_min_cindex %||% FALSE,
                              auto_quantile = params$auto_quantile %||% 0.50,
                              strategy = c("best_subset", "threshold"),
                              min_models = 1L,
                              max_models = 2L,
                              weight_method = c("cindex", "equal", "cindex_stability"),
                              allow_same_algorithm = FALSE,
                              max_failed_fraction = 0.20,
                              stability_groups = NULL,
                              stability_resamples = params$stability_resamples %||% 0L,
                              stability_fraction = params$stability_fraction %||% 0.80,
                              rank_by = c("cindex", "stability_weighted"),
                              stability_weight = params$stability_weight %||% 0.10,
                              diagnostic_times = NULL,
                              verbose = params$verbose) {
  strategy <- match.arg(strategy)
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)

  input_meta <- NULL
  sample_ids <- NULL
  if (inherits(X, "automlr_input")) {
    if (!is.null(y)) {
      stop("`y` must be NULL when `X` is an `automlr_input` object.",
           call. = FALSE)
    }
    input_xy <- automlr_input_to_surv_xy(X)
    if (is.null(stability_groups)) stability_groups <- input_xy$stability_groups
    if (!is.null(X$meta$id) && X$meta$id %in% names(input_xy$data)) {
      sample_ids <- as.character(input_xy$data[[X$meta$id]])
    }
    input_meta <- list(
      source = "automlr_input",
      cohorts = names(X$cohorts),
      cohort_summary = X$summary,
      n_samples = nrow(input_xy$X),
      n_events = sum(X$summary$n_events, na.rm = TRUE),
      n_features = ncol(input_xy$X),
      n_dropped_features = length(X$dropped_features)
    )
    X <- input_xy$X
    y <- input_xy$y
  }
  if (is.null(y)) {
    stop("`y` must be provided unless `X` is an `automlr_input` object.",
         call. = FALSE)
  }

  X <- as.matrix(X)
  if (is.null(sample_ids)) {
    sample_ids <- rownames(X)
    if (is.null(sample_ids) || any(!nzchar(sample_ids))) {
      sample_ids <- as.character(seq_len(nrow(X)))
    }
  }
  eval <- evaluate_algorithms_loocv(X, y, params = params,
                                    algorithms = algorithms,
                                    stability_groups = stability_groups,
                                    stability_resamples = stability_resamples,
                                    stability_fraction = stability_fraction,
                                    verbose = verbose)
  tab <- eval$summary
  finite <- is.finite(tab$cindex)
  if (!any(finite)) {
    stop("No candidate algorithm produced a finite LOOCV C-index.", call. = FALSE)
  }

  combination_eval <- NULL
  selection_threshold <- .automlr_threshold_info(
    metric = "cindex", method = "not_used", threshold = NA_real_,
    auto_quantile = NULL
  )
  if (strategy == "best_subset") {
    combination_eval <- evaluate_surv_combinations(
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
      diagnostic_times = diagnostic_times,
      top_n = Inf
    )
    best <- combination_eval$summary[1L, , drop = FALSE]
    selected <- strsplit(best$algorithms, "|", fixed = TRUE)[[1L]]
    weights <- .combo_weights(selected, eval, weight_method)
  } else {
    threshold_method <- "fixed"
    threshold_quantile <- NULL
    if (isTRUE(auto_min_cindex)) {
      min_cindex <- recommend_surv_cindex_threshold(
        tab, auto_quantile = auto_quantile, minimum = 0.50
      )
      threshold_method <- "quantile"
      threshold_quantile <- auto_quantile
      if (isTRUE(verbose)) {
        log_message(sprintf("Auto-selected min_cindex = %.3f (quantile %.2f)",
                            min_cindex, auto_quantile))
      }
    }
    selected <- tab$candidate_key[finite & tab$cindex >= min_cindex]
    fallback_to_best <- length(selected) == 0L
    if (fallback_to_best) {
      selected <- tab$candidate_key[which.max(ifelse(finite, tab$cindex, -Inf))]
    }
    selection_threshold <- .automlr_threshold_info(
      metric = "cindex", method = threshold_method, threshold = min_cindex,
      auto_quantile = threshold_quantile,
      fallback_to_best = fallback_to_best
    )
    weights <- .combo_weights(selected, eval, weight_method)
  }

  reg <- get_surv_registry()
  models <- lapply(selected, function(candidate_key) {
    res <- eval$results[[candidate_key]]
    algo_key <- res$algo_key
    spec <- reg[[algo_key]]
    hparam <- res$hparam %||% list()
    if (isTRUE(verbose)) log_message(sprintf("Fitting ensemble member %s", candidate_key))
    list(
      candidate_key = candidate_key,
      algo_key = algo_key,
      spec = spec,
      model = spec$fit(X, y, hparam),
      hparam = hparam
    )
  })
  names(models) <- selected

  train_risk_stats <- lapply(selected, function(algo_key) {
    member <- models[[algo_key]]
    risk <- as.numeric(member$spec$predict(member$model, X))
    center <- stats::median(risk, na.rm = TRUE)
    scale <- stats::sd(risk, na.rm = TRUE)
    if (!is.finite(scale) || scale == 0) scale <- 1
    if (!is.finite(center)) center <- 0
    list(center = center, scale = scale)
  })
  names(train_risk_stats) <- selected
  train_member_risk <- vapply(selected, function(algo_key) {
    member <- models[[algo_key]]
    stats <- train_risk_stats[[algo_key]]
    risk <- as.numeric(member$spec$predict(member$model, X))
    as.numeric((risk - stats$center) / stats$scale)
  }, numeric(nrow(X)))
  if (is.null(dim(train_member_risk))) {
    train_member_risk <- matrix(train_member_risk, ncol = 1L,
                                dimnames = list(NULL, selected))
  }
  train_risk <- as.numeric(train_member_risk %*% weights[colnames(train_member_risk)])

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
      train_risk_stats = train_risk_stats,
      training = list(X = X,
                      y = y, stability_groups = stability_groups,
                      sample_id = sample_ids,
                      risk = train_risk,
                      member_risk = train_member_risk),
      feature_names = colnames(X),
      input = input_meta,
      params = params
    ),
    class = "automlr_surv_ensemble"
  )
}

#' Predict weighted ensemble risk.
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param newX Feature matrix.
#' @param ... Ignored.
#' @return Numeric risk score; higher means higher predicted hazard.
#' @export
predict.automlr_surv_ensemble <- function(object, newX, ...) {
  stopifnot(inherits(object, "automlr_surv_ensemble"))
  newX <- as.matrix(newX)
  risk_mat <- vapply(names(object$models), function(algo_key) {
    member <- object$models[[algo_key]]
    risk <- as.numeric(member$spec$predict(member$model, newX))
    stats <- object$train_risk_stats[[algo_key]]
    as.numeric((risk - stats$center) / stats$scale)
  }, numeric(nrow(newX)))
  if (is.null(dim(risk_mat))) {
    risk_mat <- matrix(risk_mat, ncol = 1L, dimnames = list(NULL, names(object$models)))
  }
  as.numeric(risk_mat %*% object$weights[colnames(risk_mat)])
}
