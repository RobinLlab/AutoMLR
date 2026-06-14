.extreme_apparent_performance_note <- paste(
  "Optimistic apparent performance: models are fitted and evaluated on the",
  "full dataset. Use this only as an apparent upper-bound exploration, not as",
  "external validation performance."
)

.extreme_seed_search_note <- paste(
  "Train-validation seed search performance: models are fitted on the training",
  "split and ranked by validation C-index."
)

.extreme_surv_xy <- function(X, y = NULL, stability_groups = NULL) {
  input_meta <- NULL
  if (inherits(X, "automlr_input")) {
    if (!is.null(y)) {
      stop("`y` must be NULL when `X` is an `automlr_input` object.",
           call. = FALSE)
    }
    input_xy <- automlr_input_to_surv_xy(X)
    if (is.null(stability_groups)) stability_groups <- input_xy$stability_groups
    input_meta <- list(
      source = "automlr_input",
      cohorts = names(X$cohorts),
      n_samples = nrow(input_xy$X),
      n_features = ncol(input_xy$X)
    )
    X <- input_xy$X
    y <- input_xy$y
  }
  if (is.null(y)) {
    stop("`y` must be provided unless `X` is an `automlr_input` object.",
         call. = FALSE)
  }
  if (!inherits(y, "Surv")) {
    stop("`y` must be a survival::Surv object.", call. = FALSE)
  }

  X <- .matrix_with_feature_names(X)
  if (nrow(X) != length(y)) {
    stop("nrow(X) must equal length(y).", call. = FALSE)
  }
  if (!is.null(stability_groups)) {
    if (length(stability_groups) != nrow(X)) {
      stop("`stability_groups` must have one value per sample.", call. = FALSE)
    }
    stability_groups <- as.character(stability_groups)
  }
  list(X = X, y = y, stability_groups = stability_groups, input = input_meta)
}

.finite_risk <- function(risk) {
  risk <- as.numeric(risk)
  risk[!is.finite(risk)] <- NA_real_
  risk
}

.risk_center_scale <- function(risk) {
  center <- stats::median(risk, na.rm = TRUE)
  scale <- stats::sd(risk, na.rm = TRUE)
  if (!is.finite(center)) center <- 0
  if (!is.finite(scale) || scale == 0) scale <- 1
  list(center = center, scale = scale)
}

.apply_risk_center_scale <- function(risk, stats) {
  risk <- .finite_risk(risk)
  as.numeric((risk - stats$center) / stats$scale)
}

.extreme_candidate_weights <- function(keys, tab, weight_method,
                                       score_col = "apparent_cindex") {
  weight_method <- match.arg(weight_method, c("cindex", "equal"))
  if (weight_method == "equal") {
    weights <- rep(1, length(keys))
  } else {
    scores <- tab[[score_col]][match(keys, tab$candidate_key)]
    weights <- pmax(scores - 0.5, 0)
    weights[!is.finite(weights)] <- 0
    if (!any(weights > 0)) weights <- rep(1, length(keys))
  }
  weights <- weights / sum(weights)
  names(weights) <- keys
  weights
}

.extreme_cohort_summary <- function(y, risk, groups = NULL,
                                    prefix = "cohort") {
  out <- stats::setNames(
    list(0L, NA_real_, NA_real_, NA_real_, ""),
    c(paste0(prefix, "_n"),
      paste0(prefix, "_cindex_mean"),
      paste0(prefix, "_cindex_sd"),
      paste0(prefix, "_cindex_min"),
      paste0(prefix, "_cindices"))
  )
  if (is.null(groups)) return(out)

  groups <- as.factor(groups)
  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  values <- vapply(levels(groups), function(level) {
    idx <- which(groups == level)
    cindex_harrell(time_vec[idx], status_vec[idx], risk[idx])
  }, numeric(1))
  finite <- values[is.finite(values)]
  out[[paste0(prefix, "_n")]] <- length(finite)
  if (length(finite) > 0L) {
    out[[paste0(prefix, "_cindex_mean")]] <- mean(finite)
    out[[paste0(prefix, "_cindex_sd")]] <-
      if (length(finite) > 1L) stats::sd(finite) else 0
    out[[paste0(prefix, "_cindex_min")]] <- min(finite)
  }
  out[[paste0(prefix, "_cindices")]] <- paste(
    sprintf("%s=%.4f", names(values), values),
    collapse = "|"
  )
  out
}

.extreme_fit_candidate <- function(i, variants, hparams, X, y, reg, seed = NULL) {
  row <- variants[i, , drop = FALSE]
  spec <- reg[[row$algo_key]]
  hparam <- hparams[[i]]
  t0 <- Sys.time()
  tryCatch({
    if (!is.null(seed)) {
      set.seed(derive_seed(seed, row$candidate_key, "extreme_apparent"))
    }
    model <- spec$fit(X, y, hparam)
    risk <- .finite_risk(spec$predict(model, X))
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    list(
      summary = data.frame(
        candidate_key = row$candidate_key,
        algo_key = row$algo_key,
        algo_label = row$algo_label,
        hparam_label = row$hparam_label,
        performance_scope = "optimistic_apparent_full_data",
        performance_note = .extreme_apparent_performance_note,
        apparent_cindex = cindex_harrell(as.numeric(y[, "time"]),
                                         as.integer(y[, "status"]),
                                         risk),
        risk_sd = stats::sd(risk, na.rm = TRUE),
        n_failed = sum(is.na(risk)),
        elapsed_sec = elapsed,
        error = NA_character_,
        stringsAsFactors = FALSE
      ),
      risk = risk
    )
  }, error = function(e) {
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    list(
      summary = data.frame(
        candidate_key = row$candidate_key,
        algo_key = row$algo_key,
        algo_label = row$algo_label,
        hparam_label = row$hparam_label,
        performance_scope = "optimistic_apparent_full_data",
        performance_note = .extreme_apparent_performance_note,
        apparent_cindex = NA_real_,
        risk_sd = NA_real_,
        n_failed = nrow(X),
        elapsed_sec = elapsed,
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      ),
      risk = rep(NA_real_, nrow(X))
    )
  })
}

.extreme_enumerate_combos <- function(keys, variants, min_models, max_models,
                                      allow_same_algorithm = FALSE) {
  if (length(keys) == 0L) return(list())
  min_models <- max(1L, as.integer(min_models))
  max_models <- min(as.integer(max_models), length(keys))
  if (min_models > max_models) return(list())

  combos <- unlist(lapply(seq.int(min_models, max_models), function(k) {
    utils::combn(keys, k, simplify = FALSE)
  }), recursive = FALSE)

  if (!isTRUE(allow_same_algorithm)) {
    algo_map <- variants$algo_key
    names(algo_map) <- variants$candidate_key
    combos <- combos[vapply(combos, function(combo_keys) {
      !anyDuplicated(algo_map[combo_keys])
    }, logical(1))]
  }
  combos
}

.extreme_rank_score <- function(tab, rank_by) {
  rank_by <- match.arg(rank_by, c("apparent_cindex", "mean_cohort_cindex"))
  if (rank_by == "mean_cohort_cindex" &&
      "cohort_cindex_mean" %in% names(tab)) {
    score <- tab$cohort_cindex_mean
    score[!is.finite(score)] <- tab$apparent_cindex[!is.finite(score)]
    return(score)
  }
  tab$apparent_cindex
}

.extreme_apparent_combinations <- function(candidate_summary, risk_mat, variants,
                                           y, stability_groups,
                                           min_models, max_models,
                                           weight_method,
                                           allow_same_algorithm,
                                           rank_by,
                                           min_risk_sd = 1e-8) {
  eligible <- is.finite(candidate_summary$apparent_cindex) &
    is.finite(candidate_summary$risk_sd) &
    candidate_summary$risk_sd > min_risk_sd
  keys <- candidate_summary$candidate_key[eligible]
  combos <- .extreme_enumerate_combos(keys, variants,
                                      min_models = min_models,
                                      max_models = max_models,
                                      allow_same_algorithm = allow_same_algorithm)
  if (length(combos) == 0L) {
    stop("No eligible apparent-screen combinations remain.", call. = FALSE)
  }

  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  rows <- lapply(combos, function(combo_keys) {
    sub_mat <- risk_mat[, combo_keys, drop = FALSE]
    weights <- .extreme_candidate_weights(combo_keys, candidate_summary,
                                          weight_method = weight_method,
                                          score_col = "apparent_cindex")
    combined <- .combine_risk(sub_mat, weights)
    cohort_diag <- .extreme_cohort_summary(
      y, combined, groups = stability_groups, prefix = "cohort"
    )
    base_algo <- variants$algo_key[match(combo_keys, variants$candidate_key)]
    data.frame(
      combination_key = paste(combo_keys, collapse = "+"),
      algorithms = paste(combo_keys, collapse = "|"),
      base_algorithms = paste(base_algo, collapse = "|"),
      n_models = length(combo_keys),
      n_base_algorithms = length(unique(base_algo)),
      weight_method = weight_method,
      performance_scope = "optimistic_apparent_full_data",
      performance_note = .extreme_apparent_performance_note,
      apparent_cindex = cindex_harrell(time_vec, status_vec, combined),
      weights = paste(sprintf("%s=%.4f", names(weights), weights),
                      collapse = "|"),
      as.data.frame(cohort_diag, stringsAsFactors = FALSE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$stage1_rank_score <- .extreme_rank_score(out, rank_by = rank_by)
  out <- out[order(-out$stage1_rank_score, -out$apparent_cindex,
                   out$n_models, out$combination_key, na.last = TRUE), ]
  out$stage1_rank <- seq_len(nrow(out))
  row.names(out) <- NULL
  out
}

.extreme_train_validation_split <- function(status, train_fraction, seed) {
  n <- length(status)
  if (n < 4L) stop("Extreme screening needs at least 4 samples.", call. = FALSE)
  set.seed(as.integer(seed))
  strata <- split(seq_len(n), ifelse(status == 1L, "event", "censored"))
  train <- unlist(lapply(strata, function(idx) {
    if (length(idx) <= 1L) return(idx)
    n_train <- floor(length(idx) * train_fraction)
    n_train <- min(max(1L, n_train), length(idx) - 1L)
    sample(idx, size = n_train, replace = FALSE)
  }), use.names = FALSE)
  train <- sort(unique(train))
  if (length(train) == 0L || length(train) >= n) {
    n_train <- min(max(1L, floor(n * train_fraction)), n - 1L)
    train <- sort(sample.int(n, n_train, replace = FALSE))
  }
  validation <- sort(setdiff(seq_len(n), train))
  if (length(validation) == 0L) {
    validation <- train[length(train)]
    train <- train[-length(train)]
  }
  list(train = train, validation = validation)
}

.extreme_fit_seed_candidates <- function(candidate_keys, train_idx, validation_idx,
                                         X, y, variants, hparams, reg, seed) {
  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  out <- lapply(candidate_keys, function(candidate_key) {
    i <- match(candidate_key, variants$candidate_key)
    row <- variants[i, , drop = FALSE]
    spec <- reg[[row$algo_key]]
    hparam <- hparams[[i]]
    tryCatch({
      set.seed(derive_seed(seed, candidate_key, "extreme_seed_fit"))
      model <- spec$fit(X[train_idx, , drop = FALSE], y[train_idx], hparam)
      train_raw <- .finite_risk(
        spec$predict(model, X[train_idx, , drop = FALSE])
      )
      validation_raw <- .finite_risk(
        spec$predict(model, X[validation_idx, , drop = FALSE])
      )
      stats <- .risk_center_scale(train_raw)
      train_risk <- .apply_risk_center_scale(train_raw, stats)
      validation_risk <- .apply_risk_center_scale(validation_raw, stats)
      list(
        failed = FALSE,
        candidate_key = candidate_key,
        train_cindex = cindex_harrell(time_vec[train_idx],
                                      status_vec[train_idx],
                                      train_risk),
        validation_cindex = cindex_harrell(time_vec[validation_idx],
                                           status_vec[validation_idx],
                                           validation_risk),
        train_risk = train_risk,
        validation_risk = validation_risk,
        error = NA_character_
      )
    }, error = function(e) {
      list(
        failed = TRUE,
        candidate_key = candidate_key,
        train_cindex = NA_real_,
        validation_cindex = NA_real_,
        train_risk = rep(NA_real_, length(train_idx)),
        validation_risk = rep(NA_real_, length(validation_idx)),
        error = conditionMessage(e)
      )
    })
  })
  names(out) <- candidate_keys
  out
}

.extreme_evaluate_seed <- function(seed, top_combinations, X, y, variants,
                                   hparams, reg, train_fraction,
                                   weight_method, stability_groups) {
  status_vec <- as.integer(y[, "status"])
  time_vec <- as.numeric(y[, "time"])
  split <- .extreme_train_validation_split(status_vec, train_fraction, seed)
  train_idx <- split$train
  validation_idx <- split$validation
  combo_keys <- strsplit(top_combinations$algorithms, "|", fixed = TRUE)
  candidate_keys <- sort(unique(unlist(combo_keys, use.names = FALSE)))
  fitted <- .extreme_fit_seed_candidates(
    candidate_keys, train_idx, validation_idx, X, y,
    variants = variants, hparams = hparams, reg = reg, seed = seed
  )
  member_tab <- data.frame(
    candidate_key = names(fitted),
    train_cindex = vapply(fitted, `[[`, numeric(1), "train_cindex"),
    stringsAsFactors = FALSE
  )

  rows <- lapply(seq_along(combo_keys), function(j) {
    keys <- combo_keys[[j]]
    failed <- vapply(fitted[keys], function(x) isTRUE(x$failed), logical(1))
    errors <- vapply(fitted[keys], function(x) x$error %||% NA_character_,
                     character(1))
    if (any(failed)) {
      train_combined <- rep(NA_real_, length(train_idx))
      validation_combined <- rep(NA_real_, length(validation_idx))
      weights <- stats::setNames(rep(NA_real_, length(keys)), keys)
    } else {
      train_mat <- vapply(keys, function(key) fitted[[key]]$train_risk,
                          numeric(length(train_idx)))
      validation_mat <- vapply(keys, function(key) fitted[[key]]$validation_risk,
                               numeric(length(validation_idx)))
      if (is.null(dim(train_mat))) {
        train_mat <- matrix(train_mat, ncol = 1L, dimnames = list(NULL, keys))
        validation_mat <- matrix(validation_mat, ncol = 1L,
                                 dimnames = list(NULL, keys))
      }
      weights <- .extreme_candidate_weights(
        keys, member_tab, weight_method = weight_method,
        score_col = "train_cindex"
      )
      train_combined <- .combine_risk(train_mat, weights)
      validation_combined <- .combine_risk(validation_mat, weights)
    }
    validation_groups <- if (is.null(stability_groups)) {
      NULL
    } else {
      stability_groups[validation_idx]
    }
    cohort_diag <- .extreme_cohort_summary(
      y[validation_idx], validation_combined, groups = validation_groups,
      prefix = "validation_cohort"
    )
    data.frame(
      seed = as.integer(seed),
      combination_key = top_combinations$combination_key[j],
      algorithms = top_combinations$algorithms[j],
      n_models = top_combinations$n_models[j],
      stage1_rank = top_combinations$stage1_rank[j],
      stage1_rank_score = top_combinations$stage1_rank_score[j],
      train_fraction = train_fraction,
      performance_scope = "train_validation_seed_search",
      performance_note = .extreme_seed_search_note,
      train_n = length(train_idx),
      validation_n = length(validation_idx),
      train_events = sum(status_vec[train_idx] == 1L, na.rm = TRUE),
      validation_events = sum(status_vec[validation_idx] == 1L, na.rm = TRUE),
      train_cindex = cindex_harrell(time_vec[train_idx],
                                    status_vec[train_idx],
                                    train_combined),
      validation_cindex = cindex_harrell(time_vec[validation_idx],
                                         status_vec[validation_idx],
                                         validation_combined),
      member_train_cindex = paste(
        sprintf("%s=%.4f", member_tab$candidate_key[
          match(keys, member_tab$candidate_key)
        ], member_tab$train_cindex[match(keys, member_tab$candidate_key)]),
        collapse = "|"
      ),
      weights = paste(sprintf("%s=%.4f", names(weights), weights),
                      collapse = "|"),
      n_failed_members = sum(failed),
      errors = paste(stats::na.omit(errors), collapse = "|"),
      as.data.frame(cohort_diag, stringsAsFactors = FALSE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Extreme two-stage screening for survival model combinations
#'
#' Runs an optimistic "full data as train and validation" screen first, then
#' searches random 70/30 train-validation splits only for the top combinations.
#' The first stage estimates an apparent upper bound and should not be reported
#' as external validation performance. Returned apparent-stage tables include
#' `performance_scope` and `performance_note` columns carrying this warning.
#'
#' @param X Feature matrix, or an `"automlr_input"` object returned by
#'   `prepare_cohort_input()`.
#' @param y `survival::Surv` object. Leave `NULL` when `X` is an
#'   `"automlr_input"` object.
#' @param params Output of `automlr_parameters()`.
#' @param algorithms Character vector of registry keys.
#' @param top_n Number of apparent-screen combinations carried into the seed
#'   search.
#' @param seeds Integer vector of random seeds used for 70/30 split search.
#' @param train_fraction Fraction of samples assigned to training in the seed
#'   search.
#' @param min_models Minimum combination size in the apparent screen.
#' @param max_models Maximum combination size in the apparent screen.
#' @param weight_method One of `"cindex"` or `"equal"`.
#' @param allow_same_algorithm Logical, allow multiple variants from the same
#'   base algorithm in one combination.
#' @param min_risk_sd Minimum apparent risk-score standard deviation required
#'   for a candidate to enter the apparent combination screen.
#' @param rank_by `"apparent_cindex"` ranks by the pooled apparent C-index;
#'   `"mean_cohort_cindex"` ranks by cohort-average apparent C-index when
#'   cohort labels are available.
#' @param stability_groups Optional group/cohort labels. Automatically taken
#'   from `prepare_cohort_input()` when `X` is an `"automlr_input"`.
#' @param n_cores Reserved for future seed-level parallel execution. The seed
#'   search currently runs sequentially for reproducible access to package
#'   internals.
#' @param verbose Logical.
#'
#' @return A list of class `"automlr_extreme_screen"` with apparent-screen
#'   summaries, top combinations, seed-search results, and the best seed/model
#'   row by validation C-index. The `notes` component stores interpretation
#'   text for apparent performance and seed-search performance.
#' @export
extreme_surv_screen <- function(X, y = NULL, params = automlr_parameters(),
                                algorithms = params$algorithms,
                                top_n = 5L,
                                seeds = 1:500,
                                train_fraction = 0.70,
                                min_models = 1L,
                                max_models = 2L,
                                weight_method = c("cindex", "equal"),
                                allow_same_algorithm = FALSE,
                                min_risk_sd = 1e-8,
                                rank_by = c("apparent_cindex",
                                            "mean_cohort_cindex"),
                                stability_groups = NULL,
                                n_cores = params$n_cores %||% 1L,
                                verbose = params$verbose) {
  weight_method <- match.arg(weight_method)
  rank_by <- match.arg(rank_by)
  top_n <- max(1L, as.integer(top_n))
  seeds <- unique(as.integer(seeds))
  seeds <- seeds[is.finite(seeds)]
  if (length(seeds) == 0L) stop("`seeds` must contain at least one integer.")
  if (!is.numeric(train_fraction) || length(train_fraction) != 1L ||
      train_fraction <= 0 || train_fraction >= 1) {
    stop("`train_fraction` must be a number in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(min_risk_sd) || length(min_risk_sd) != 1L ||
      min_risk_sd < 0) {
    stop("`min_risk_sd` must be a non-negative number.", call. = FALSE)
  }

  input_xy <- .extreme_surv_xy(X, y, stability_groups = stability_groups)
  X <- input_xy$X
  y <- input_xy$y
  stability_groups <- input_xy$stability_groups

  reg <- get_surv_registry()
  variants <- .expand_model_variants(params = params, algorithms = algorithms)
  hparams <- lapply(seq_len(nrow(variants)), function(i) {
    .variant_hparam(variants, i, reg, params)
  })

  if (isTRUE(verbose)) {
    log_message(sprintf("Extreme screen stage 1: fitting %d apparent candidates",
                        nrow(variants)))
  }
  candidate_results <- lapply(seq_len(nrow(variants)), function(i) {
    .extreme_fit_candidate(i, variants, hparams, X, y, reg,
                           seed = params$seed %||% 1L)
  })
  candidate_summary <- do.call(
    rbind,
    lapply(candidate_results, `[[`, "summary")
  )
  risk_mat <- vapply(candidate_results, function(res) {
    .standardize_risk(res$risk)
  }, numeric(nrow(X)))
  if (is.null(dim(risk_mat))) {
    risk_mat <- matrix(risk_mat, ncol = 1L,
                       dimnames = list(NULL, candidate_summary$candidate_key))
  }
  colnames(risk_mat) <- candidate_summary$candidate_key

  combination_summary <- .extreme_apparent_combinations(
    candidate_summary = candidate_summary,
    risk_mat = risk_mat,
    variants = variants,
    y = y,
    stability_groups = stability_groups,
    min_models = min_models,
    max_models = max_models,
    weight_method = weight_method,
    allow_same_algorithm = allow_same_algorithm,
    rank_by = rank_by,
    min_risk_sd = min_risk_sd
  )
  top_combinations <- utils::head(combination_summary, top_n)

  if (isTRUE(verbose)) {
    log_message(sprintf(
      "Extreme screen stage 2: testing %d top combinations across %d seeds",
      nrow(top_combinations), length(seeds)
    ))
  }
  seed_fun <- function(seed) {
    .extreme_evaluate_seed(
      seed = seed,
      top_combinations = top_combinations,
      X = X,
      y = y,
      variants = variants,
      hparams = hparams,
      reg = reg,
      train_fraction = train_fraction,
      weight_method = weight_method,
      stability_groups = stability_groups
    )
  }
  n_cores <- max(1L, as.integer(n_cores))
  if (n_cores > 1L && isTRUE(verbose)) {
    log_message("Extreme seed search currently uses sequential execution for reproducibility.")
  }
  seed_rows <- lapply(seeds, seed_fun)
  seed_rows <- lapply(seed_rows, function(res) {
    if (isTRUE(res$failed)) {
      data.frame(
        seed = NA_integer_,
        combination_key = NA_character_,
        algorithms = NA_character_,
        n_models = NA_integer_,
        stage1_rank = NA_integer_,
        stage1_rank_score = NA_real_,
        train_fraction = train_fraction,
        performance_scope = "train_validation_seed_search",
        performance_note = .extreme_seed_search_note,
        train_n = NA_integer_,
        validation_n = NA_integer_,
        train_events = NA_integer_,
        validation_events = NA_integer_,
        train_cindex = NA_real_,
        validation_cindex = NA_real_,
        member_train_cindex = NA_character_,
        weights = NA_character_,
        n_failed_members = NA_integer_,
        errors = res$error %||% "seed evaluation failed",
        validation_cohort_n = NA_integer_,
        validation_cohort_cindex_mean = NA_real_,
        validation_cohort_cindex_sd = NA_real_,
        validation_cohort_cindex_min = NA_real_,
        validation_cohort_cindices = NA_character_,
        stringsAsFactors = FALSE
      )
    } else {
      res
    }
  })
  seed_search <- do.call(rbind, seed_rows)
  valid_score <- seed_search$validation_cindex
  valid_score[!is.finite(valid_score)] <- -Inf
  train_score <- seed_search$train_cindex
  train_score[!is.finite(train_score)] <- -Inf
  seed_search <- seed_search[order(-valid_score, -train_score,
                                   seed_search$stage1_rank,
                                   seed_search$seed,
                                   na.last = TRUE), ]
  seed_search$seed_search_rank <- seq_len(nrow(seed_search))
  row.names(seed_search) <- NULL
  best <- seed_search[1L, , drop = FALSE]

  structure(
    list(
      candidate_summary = candidate_summary,
      combination_summary = combination_summary,
      top_combinations = top_combinations,
      seed_search = seed_search,
      best = best,
      settings = list(
        top_n = top_n,
        seeds = seeds,
        train_fraction = train_fraction,
        min_models = min_models,
        max_models = max_models,
        weight_method = weight_method,
        allow_same_algorithm = isTRUE(allow_same_algorithm),
        min_risk_sd = min_risk_sd,
        rank_by = rank_by,
        n_cores = n_cores
      ),
      notes = list(
        apparent_performance = .extreme_apparent_performance_note,
        seed_search = .extreme_seed_search_note
      ),
      variants = variants,
      input = input_xy$input,
      params = params
    ),
    class = "automlr_extreme_screen"
  )
}

#' Print method for extreme survival screening
#'
#' @param x An object returned by `extreme_surv_screen()`.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.automlr_extreme_screen <- function(x, ...) {
  cat("<automlr_extreme_screen>\n")
  cat(sprintf("  apparent candidates: %d\n", nrow(x$candidate_summary)))
  cat(sprintf("  apparent combinations: %d; top carried forward: %d\n",
              nrow(x$combination_summary), nrow(x$top_combinations)))
  cat(sprintf("  seed-search rows: %d\n", nrow(x$seed_search)))
  if (!is.null(x$best) && nrow(x$best) > 0L) {
    cat(sprintf("  best: seed %s, %s, validation C-index %.3f\n",
                x$best$seed[1],
                x$best$combination_key[1],
                x$best$validation_cindex[1]))
  }
  note <- x$notes$apparent_performance %||% .extreme_apparent_performance_note
  cat(sprintf("  note: %s\n", note))
  invisible(x)
}
