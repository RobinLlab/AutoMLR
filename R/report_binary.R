.binary_prediction_table <- function(object) {
  y <- object$training$y
  apparent <- object$training$probability
  oof <- object$training$oof_probability %||% apparent
  groups <- object$training$stability_groups
  if (is.null(groups)) groups <- rep("All", length(y))
  data.frame(
    sample_id = object$training$sample_id %||% as.character(seq_along(y)),
    cohort = as.character(groups),
    outcome = as.integer(y),
    probability = as.numeric(oof),
    apparent_probability = as.numeric(apparent),
    oof_probability = as.numeric(oof),
    predicted_class = as.integer(oof >= object$threshold),
    apparent_class = as.integer(apparent >= object$threshold),
    oof_class = as.integer(oof >= object$threshold),
    threshold = object$threshold,
    stringsAsFactors = FALSE
  )
}

.binary_threshold_metrics_table <- function(object) {
  y <- object$training$y
  prob <- object$training$oof_probability %||% object$training$probability
  methods <- object$params$threshold_methods %||% c("youden", "fixed_0.5")
  rows <- lapply(methods, function(method) {
    th <- .binary_threshold_from_method(y, prob, method)
    out <- binary_threshold_metrics(y, prob, threshold = th)
    out$method <- method
    out
  })
  out <- do.call(rbind, rows)
  out[, c("method", setdiff(names(out), "method")), drop = FALSE]
}

.binary_cohort_performance_table <- function(object) {
  pred <- .binary_prediction_table(object)
  sample_groups <- as.character(pred$cohort)
  sample_groups[is.na(sample_groups) | sample_groups == ""] <- "All"
  groups <- .automlr_panel_names(sample_groups)
  rows <- lapply(groups, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    met <- binary_threshold_metrics(dat$outcome, dat$oof_probability,
                                    threshold = object$threshold)
    data.frame(
      cohort = cohort,
      n = nrow(dat),
      n_positive = sum(dat$outcome == 1L),
      n_negative = sum(dat$outcome == 0L),
      auc = binary_auc(dat$outcome, dat$oof_probability),
      pr_auc = binary_pr_auc(dat$outcome, dat$oof_probability),
      brier = binary_brier(dat$outcome, dat$oof_probability),
      met[, setdiff(names(met), "threshold"), drop = FALSE],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.binary_roc_curve_table <- function(object) {
  pred <- .binary_prediction_table(object)
  sample_groups <- as.character(pred$cohort)
  sample_groups[is.na(sample_groups) | sample_groups == ""] <- "All"
  groups <- .automlr_panel_names(sample_groups)
  rows <- lapply(groups, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    .binary_roc_curve(dat$outcome, dat$oof_probability,
                      model = "Final ensemble", cohort = cohort)
  })
  out <- do.call(rbind, rows)
  out$auc <- vapply(out$cohort, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    binary_auc(dat$outcome, dat$oof_probability)
  }, numeric(1))
  out
}

.binary_pr_curve_table <- function(object) {
  pred <- .binary_prediction_table(object)
  sample_groups <- as.character(pred$cohort)
  sample_groups[is.na(sample_groups) | sample_groups == ""] <- "All"
  groups <- .automlr_panel_names(sample_groups)
  rows <- lapply(groups, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    .binary_pr_curve(dat$outcome, dat$oof_probability,
                     model = "Final ensemble", cohort = cohort)
  })
  out <- do.call(rbind, rows)
  out$pr_auc <- vapply(out$cohort, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    binary_pr_auc(dat$outcome, dat$oof_probability)
  }, numeric(1))
  out$prevalence <- vapply(out$cohort, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    mean(dat$outcome == 1L)
  }, numeric(1))
  out
}

.binary_calibration_export_table <- function(object, groups = 5L) {
  pred <- .binary_prediction_table(object)
  sample_groups <- as.character(pred$cohort)
  sample_groups[is.na(sample_groups) | sample_groups == ""] <- "All"
  cohorts <- .automlr_panel_names(sample_groups)
  rows <- lapply(cohorts, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    .binary_calibration_table(dat$outcome, dat$oof_probability,
                              groups = groups, model = "Final ensemble",
                              cohort = cohort)
  })
  do.call(rbind, rows)
}

.binary_dca_curve_table <- function(object,
                                    thresholds = seq(0.01, 0.80, by = 0.01)) {
  y <- object$training$y
  prob <- object$training$oof_probability %||% object$training$probability
  ok <- is.finite(prob) & !is.na(y)
  y <- as.integer(y[ok])
  prob <- as.numeric(prob[ok])
  n <- length(y)
  if (n == 0L) return(data.frame())
  prevalence <- mean(y == 1L)
  thresholds <- as.numeric(thresholds)
  thresholds <- thresholds[is.finite(thresholds) & thresholds > 0 & thresholds < 1]
  rows <- lapply(thresholds, function(pt) {
    pred <- prob >= pt
    tp <- sum(pred & y == 1L)
    fp <- sum(pred & y == 0L)
    treat_all <- prevalence - (1 - prevalence) * pt / (1 - pt)
    data.frame(
      threshold = pt,
      model_net_benefit = tp / n - fp / n * pt / (1 - pt),
      treat_all_net_benefit = max(treat_all, 0),
      treat_none_net_benefit = 0,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.binary_confusion_matrix_table <- function(object) {
  pred <- .binary_prediction_table(object)
  met <- binary_threshold_metrics(pred$outcome, pred$oof_probability,
                                  threshold = object$threshold)
  data.frame(
    actual = c("Positive", "Positive", "Negative", "Negative"),
    predicted = c("Positive", "Negative", "Positive", "Negative"),
    n = c(met$tp, met$fn, met$fp, met$tn),
    threshold = object$threshold,
    stringsAsFactors = FALSE
  )
}

.binary_feature_importance_table <- function(object, top_n = 20L) {
  X <- object$training$X
  y <- object$training$y
  baseline <- .binary_predict_processed(object, X)
  baseline_auc <- binary_auc(y, baseline)
  rows <- lapply(seq_len(ncol(X)), function(j) {
    X2 <- X
    med <- stats::median(X2[, j], na.rm = TRUE)
    if (!is.finite(med)) med <- 0
    X2[, j] <- med
    prob2 <- .binary_predict_processed(object, X2)
    delta <- baseline - prob2
    data.frame(
      feature = colnames(X)[j],
      auc_drop = baseline_auc - binary_auc(y, prob2),
      mean_abs_prob_change = mean(abs(delta), na.rm = TRUE),
      mean_prob_change = mean(delta, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(-out$mean_abs_prob_change, -out$auc_drop, out$feature,
                   na.last = TRUE), , drop = FALSE]
  row.names(out) <- NULL
  utils::head(out, top_n)
}

.binary_auc_ci <- function(y, prob) {
  y <- as.integer(y)
  prob <- as.numeric(prob)
  ok <- is.finite(prob) & !is.na(y)
  y <- y[ok]
  prob <- prob[ok]
  auc <- binary_auc(y, prob)
  n_pos <- sum(y == 1L)
  n_neg <- sum(y == 0L)
  if (!is.finite(auc) || n_pos < 2L || n_neg < 2L) {
    return(c(auc = auc, lower = NA_real_, upper = NA_real_, se = NA_real_))
  }
  q1 <- auc / (2 - auc)
  q2 <- 2 * auc^2 / (1 + auc)
  se <- sqrt((auc * (1 - auc) + (n_pos - 1) * (q1 - auc^2) +
                (n_neg - 1) * (q2 - auc^2)) / (n_pos * n_neg))
  c(auc = auc,
    lower = max(0, auc - 1.96 * se),
    upper = min(1, auc + 1.96 * se),
    se = se)
}

.binary_model_performance_forest_table <- function(object, top_n = 20L) {
  y <- object$training$y
  rows <- list(data.frame(
    model = "Final ensemble",
    model_type = "ensemble",
    as.list(.binary_auc_ci(y, object$training$oof_probability)),
    pr_auc = binary_pr_auc(y, object$training$oof_probability),
    brier = binary_brier(y, object$training$oof_probability),
    stringsAsFactors = FALSE
  ))
  single <- utils::head(object$evaluation$summary, max(1L, floor(top_n / 2)))
  for (i in seq_len(nrow(single))) {
    key <- single$candidate_key[i]
    rows[[length(rows) + 1L]] <- data.frame(
      model = key,
      model_type = "single",
      as.list(.binary_auc_ci(y, object$evaluation$results[[key]]$prob)),
      pr_auc = binary_pr_auc(y, object$evaluation$results[[key]]$prob),
      brier = binary_brier(y, object$evaluation$results[[key]]$prob),
      stringsAsFactors = FALSE
    )
  }
  combo <- object$combination_evaluation
  if (!is.null(combo) && nrow(combo$summary) > 0L) {
    combo_tab <- utils::head(combo$summary, max(1L, floor(top_n / 2)))
    for (i in seq_len(nrow(combo_tab))) {
      keys <- strsplit(combo_tab$algorithms[i], "|", fixed = TRUE)[[1L]]
      weights <- .binary_parse_weights(combo_tab$weights[i])
      prob <- .combine_prob(combo$prob_matrix[, keys, drop = FALSE],
                            weights[keys])
      rows[[length(rows) + 1L]] <- data.frame(
        model = combo_tab$combination_key[i],
        model_type = "combination",
        as.list(.binary_auc_ci(y, prob)),
        pr_auc = binary_pr_auc(y, prob),
        brier = binary_brier(y, prob),
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  out <- out[order(-out$auc, out$model_type, out$model, na.last = TRUE), ]
  row.names(out) <- NULL
  utils::head(out, top_n)
}

.binary_single_model_cohort_auc_table <- function(object, top_n = 30L) {
  tab <- utils::head(object$evaluation$summary, top_n)
  y <- object$training$y
  groups <- object$training$stability_groups
  if (is.null(groups)) groups <- rep("All", length(y))
  groups <- as.character(groups)
  groups[is.na(groups) | groups == ""] <- "All"
  rows <- lapply(seq_len(nrow(tab)), function(i) {
    key <- tab$candidate_key[i]
    prob <- object$evaluation$results[[key]]$prob
    cohorts <- .automlr_panel_names(groups)
    vals <- lapply(cohorts, function(cohort) {
      idx <- if (cohort == "Overall") seq_along(y) else which(groups == cohort)
      data.frame(
        candidate_key = key,
        algo_key = tab$algo_key[i],
        cohort = cohort,
        auc = binary_auc(y[idx], prob[idx]),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, vals)
  })
  do.call(rbind, rows)
}

.binary_parse_weights <- function(text) {
  if (is.na(text) || !nzchar(text)) return(numeric(0))
  parts <- strsplit(as.character(text), "|", fixed = TRUE)[[1L]]
  vals <- vapply(parts, function(part) {
    pair <- strsplit(part, "=", fixed = TRUE)[[1L]]
    if (length(pair) < 2L) return(NA_real_)
    suppressWarnings(as.numeric(pair[2L]))
  }, numeric(1))
  names(vals) <- vapply(parts, function(part) {
    strsplit(part, "=", fixed = TRUE)[[1L]][1L]
  }, character(1))
  vals[is.finite(vals)]
}

.binary_combination_cohort_auc_table <- function(object, top_n = 30L) {
  combo <- object$combination_evaluation
  if (is.null(combo) || nrow(combo$summary) == 0L) return(data.frame())
  tab <- utils::head(combo$summary, top_n)
  prob_mat <- combo$prob_matrix
  y <- object$training$y
  groups <- object$training$stability_groups
  if (is.null(groups)) groups <- rep("All", length(y))
  groups <- as.character(groups)
  groups[is.na(groups) | groups == ""] <- "All"
  rows <- lapply(seq_len(nrow(tab)), function(i) {
    keys <- strsplit(tab$algorithms[i], "|", fixed = TRUE)[[1L]]
    weights <- .binary_parse_weights(tab$weights[i])
    if (length(weights) == 0L) {
      weights <- stats::setNames(rep(1 / length(keys), length(keys)), keys)
    }
    combined <- .combine_prob(prob_mat[, keys, drop = FALSE], weights[keys])
    cohorts <- .automlr_panel_names(groups)
    vals <- lapply(cohorts, function(cohort) {
      idx <- if (cohort == "Overall") seq_along(y) else which(groups == cohort)
      data.frame(
        combination_key = tab$combination_key[i],
        cohort = cohort,
        auc = binary_auc(y[idx], combined[idx]),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, vals)
  })
  do.call(rbind, rows)
}

.plot_binary_heatmap <- function(tab, file, format, top_n, dpi,
                                 row_col = "candidate_key",
                                 title = "Cohort AUC heatmap") {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  rows <- unique(tab[[row_col]])
  rows <- utils::head(rows, top_n)
  cohorts <- unique(tab$cohort)
  mat <- matrix(NA_real_, nrow = length(rows), ncol = length(cohorts),
                dimnames = list(rows, cohorts))
  for (i in seq_len(nrow(tab))) {
    if (tab[[row_col]][i] %in% rows) {
      mat[tab[[row_col]][i], tab$cohort[i]] <- tab$auc[i]
    }
  }
  mat <- .automlr_drop_empty_metric_rows(mat)
  if (nrow(mat) == 0L) return(FALSE)
  .open_pub_device(file, format, width = max(6.4, 1.8 + 0.75 * ncol(mat)),
                   height = max(4.5, 1.2 + 0.32 * nrow(mat)), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(7, .automlr_left_margin(rownames(mat), base = 7.2), 3, 6))
  pal <- .automlr_metric_palette(100)
  limits <- .automlr_metric_limits(mat, default = c(0.5, 1.0),
                                   lower_bound = 0, upper_bound = 1,
                                   min_span = 0.05)
  idx <- matrix(.automlr_color_index(mat, limits, length(pal)),
                nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, ncol(mat) + 0.5),
                        ylim = c(0.5, nrow(mat) + 0.5),
                        xaxs = "i", yaxs = "i")
  for (r in seq_len(nrow(mat))) {
    for (c in seq_len(ncol(mat))) {
      col <- if (is.na(mat[r, c])) "#F1F1F1" else pal[idx[r, c]]
      graphics::rect(c - 0.5, r - 0.5, c + 0.5, r + 0.5,
                     col = col, border = "white")
      if (is.finite(mat[r, c])) {
        graphics::text(c, r, .fmt_num(mat[r, c]), cex = 0.56)
      } else {
        graphics::text(c, r, "NA", cex = 0.45, col = "#8A8A8A")
      }
    }
  }
  graphics::axis(1, at = seq_len(ncol(mat)), labels = colnames(mat), las = 2,
                 cex.axis = .automlr_label_cex(colnames(mat), base = 0.72))
  graphics::axis(2, at = seq_len(nrow(mat)), labels = rownames(mat), las = 2,
                 cex.axis = .automlr_label_cex(rownames(mat), base = 0.66))
  graphics::title(title, xlab = "", ylab = "")
  graphics::mtext("Overall / cohort", side = 1, line = 5.5, cex = 0.78)
  .automlr_draw_metric_legend(limits, pal, "AUC", x = ncol(mat) + 0.55,
                              y0 = 0.7, y1 = nrow(mat) + 0.3,
                              width = 0.14, cex = 0.58)
  graphics::box()
  TRUE
}

.plot_binary_benchmark <- function(object, file, format, top_n, dpi) {
  tab <- utils::head(object$combination_evaluation$summary, top_n)
  if (nrow(tab) == 0L) return(FALSE)
  cohort_tab <- .binary_combination_cohort_auc_table(object, top_n = top_n)
  rows <- unique(cohort_tab$combination_key)
  rows <- utils::head(rows, top_n)
  cohorts <- unique(cohort_tab$cohort)
  mat <- matrix(NA_real_, nrow = length(rows), ncol = length(cohorts),
                dimnames = list(rows, cohorts))
  for (i in seq_len(nrow(cohort_tab))) {
    if (cohort_tab$combination_key[i] %in% rows) {
      mat[cohort_tab$combination_key[i], cohort_tab$cohort[i]] <-
        cohort_tab$auc[i]
    }
  }
  mat <- .automlr_drop_empty_metric_rows(mat)
  if (nrow(mat) == 0L) return(FALSE)
  row_labels <- rownames(mat)
  width <- max(11.4, 4.8 + 0.74 * ncol(mat) +
                 0.12 * max(nchar(row_labels, type = "width")))
  .open_pub_device(file, format, width = width,
                   height = max(4.8, 0.36 * nrow(mat) + 1.8), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(c(1, 2), nrow = 1L), widths = c(1.50, 3.00))
  graphics::par(mar = c(7, .automlr_left_margin(rownames(mat), base = 7.2), 4.1, 0.5))
  pal <- .automlr_metric_palette(100)
  limits <- .automlr_metric_limits(mat, default = c(0.5, 1.0),
                                   lower_bound = 0, upper_bound = 1,
                                   min_span = 0.05)
  idx <- matrix(.automlr_color_index(mat, limits, length(pal)),
                nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, ncol(mat) + 0.5),
                        ylim = c(0.5, nrow(mat) + 0.5),
                        xaxs = "i", yaxs = "i")
  for (r in seq_len(nrow(mat))) {
    for (c in seq_len(ncol(mat))) {
      col <- if (is.na(mat[r, c])) "#F1F1F1" else pal[idx[r, c]]
      graphics::rect(c - 0.5, r - 0.5, c + 0.5, r + 0.5,
                     col = col, border = "white")
      if (is.finite(mat[r, c])) graphics::text(c, r, .fmt_num(mat[r, c]), cex = 0.54) else {
        graphics::text(c, r, "NA", cex = 0.45, col = "#8A8A8A")
      }
    }
  }
  graphics::axis(1, at = seq_len(ncol(mat)), labels = colnames(mat), las = 2,
                 cex.axis = .automlr_label_cex(colnames(mat), base = 0.72))
  graphics::axis(2, at = seq_len(nrow(mat)), labels = rownames(mat), las = 2,
                 cex.axis = .automlr_label_cex(rownames(mat), base = 0.64))
  graphics::title("Benchmark\nmatrix", xlab = "", ylab = "",
                  cex.main = 0.84)
  graphics::mtext("Overall / cohort", side = 1, line = 5.5, cex = 0.78)
  graphics::box()
  right_left <- .automlr_left_margin(row_labels, base = 4.6,
                                     per_char = 0.10, max_margin = 12)
  graphics::par(mar = c(6, right_left, 4.1, 4.8))
  tab <- tab[tab$combination_key %in% rownames(mat), , drop = FALSE]
  vals <- rev(tab$auc)
  labels <- rev(tab$combination_key)
  bar_xlim <- .automlr_metric_limits(vals, default = c(0.5, 1.0),
                                     lower_bound = 0, upper_bound = 1,
                                     min_span = 0.05, include = 0.5)
  bar_xlim[2L] <- min(1, bar_xlim[2L] + 0.10 * diff(bar_xlim))
  bp <- graphics::barplot(vals, horiz = TRUE, names.arg = rep("", length(vals)),
                          xlim = bar_xlim,
                          col = "#7E9AA6", border = NA,
                          main = "Mean AUC", xlab = "AUC",
                          axes = FALSE, cex.main = 0.88)
  graphics::axis(1, las = 2, cex.axis = 0.68)
  graphics::axis(2, at = bp, labels = .automlr_label_wrap(labels, width = 18L),
                 las = 2, tick = FALSE,
                 cex.axis = .automlr_label_cex(labels, base = 0.54,
                                               min_cex = 0.34))
  graphics::text(pmin(bar_xlim[2L], vals + 0.025 * diff(bar_xlim)), bp,
                 labels = .fmt_num(vals), adj = 0, cex = 0.62, xpd = NA)
  graphics::box()
  TRUE
}

.plot_binary_curve <- function(tab, file, format, dpi, type = c("roc", "pr")) {
  type <- match.arg(type)
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  .open_pub_device(file, format, width = 6.2, height = 5.0, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.6, 4.8, 2.5, 1.0))
  cohorts <- unique(tab$cohort)
  cols <- .morandi_palette(length(cohorts))
  legend_labels <- cohorts
  legend_x <- numeric(0)
  legend_y <- numeric(0)
  if (type == "roc") {
    graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "1 - specificity",
                   ylab = "Sensitivity", main = "ROC curves")
    graphics::abline(0, 1, col = "#BDBDBD", lty = 2)
    for (i in seq_along(cohorts)) {
      one <- tab[tab$cohort == cohorts[i], , drop = FALSE]
      graphics::lines(one$false_positive_rate, one$sensitivity,
                      col = cols[(i - 1L) %% length(cols) + 1L], lwd = 1.8)
      legend_x <- c(legend_x, one$false_positive_rate)
      legend_y <- c(legend_y, one$sensitivity)
      legend_labels[i] <- sprintf("%s (AUC=%s)", cohorts[i],
                                  .fmt_num(unique(one$auc)[1L]))
    }
  } else {
    graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "Recall",
                   ylab = "Precision", main = "Precision-recall curves")
    prev <- tab$prevalence[tab$cohort == "Overall"][1L]
    if (is.finite(prev)) graphics::abline(h = prev, col = "#BDBDBD", lty = 2)
    for (i in seq_along(cohorts)) {
      one <- tab[tab$cohort == cohorts[i], , drop = FALSE]
      graphics::lines(one$recall, one$precision,
                      col = cols[(i - 1L) %% length(cols) + 1L], lwd = 1.8)
      legend_x <- c(legend_x, one$recall)
      legend_y <- c(legend_y, one$precision)
      legend_labels[i] <- sprintf("%s (PR-AUC=%s)", cohorts[i],
                                  .fmt_num(unique(one$pr_auc)[1L]))
    }
  }
  graphics::grid(col = "#ECE7E1")
  graphics::legend(.automlr_legend_position(legend_x, legend_y, "bottomleft"),
                   legend = legend_labels,
                   col = cols[seq_along(cohorts)], lwd = 1.8, bty = "n",
                   cex = .automlr_legend_cex(legend_labels, base = 0.72))
  TRUE
}

.plot_binary_calibration <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  .open_pub_device(file, format, width = 5.4, height = 5.0, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.5, 4.5, 2.4, 1))
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1),
                 xlab = "Predicted probability", ylab = "Observed rate",
                 main = "Calibration")
  graphics::abline(0, 1, col = "#BDBDBD", lty = 2)
  cohorts <- unique(tab$cohort)
  cols <- .morandi_palette(length(cohorts))
  legend_x <- numeric(0)
  legend_y <- numeric(0)
  for (i in seq_along(cohorts)) {
    one <- tab[tab$cohort == cohorts[i], , drop = FALSE]
    graphics::lines(one$predicted, one$observed, type = "b", pch = 19,
                    col = cols[(i - 1L) %% length(cols) + 1L], lwd = 1.6)
    legend_x <- c(legend_x, one$predicted)
    legend_y <- c(legend_y, one$observed)
  }
  graphics::legend(.automlr_legend_position(legend_x, legend_y, "topleft"),
                   legend = cohorts,
                   col = cols[seq_along(cohorts)], lwd = 1.6, pch = 19,
                   bty = "n",
                   cex = .automlr_legend_cex(cohorts, base = 0.72))
  TRUE
}

.plot_binary_confusion <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  mat <- matrix(0, nrow = 2, ncol = 2,
                dimnames = list(Actual = c("Positive", "Negative"),
                                Predicted = c("Positive", "Negative")))
  for (i in seq_len(nrow(tab))) mat[tab$actual[i], tab$predicted[i]] <- tab$n[i]
  .open_pub_device(file, format, width = 4.6, height = 4.2, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4, 5, 3, 1))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, 2.5), ylim = c(0.5, 2.5))
  pal <- c("#F8F2EC", "#7E9AA6")
  rng <- range(mat, finite = TRUE)
  for (r in 1:2) for (c in 1:2) {
    shade <- if (diff(rng) == 0) 2 else 1 + round((mat[r, c] - rng[1]) / diff(rng))
    graphics::rect(c - 0.5, 2.5 - r, c + 0.5, 3.5 - r,
                   col = pal[shade], border = "white")
    graphics::text(c, 3 - r, mat[r, c],
                   cex = .automlr_label_cex(c(rownames(mat), colnames(mat)),
                                            base = 1.1, min_cex = 0.62,
                                            max_cex = 1.1))
  }
  graphics::axis(1, at = 1:2, labels = colnames(mat))
  graphics::axis(2, at = 1:2, labels = rev(rownames(mat)), las = 2)
  graphics::title("Confusion matrix", xlab = "Predicted", ylab = "Actual")
  TRUE
}

.plot_binary_dca <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  .open_pub_device(file, format, width = 6.0, height = 4.8, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.5, 4.8, 2.4, 1.4))
  ylim <- .automlr_metric_limits(c(tab$model_net_benefit,
                                   tab$treat_all_net_benefit, 0),
                                 default = c(0, 0.2), lower_bound = 0,
                                 min_span = 0.04, include = 0)
  xlim <- c(0, max(tab$threshold, na.rm = TRUE))
  graphics::plot(NA, xlim = xlim, ylim = ylim,
                 xlab = "Threshold probability", ylab = "Net benefit",
                 main = "Decision curve analysis")
  graphics::grid(col = "#ECE7E1")
  graphics::lines(tab$threshold, tab$model_net_benefit,
                  col = "#4F6D7A", lwd = 2.4)
  graphics::lines(tab$threshold, tab$treat_all_net_benefit,
                  col = "#C9A1A0", lwd = 1.6, lty = 2)
  graphics::abline(h = 0, col = "#777777", lty = 3)
  legend_labels <- c("Model", "Treat all", "Treat none")
  graphics::legend(.automlr_legend_position(
    c(tab$threshold, tab$threshold),
    c(tab$model_net_benefit, tab$treat_all_net_benefit),
    "topright"
  ), legend = legend_labels,
                   col = c("#4F6D7A", "#C9A1A0", "#777777"),
                   lwd = c(2, 1.6, 1), lty = c(1, 2, 3), bty = "n",
                   cex = .automlr_legend_cex(legend_labels, base = 0.72))
  TRUE
}

.plot_binary_feature_importance <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  left_mar <- .automlr_left_margin(tab$feature, base = 7.2)
  .open_pub_device(file, format, width = max(6.4, 3.2 + 0.22 * left_mar),
                   height = max(4.3, 0.32 * nrow(tab) + 1.4), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.6, left_mar, 2.4, 1))
  vals <- rev(tab$mean_abs_prob_change)
  labs <- rev(tab$feature)
  xlim <- .automlr_metric_limits(vals, default = range(c(0, vals), na.rm = TRUE),
                                 lower_bound = 0,
                                 min_span = max(0.05, 0.05 * max(vals, na.rm = TRUE)),
                                 include = 0)
  xlim[2L] <- xlim[2L] + 0.14 * diff(xlim)
  bp <- graphics::barplot(vals, horiz = TRUE, names.arg = labs, las = 2,
                          col = "#8DAEAA", border = NA,
                          xlim = xlim,
                          xlab = "Mean absolute probability change",
                          main = "Feature importance",
                          cex.names = .automlr_label_cex(labs, base = 0.68))
  graphics::text(vals + 0.02 * diff(xlim), bp, labels = .fmt_num(vals),
                 adj = 0, cex = 0.62, xpd = NA)
  TRUE
}

.plot_binary_model_forest <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  tab <- tab[order(tab$auc, tab$model), , drop = FALSE]
  xlim <- .automlr_metric_limits(c(tab$lower, tab$upper, tab$auc),
                                 default = c(0.5, 1.0),
                                 lower_bound = 0, upper_bound = 1,
                                 min_span = 0.05)
  .open_pub_device(file, format, width = 7.0,
                   height = max(4.5, 0.32 * nrow(tab) + 1.5), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.5, .automlr_left_margin(tab$model, base = 7.2), 2.5, 1.4))
  y_pos <- seq_len(nrow(tab))
  graphics::plot(NA, xlim = xlim, ylim = range(y_pos) + c(-0.6, 0.6),
                 xlab = "OOF ROC AUC (95% CI)", ylab = "",
                 yaxt = "n", main = "Model performance forest")
  graphics::grid(col = "#ECE7E1")
  if (0.5 >= xlim[1L] && 0.5 <= xlim[2L]) graphics::abline(v = 0.5, col = "#BDBDBD", lty = 2)
  cols <- ifelse(tab$model_type == "ensemble", "#B85C4A",
                 ifelse(tab$model_type == "combination", "#7E9AA6", "#8DAEAA"))
  for (i in seq_len(nrow(tab))) {
    if (is.finite(tab$lower[i]) && is.finite(tab$upper[i])) {
      graphics::segments(tab$lower[i], y_pos[i], tab$upper[i], y_pos[i],
                         col = "#555555", lwd = 1.2)
    }
    graphics::points(tab$auc[i], y_pos[i], pch = 15, col = cols[i], cex = 1.1)
    graphics::text(min(xlim[2L], tab$auc[i] + 0.025 * diff(xlim)), y_pos[i],
                   labels = .fmt_num(tab$auc[i]), adj = 0, cex = 0.62)
  }
  graphics::axis(2, at = y_pos, labels = tab$model, las = 2,
                 cex.axis = .automlr_label_cex(tab$model, base = 0.64))
  TRUE
}

.binary_save_pub_plot <- function(object, type, output_dir, formats, top_n, dpi) {
  stem <- switch(type,
                 all_model_heatmap = "fig1_all_model_cohort_auc_heatmap",
                 combination_benchmark = "fig2_combination_benchmark_matrix",
                 roc_panel = "fig3_roc_curve_panel",
                 pr_panel = "fig4_pr_curve_panel",
                 calibration = "fig5_calibration_curve",
                 confusion = "fig6_confusion_matrix",
                 dca = "fig7_decision_curve_analysis",
                 feature_importance = "fig8_feature_importance_barplot",
                 model_performance_forest = "fig9_model_performance_forest")
  out <- character(0)
  for (fmt in formats) {
    file <- file.path(output_dir, sprintf("%s.%s", stem, fmt))
    ok <- switch(type,
                 all_model_heatmap = .plot_binary_heatmap(
                   .binary_single_model_cohort_auc_table(object, top_n),
                   file, fmt, top_n, dpi, row_col = "candidate_key",
                   title = "All model cohort AUC"
                 ),
                 combination_benchmark = .plot_binary_benchmark(object, file, fmt, top_n, dpi),
                 roc_panel = .plot_binary_curve(.binary_roc_curve_table(object), file, fmt, dpi, "roc"),
                 pr_panel = .plot_binary_curve(.binary_pr_curve_table(object), file, fmt, dpi, "pr"),
                 calibration = .plot_binary_calibration(.binary_calibration_export_table(object), file, fmt, dpi),
                 confusion = .plot_binary_confusion(.binary_confusion_matrix_table(object), file, fmt, dpi),
                 dca = .plot_binary_dca(.binary_dca_curve_table(object), file, fmt, dpi),
                 feature_importance = .plot_binary_feature_importance(
                   .binary_feature_importance_table(object, top_n), file, fmt, dpi
                 ),
                 model_performance_forest = .plot_binary_model_forest(
                   .binary_model_performance_forest_table(object, top_n), file, fmt, dpi
                 ))
    if (isTRUE(ok)) out <- c(out, file)
  }
  out
}

.binary_publication_plot_types <- function() {
  c("all_model_heatmap", "combination_benchmark", "roc_panel", "pr_panel",
    "calibration", "confusion", "dca", "feature_importance",
    "model_performance_forest")
}

.binary_publication_caption <- function(file) {
  stem <- tools::file_path_sans_ext(basename(file))
  switch(stem,
         fig1_all_model_cohort_auc_heatmap = "All binary model ROC AUC heatmap across overall and cohort-specific evaluations.",
         fig2_combination_benchmark_matrix = "Binary model-combination benchmark matrix with overall and cohort-level AUC.",
         fig3_roc_curve_panel = "ROC curves for the final binary ensemble.",
         fig4_pr_curve_panel = "Precision-recall curves for the final binary ensemble.",
         fig5_calibration_curve = "Calibration curves comparing predicted probability and observed positive rate.",
         fig6_confusion_matrix = "Confusion matrix at the selected classification threshold.",
         fig7_decision_curve_analysis = "Decision curve analysis for binary clinical utility review.",
         fig8_feature_importance_barplot = "Feature importance by median-ablation probability change.",
         fig9_model_performance_forest = "Model performance forest plot showing OOF ROC AUC with approximate 95% CI.",
         basename(file))
}

#' Render an HTML report for a fitted binary ensemble.
#'
#' @param object Object returned by `fit_binary_ensemble()`.
#' @param output_dir Report directory.
#' @param report_file HTML file name.
#' @param title Report title.
#' @param top_n Number of top rows.
#' @param overwrite Logical.
#' @param summary_language `"bilingual"`, `"en"`, or `"zh"`.
#' @return Invisibly returns report path.
#' @export
render_binary_report <- function(object,
                                 output_dir = "automlr_binary_report",
                                 report_file = "index.html",
                                 title = "AutoMLR Binary Report",
                                 top_n = 20L,
                                 overwrite = TRUE,
                                 summary_language = c("bilingual", "en", "zh")) {
  stopifnot(inherits(object, "automlr_binary_ensemble"))
  summary_language <- match.arg(summary_language)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  fig_dir <- file.path(output_dir, "figures")
  table_dir <- file.path(output_dir, "tables")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  html_path <- file.path(output_dir, report_file)
  if (file.exists(html_path) && !isTRUE(overwrite)) {
    stop(sprintf("Report already exists: %s", html_path), call. = FALSE)
  }
  summary_path <- file.path(output_dir, "summary_report.md")
  summary_text <- summarize_binary_analysis_results(
    object, top_n = min(5L, top_n), language = summary_language
  )
  writeLines(summary_text, summary_path)
  pub_files <- unlist(lapply(.binary_publication_plot_types(), function(type) {
    .binary_save_pub_plot(object, type, fig_dir, formats = "png",
                          top_n = top_n, dpi = 160L)
  }), use.names = FALSE)
  pub_figures <- file.path("figures", basename(pub_files))
  utils::write.csv(object$evaluation$summary,
                   file.path(table_dir, "single_models.csv"), row.names = FALSE)
  utils::write.csv(object$combination_evaluation$summary,
                   file.path(table_dir, "combinations.csv"), row.names = FALSE)
  figure_html <- if (length(pub_figures) > 0L) {
    paste(sprintf('<figure><img src="%s" alt="%s"><figcaption>%s</figcaption></figure>',
                  pub_figures, .html_escape(basename(pub_figures)),
                  .html_escape(vapply(pub_figures, .binary_publication_caption,
                                      character(1)))),
          collapse = "\n")
  } else "<p>No figures were generated.</p>"
  html <- c(
    "<!doctype html>",
    "<html lang=\"en\"><head><meta charset=\"utf-8\">",
    sprintf("<title>%s</title>", .html_escape(title)),
    "<style>body{font-family:-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif;margin:32px;color:#222;line-height:1.45} table{border-collapse:collapse;width:100%;font-size:13px} th,td{border:1px solid #ddd;padding:6px 8px;text-align:left} th{background:#f3f5f7} img{max-width:100%;height:auto;border:1px solid #ddd} figure{margin:20px 0} code{background:#f6f8fa;padding:2px 4px}</style>",
    "</head><body>",
    sprintf("<h1>%s</h1>", .html_escape(title)),
    sprintf("<p class=\"meta\">Generated: %s</p>", .html_escape(as.character(Sys.time()))),
    "<h2>Run Summary</h2>",
    sprintf("<p><strong>Selected candidates:</strong> %s</p>",
            paste(.html_escape(object$selected_candidates), collapse = ", ")),
    sprintf("<p><strong>Threshold:</strong> %s (%s)</p>",
            .fmt_num(object$threshold), .html_escape(object$threshold_method)),
    "<p>Default binary model selection is driven by ROC AUC. PR-AUC, threshold metrics, calibration, DCA, cohort stability, and explainability outputs are diagnostics.</p>",
    "<h2>Interpretation Summary</h2>",
    sprintf("<pre>%s</pre>", .html_escape(paste(summary_text, collapse = "\n"))),
    "<h2>Publication Figures</h2>",
    figure_html,
    "<h2>Top Single Models</h2>",
    .table_to_html(object$evaluation$summary, max_rows = top_n),
    "<h2>Top Combinations</h2>",
    .table_to_html(object$combination_evaluation$summary, max_rows = top_n),
    "<h2>Files</h2>",
    "<p>The exported bundle includes four step-specific interpretation documents: data preparation, base-model screening, ensemble selection, and explainability / clinical utility.</p>",
    "<ul><li><code>summaries/summary_report.md</code></li><li><code>summaries/data_summary.md</code></li><li><code>summaries/base_model_summary.md</code></li><li><code>summaries/ensemble_summary.md</code></li><li><code>summaries/explainability_summary.md</code></li><li><code>tables/predicted_probabilities.csv</code></li><li><code>figures/</code></li></ul>",
    "</body></html>"
  )
  writeLines(html, html_path, useBytes = TRUE)
  invisible(normalizePath(html_path, winslash = "/", mustWork = TRUE))
}

#' Export binary AutoMLR results.
#'
#' @param object Object returned by `fit_binary_ensemble()`.
#' @param output_dir Output directory.
#' @param publication Logical, write publication-style figures.
#' @param formats Figure formats: `"png"` and/or `"pdf"`.
#' @param dpi PNG resolution.
#' @param top_n Number of top rows.
#' @param overwrite Logical.
#' @param summary_language `"bilingual"`, `"en"`, or `"zh"`.
#' @return A list of exported paths.
#' @export
export_binary_results <- function(object,
                                  output_dir = "automlr_binary_results",
                                  publication = TRUE,
                                  formats = c("pdf", "png"),
                                  dpi = 300L,
                                  top_n = 20L,
                                  overwrite = TRUE,
                                  summary_language = c("bilingual", "en", "zh")) {
  stopifnot(inherits(object, "automlr_binary_ensemble"))
  formats <- match.arg(formats, c("pdf", "png"), several.ok = TRUE)
  summary_language <- match.arg(summary_language)
  dirs <- list(
    report = file.path(output_dir, "report"),
    pub_fig = file.path(output_dir, "figures", "publication"),
    tables = file.path(output_dir, "tables"),
    summaries = file.path(output_dir, "summaries"),
    objects = file.path(output_dir, "objects"),
    logs = file.path(output_dir, "logs")
  )
  for (dir in dirs) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  report_path <- render_binary_report(
    object, output_dir = dirs$report, report_file = "index.html",
    title = "AutoMLR Binary Report", top_n = top_n, overwrite = overwrite,
    summary_language = summary_language
  )
  tables <- c(
    single_models = file.path(dirs$tables, "single_models.csv"),
    combinations = file.path(dirs$tables, "combinations.csv"),
    predicted_probabilities = file.path(dirs$tables, "predicted_probabilities.csv"),
    threshold_metrics = file.path(dirs$tables, "threshold_metrics.csv"),
    cohort_performance = file.path(dirs$tables, "cohort_performance.csv"),
    all_model_cohort_auc = file.path(dirs$tables, "all_model_cohort_auc.csv"),
    all_combination_cohort_auc = file.path(dirs$tables, "all_combination_cohort_auc.csv"),
    roc_curve = file.path(dirs$tables, "roc_curve.csv"),
    pr_curve = file.path(dirs$tables, "pr_curve.csv"),
    calibration_curve = file.path(dirs$tables, "calibration_curve.csv"),
    dca_curve = file.path(dirs$tables, "dca_curve.csv"),
    confusion_matrix = file.path(dirs$tables, "confusion_matrix.csv"),
    feature_importance = file.path(dirs$tables, "feature_importance.csv"),
    model_performance_forest = file.path(dirs$tables, "model_performance_forest.csv"),
    preprocessing_report = file.path(dirs$tables, "preprocessing_report.csv"),
    resampling_manifest = file.path(dirs$tables, "resampling_manifest.csv")
  )
  utils::write.csv(object$evaluation$summary, tables["single_models"], row.names = FALSE)
  utils::write.csv(object$combination_evaluation$summary, tables["combinations"], row.names = FALSE)
  utils::write.csv(.binary_prediction_table(object), tables["predicted_probabilities"], row.names = FALSE)
  utils::write.csv(.binary_threshold_metrics_table(object), tables["threshold_metrics"], row.names = FALSE)
  utils::write.csv(.binary_cohort_performance_table(object), tables["cohort_performance"], row.names = FALSE)
  utils::write.csv(.binary_single_model_cohort_auc_table(object, top_n = Inf), tables["all_model_cohort_auc"], row.names = FALSE)
  utils::write.csv(.binary_combination_cohort_auc_table(object, top_n = Inf), tables["all_combination_cohort_auc"], row.names = FALSE)
  utils::write.csv(.binary_roc_curve_table(object), tables["roc_curve"], row.names = FALSE)
  utils::write.csv(.binary_pr_curve_table(object), tables["pr_curve"], row.names = FALSE)
  utils::write.csv(.binary_calibration_export_table(object), tables["calibration_curve"], row.names = FALSE)
  utils::write.csv(.binary_dca_curve_table(object), tables["dca_curve"], row.names = FALSE)
  utils::write.csv(.binary_confusion_matrix_table(object), tables["confusion_matrix"], row.names = FALSE)
  utils::write.csv(.binary_feature_importance_table(object, top_n = top_n), tables["feature_importance"], row.names = FALSE)
  utils::write.csv(.binary_model_performance_forest_table(object, top_n = top_n), tables["model_performance_forest"], row.names = FALSE)
  utils::write.csv(object$preprocessing_audit %||% data.frame(), tables["preprocessing_report"], row.names = FALSE)
  utils::write.csv(object$evaluation$resampling_manifest %||% data.frame(), tables["resampling_manifest"], row.names = FALSE)

  summaries <- c(
    summary_report = file.path(dirs$summaries, "summary_report.md"),
    data_summary = file.path(dirs$summaries, "data_summary.md"),
    base_model_summary = file.path(dirs$summaries, "base_model_summary.md"),
    ensemble_summary = file.path(dirs$summaries, "ensemble_summary.md"),
    explainability_summary = file.path(dirs$summaries, "explainability_summary.md")
  )
  writeLines(summarize_binary_analysis_results(object, top_n = min(5L, top_n),
                                               language = summary_language),
             summaries["summary_report"])
  writeLines(summarize_binary_data_preparation(object, top_n = min(10L, top_n),
                                               language = summary_language),
             summaries["data_summary"])
  writeLines(summarize_binary_base_models(object, top_n = min(5L, top_n),
                                          language = summary_language),
             summaries["base_model_summary"])
  writeLines(summarize_binary_ensemble_results(object, top_n = min(5L, top_n),
                                               language = summary_language),
             summaries["ensemble_summary"])
  writeLines(summarize_binary_explainability_results(object, top_n = min(5L, top_n),
                                                     language = summary_language),
             summaries["explainability_summary"])

  objects <- c(
    fitted_ensemble = file.path(dirs$objects, "fitted_binary_ensemble.rds"),
    params = file.path(dirs$objects, "binary_params.rds")
  )
  saveRDS(object, objects["fitted_ensemble"])
  saveRDS(object$params, objects["params"])
  logs <- c(session_info = file.path(dirs$logs, "session_info.txt"))
  writeLines(capture.output(utils::sessionInfo()), logs["session_info"])

  pub_files <- character(0)
  if (isTRUE(publication)) {
    pub_files <- unlist(lapply(.binary_publication_plot_types(), function(type) {
      .binary_save_pub_plot(object, type, dirs$pub_fig, formats, top_n, dpi)
    }), use.names = FALSE)
  }
  invisible(list(
    output_dir = normalizePath(output_dir, winslash = "/", mustWork = TRUE),
    report = report_path,
    publication_figures = normalizePath(pub_files, winslash = "/", mustWork = FALSE),
    tables = normalizePath(unname(tables), winslash = "/", mustWork = TRUE),
    summaries = normalizePath(unname(summaries), winslash = "/", mustWork = TRUE),
    objects = normalizePath(unname(objects), winslash = "/", mustWork = TRUE),
    logs = normalizePath(unname(logs), winslash = "/", mustWork = TRUE)
  ))
}
