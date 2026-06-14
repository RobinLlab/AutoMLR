.html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

.fmt_num <- function(x, digits = 3L) {
  ifelse(is.finite(x), formatC(x, digits = digits, format = "f"), "")
}

.fmt_pval <- function(p, digits = 2L, eps = 1e-4) {
  if (!is.finite(p)) return("NA")
  if (p < eps) return(sprintf("<%.0e", eps))
  formatC(p, digits = digits, format = "fg")
}

.fmt_hr_ci <- function(hr, low, high, digits = 2L) {
  if (!is.finite(hr) || !is.finite(low) || !is.finite(high)) {
    return("not estimable")
  }
  sprintf("%s (%s-%s)", .fmt_num(hr, digits), .fmt_num(low, digits),
          .fmt_num(high, digits))
}

.table_to_html <- function(tab, max_rows = 20L) {
  if (is.null(tab) || nrow(tab) == 0L) return("<p>No rows available.</p>")
  tab <- utils::head(tab, max_rows)
  cols <- names(tab)
  header <- paste(sprintf("<th>%s</th>", .html_escape(cols)), collapse = "")
  rows <- apply(tab, 1L, function(row) {
    paste0("<tr>", paste(sprintf("<td>%s</td>", .html_escape(row)), collapse = ""), "</tr>")
  })
  paste0("<table><thead><tr>", header, "</tr></thead><tbody>",
         paste(rows, collapse = "\n"), "</tbody></table>")
}

.save_barplot <- function(values, labels, file, main, ylab = "C-index") {
  ok <- is.finite(values)
  if (!any(ok)) return(FALSE)
  values <- values[ok]
  labels <- labels[ok]
  grDevices::png(file, width = 1200, height = 720, res = 120)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(8, 5, 4, 1))
  graphics::barplot(values, names.arg = labels, las = 2, cex.names = 0.75,
                    col = "#4C78A8", border = NA, ylim = c(0, max(1, values, na.rm = TRUE)),
                    main = main, ylab = ylab)
  graphics::abline(h = 0.5, col = "#D55E00", lty = 2)
  TRUE
}

.save_stability_plot <- function(tab, file) {
  needed <- c("cindex", "stability_score")
  if (!all(needed %in% names(tab))) return(FALSE)
  ok <- is.finite(tab$cindex) & is.finite(tab$stability_score)
  if (sum(ok) < 2L) return(FALSE)
  grDevices::png(file, width = 900, height = 720, res = 120)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(5, 5, 4, 1))
  graphics::plot(tab$stability_score[ok], tab$cindex[ok],
                 xlab = "Stability score", ylab = "C-index",
                 main = "Combination Stability vs C-index",
                 pch = 19, col = "#59A14F")
  graphics::abline(h = stats::median(tab$cindex[ok], na.rm = TRUE),
                   v = stats::median(tab$stability_score[ok], na.rm = TRUE),
                   col = "#999999", lty = 2)
  TRUE
}

.select_report_columns <- function(tab, cols) {
  cols <- intersect(cols, names(tab))
  out <- tab[, cols, drop = FALSE]
  for (col in names(out)) {
    if (is.numeric(out[[col]])) out[[col]] <- .fmt_num(out[[col]])
  }
  out
}

.open_pub_device <- function(file, format = c("png", "pdf"),
                             width = 7, height = 5, dpi = 300) {
  format <- match.arg(format)
  if (format == "png") {
    grDevices::png(file, width = width, height = height, units = "in", res = dpi)
  } else {
    grDevices::pdf(file, width = width, height = height, useDingbats = FALSE)
  }
}

.training_groups <- function(object) {
  y <- object$training$y
  groups <- object$training$stability_groups
  if (is.null(y)) return(character(0))
  if (is.null(groups) || length(groups) != nrow(y)) {
    groups <- rep("All", nrow(y))
  }
  groups <- as.character(groups)
  groups[is.na(groups) | groups == ""] <- "Missing"
  groups
}

.combination_cohort_cindex_table <- function(object, top_n = Inf) {
  groups <- object$training$stability_groups
  y <- object$training$y
  risk_mat <- object$combination_evaluation$risk_matrix
  combo_tab <- object$combination_evaluation$summary %||% data.frame()
  if (is.null(y) || is.null(risk_mat) || nrow(combo_tab) == 0L) {
    return(data.frame())
  }
  groups <- .training_groups(object)
  combo_tab <- combo_tab[order(-combo_tab$cindex, combo_tab$combination_key,
                               na.last = TRUE), , drop = FALSE]
  if (!is.null(top_n) && is.finite(top_n)) combo_tab <- utils::head(combo_tab, top_n)
  cohorts <- unique(groups)
  rows <- lapply(seq_len(nrow(combo_tab)), function(i) {
    keys <- strsplit(combo_tab$algorithms[i], "|", fixed = TRUE)[[1L]]
    keys <- intersect(keys, colnames(risk_mat))
    if (length(keys) == 0L) return(NULL)
    weights <- .combo_weights(keys, object$combination_evaluation$loocv_set,
                              object$combination_evaluation$weight_method)
    risk <- .combine_risk(risk_mat[, keys, drop = FALSE], weights)
    vals <- vapply(cohorts, function(cohort) {
      idx <- which(groups == cohort)
      cindex_harrell(as.numeric(y[idx, "time"]), as.integer(y[idx, "status"]),
                     risk[idx])
    }, numeric(1))
    data.frame(
      combination_key = combo_tab$combination_key[i],
      algorithms = combo_tab$algorithms[i],
      n_models = combo_tab$n_models[i],
      weight_method = combo_tab$weight_method[i],
      overall_cindex = combo_tab$cindex[i],
      mean_cohort_cindex = mean(vals, na.rm = TRUE),
      cohort = cohorts,
      cindex = vals,
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.cohort_cindex_table <- function(object, top_n = 12L) {
  tab <- .combination_cohort_cindex_table(object, top_n = top_n)
  if (is.null(tab) || nrow(tab) == 0L) return(data.frame())
  tab[, c("combination_key", "cohort", "cindex"), drop = FALSE]
}

.plot_pub_combination_benchmark_heatmap <- function(object, file, format, top_n, dpi) {
  tab <- .combination_cohort_cindex_table(object, top_n = top_n)
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  combos <- unique(tab$combination_key[order(-tab$mean_cohort_cindex,
                                             -tab$overall_cindex,
                                             tab$combination_key,
                                             na.last = TRUE)])
  cohorts <- unique(tab$cohort)
  heat_cols <- .automlr_panel_names(cohorts)
  mat <- matrix(NA_real_, nrow = length(combos), ncol = length(heat_cols),
                dimnames = list(combos, heat_cols))
  mean_cindex <- numeric(length(combos))
  names(mean_cindex) <- combos
  for (combo in combos) {
    sub <- tab[tab$combination_key == combo, , drop = FALSE]
    if ("Overall" %in% colnames(mat)) mat[combo, "Overall"] <- sub$overall_cindex[1L]
    mean_cindex[combo] <- sub$mean_cohort_cindex[1L]
    for (i in seq_len(nrow(sub))) {
      if (sub$cohort[i] %in% colnames(mat)) {
        mat[combo, sub$cohort[i]] <- sub$cindex[i]
      }
    }
  }
  mat <- .automlr_drop_empty_metric_rows(mat)
  if (nrow(mat) == 0L) return(FALSE)
  mean_cindex <- mean_cindex[rownames(mat)]

  row_labels <- rownames(mat)
  width <- max(11.4, 4.8 + 0.74 * ncol(mat) +
                 0.12 * max(nchar(row_labels, type = "width")))
  .open_pub_device(file, format, width = width,
                   height = max(5.0, 1.8 + 0.28 * nrow(mat)), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(c(1, 2), nrow = 1L), widths = c(1.50, 3.00))

  z <- mat[nrow(mat):1, , drop = FALSE]
  mean_z <- mean_cindex[rownames(z)]
  pal <- .automlr_metric_palette(100)
  limits <- .automlr_metric_limits(z, default = c(0.4, 1.0),
                                   lower_bound = 0, upper_bound = 1,
                                   min_span = 0.08)
  idx <- matrix(.automlr_color_index(z, limits, length(pal)),
                nrow = nrow(z), ncol = ncol(z), dimnames = dimnames(z))

  graphics::par(mar = c(7, .automlr_left_margin(rownames(z), base = 8.5), 4.1, 1))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, ncol(z) + 0.5), ylim = c(0.5, nrow(z) + 0.5),
                        xaxs = "i", yaxs = "i")
  for (r in seq_len(nrow(z))) {
    for (c in seq_len(ncol(z))) {
      col <- if (is.na(z[r, c])) "#F1F1F1" else pal[idx[r, c]]
      text_col <- if (is.finite(z[r, c]) && z[r, c] >= mean(limits)) "white" else "#222222"
      graphics::rect(c - 0.5, r - 0.5, c + 0.5, r + 0.5,
                     col = col, border = "white")
      if (is.finite(z[r, c])) {
        graphics::text(c, r, .fmt_num(z[r, c]), cex = 0.54, col = text_col)
      } else {
        graphics::text(c, r, "NA", cex = 0.45, col = "#8A8A8A")
      }
    }
  }
  graphics::axis(1, at = seq_len(ncol(z)), labels = colnames(z), las = 2,
                 cex.axis = .automlr_label_cex(colnames(z), base = 0.72))
  graphics::axis(2, at = seq_len(nrow(z)), labels = rownames(z), las = 2,
                 cex.axis = .automlr_label_cex(rownames(z), base = 0.66))
  graphics::title("Benchmark\nmatrix", xlab = "", ylab = "",
                  cex.main = 0.84)
  graphics::mtext("Overall / cohort", side = 1, line = 5.5, cex = 0.78)
  graphics::box()

  right_left <- .automlr_left_margin(rownames(z), base = 4.6,
                                     per_char = 0.10, max_margin = 12)
  graphics::par(mar = c(6, right_left, 4.1, 5.2))
  graphics::plot.new()
  bar_xlim <- .automlr_metric_limits(mean_z, default = c(0.4, 1.0),
                                     lower_bound = 0, upper_bound = 1,
                                     min_span = 0.08, include = 0.5)
  bar_xlim[2L] <- min(1, bar_xlim[2L] + 0.10 * diff(bar_xlim))
  graphics::plot.window(xlim = bar_xlim, ylim = c(0.5, nrow(z) + 0.5),
                        xaxs = "i", yaxs = "i")
  y <- seq_len(nrow(z))
  graphics::rect(bar_xlim[1L], y - 0.34, pmax(bar_xlim[1L], mean_z), y + 0.34,
                 col = "#6F9A8D", border = NA)
  graphics::text(pmin(bar_xlim[2L], pmax(bar_xlim[1L], mean_z + 0.02 * diff(bar_xlim))), y,
                 labels = .fmt_num(mean_z), adj = 0, cex = 0.58,
                 xpd = NA)
  graphics::axis(1, at = pretty(bar_xlim, n = 4), las = 2, cex.axis = 0.68)
  graphics::axis(2, at = y,
                 labels = .automlr_label_wrap(rownames(z), width = 18L),
                 las = 2, tick = FALSE,
                 cex.axis = .automlr_label_cex(rownames(z), base = 0.54,
                                               min_cex = 0.34))
  ref <- c(0.5, 0.6)
  ref <- ref[ref >= bar_xlim[1L] & ref <= bar_xlim[2L]]
  if (length(ref)) graphics::abline(v = ref, col = "#BDBDBD", lty = c(2, 3)[seq_along(ref)])
  graphics::title("Mean C-index", xlab = "Mean", ylab = "",
                  cex.main = 0.88)
  graphics::box()
  TRUE
}

.risk_scores_table <- function(object) {
  y <- object$training$y
  risk <- object$training$risk
  if (is.null(y) || is.null(risk)) return(data.frame())
  groups <- object$training$stability_groups
  sample_id <- object$training$sample_id
  if (is.null(sample_id) || length(sample_id) != length(risk)) {
    sample_id <- seq_along(risk)
  }
  cutoff <- stats::median(risk, na.rm = TRUE)
  risk_group <- ifelse(risk > cutoff, "High", "Low")
  data.frame(
    sample_id = sample_id,
    cohort = groups %||% NA_character_,
    time = as.numeric(y[, "time"]),
    status = as.integer(y[, "status"]),
    risk_score = as.numeric(risk),
    risk_group = factor(risk_group, levels = c("Low", "High")),
    cutoff = cutoff,
    stringsAsFactors = FALSE
  )
}

.morandi_palette <- function(n) {
  base <- c("#8FB6B2", "#D8A39D", "#B9A7C9", "#D7BF8E", "#8FA6C8",
            "#A9BD8F", "#C08C75", "#8D9E91", "#C7B7A3", "#7E9AA8")
  if (n <= length(base)) return(base[seq_len(n)])
  grDevices::colorRampPalette(base)(n)
}

.scale01 <- function(x) {
  x <- as.numeric(x)
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) {
    return(rep(0.5, length(x)))
  }
  pmax(0, pmin(1, (x - rng[1L]) / diff(rng)))
}

.beeswarm_offsets <- function(x, width = 0.34, bins = 45L) {
  x <- as.numeric(x)
  out <- rep(0, length(x))
  ok <- is.finite(x)
  if (sum(ok) <= 1L) return(out)
  breaks <- pretty(range(x[ok]), n = bins)
  if (length(breaks) < 3L) return(out)
  groups <- split(which(ok), cut(x[ok], breaks = breaks, include.lowest = TRUE,
                                 labels = FALSE))
  for (idx in groups) {
    idx <- idx[order(x[idx])]
    n <- length(idx)
    if (n <= 1L) next
    offsets <- rep(0, n)
    seq_id <- seq_len(n) - 1L
    offsets[seq_id > 0L] <- ceiling(seq_id[seq_id > 0L] / 2L) *
      ifelse(seq_id[seq_id > 0L] %% 2L == 1L, 1, -1)
    scale <- max(abs(offsets), 1)
    out[idx] <- width * offsets / scale
  }
  out
}

.draw_vertical_colorbar <- function(pal, x0, x1, y0, y1, label,
                                    low = "Low", high = "High") {
  yy <- seq(y0, y1, length.out = length(pal) + 1L)
  for (i in seq_along(pal)) {
    graphics::rect(x0, yy[i], x1, yy[i + 1L], col = pal[i], border = NA,
                   xpd = TRUE)
  }
  graphics::rect(x0, y0, x1, y1, border = "#666666", col = NA, xpd = TRUE)
  graphics::text((x0 + x1) / 2, y0 - 0.04 * (y1 - y0), low,
                 cex = 0.62, xpd = TRUE)
  graphics::text((x0 + x1) / 2, y1 + 0.04 * (y1 - y0), high,
                 cex = 0.62, xpd = TRUE)
  graphics::text(x1 + 0.02 * (x1 - x0), (y0 + y1) / 2, label,
                 srt = 90, adj = c(0.5, 0), cex = 0.64, xpd = TRUE)
}

.infer_time_unit <- function(object, risk_tab = NULL) {
  supplied <- object$params$time_unit %||% "auto"
  supplied <- as.character(supplied)[1L]
  if (supplied %in% c("days", "months", "years")) return(supplied)
  if (is.null(risk_tab)) risk_tab <- .risk_scores_table(object)
  follow_up <- if (!is.null(risk_tab) && nrow(risk_tab) > 0L) {
    risk_tab$time
  } else {
    numeric(0)
  }
  eval_times <- object$params$eval_times %||% numeric(0)
  scale_max <- suppressWarnings(max(c(follow_up, eval_times), na.rm = TRUE))
  eval_max <- suppressWarnings(max(eval_times, na.rm = TRUE))
  if (!is.finite(scale_max)) return("days")
  if (scale_max <= 20 && (!is.finite(eval_max) || eval_max <= 10)) return("years")
  if (scale_max <= 240 && (!is.finite(eval_max) || eval_max <= 120)) return("months")
  "days"
}

.time_unit_axis_label <- function(unit) {
  switch(unit,
         days = "days",
         months = "months",
         years = "years",
         "time units")
}

.time_label <- function(time, unit = "days") {
  time <- as.numeric(time)
  if (!is.finite(time)) return("time")
  value <- if (abs(time - round(time)) < 0.02) {
    formatC(time, digits = 0L, format = "f")
  } else {
    .fmt_num(time, 1L)
  }
  noun <- switch(unit,
                 days = if (abs(time - 1) < 0.02) "day" else "days",
                 months = if (abs(time - 1) < 0.02) "month" else "months",
                 years = if (abs(time - 1) < 0.02) "year" else "years",
                 "time units")
  paste(value, noun)
}

.training_matrix <- function(object) {
  X <- object$training$X
  if (is.null(X)) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  X <- as.matrix(X)
  if (is.null(colnames(X))) colnames(X) <- object$feature_names %||% paste0("X", seq_len(ncol(X)))
  X
}

.eval_times_for_report <- function(object, risk_tab = NULL) {
  times <- object$params$eval_times %||% numeric(0)
  times <- as.numeric(times[is.finite(times) & times > 0])
  if (length(times) == 0L && !is.null(risk_tab) && nrow(risk_tab) > 0L) {
    event_times <- risk_tab$time[risk_tab$status == 1L & is.finite(risk_tab$time)]
    if (length(event_times) > 0L) {
      times <- as.numeric(stats::quantile(event_times, probs = c(0.33, 0.66),
                                          na.rm = TRUE, names = FALSE))
    }
  }
  sort(unique(times))
}

.fit_risk_cox <- function(risk_tab) {
  if (is.null(risk_tab) || nrow(risk_tab) < 5L) return(NULL)
  ok <- is.finite(risk_tab$time) & !is.na(risk_tab$status) &
    is.finite(risk_tab$risk_score)
  if (sum(ok) < 5L || sum(risk_tab$status[ok] == 1L) < 1L) return(NULL)
  tryCatch(
    survival::coxph(survival::Surv(time, status) ~ risk_score,
                    data = risk_tab[ok, , drop = FALSE]),
    error = function(e) NULL
  )
}

.risk_survival_probabilities <- function(risk_tab, times, new_risk = NULL) {
  times <- as.numeric(times[is.finite(times) & times > 0])
  if (length(times) == 0L || is.null(risk_tab) || nrow(risk_tab) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  }
  fit <- .fit_risk_cox(risk_tab)
  if (is.null(fit)) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  beta <- as.numeric(stats::coef(fit)[1L])
  if (!is.finite(beta)) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  bh <- tryCatch(survival::basehaz(fit, centered = FALSE),
                 error = function(e) data.frame())
  if (nrow(bh) == 0L || !all(c("time", "hazard") %in% names(bh))) {
    return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  }
  haz <- vapply(times, function(tt) {
    idx <- which(bh$time <= tt)
    if (length(idx) == 0L) return(0)
    as.numeric(bh$hazard[max(idx)])
  }, numeric(1))
  new_risk <- as.numeric(new_risk %||% risk_tab$risk_score)
  surv <- exp(-outer(exp(beta * new_risk), haz, "*"))
  dimnames(surv) <- list(NULL, as.character(times))
  surv
}

.risk_prediction_horizon_table <- function(object) {
  risk_tab <- .risk_scores_table(object)
  times <- .eval_times_for_report(object, risk_tab)
  surv <- .risk_survival_probabilities(risk_tab, times)
  if (nrow(risk_tab) == 0L || ncol(surv) == 0L) return(data.frame())
  rows <- lapply(seq_along(times), function(i) {
    data.frame(
      sample_id = risk_tab$sample_id,
      cohort = risk_tab$cohort,
      time = risk_tab$time,
      status = risk_tab$status,
      risk_score = risk_tab$risk_score,
      horizon = times[i],
      predicted_survival = as.numeric(surv[, i]),
      predicted_event_probability = 1 - as.numeric(surv[, i]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.observed_event_probability <- function(dat, horizon) {
  if (nrow(dat) == 0L || sum(dat$status == 1L, na.rm = TRUE) == 0L) {
    return(NA_real_)
  }
  fit <- tryCatch(survival::survfit(survival::Surv(time, status) ~ 1, data = dat),
                  error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  sm <- tryCatch(summary(fit, times = horizon, extend = TRUE),
                 error = function(e) NULL)
  if (is.null(sm) || length(sm$surv) == 0L || !is.finite(sm$surv[1L])) {
    return(NA_real_)
  }
  1 - as.numeric(sm$surv[1L])
}

.prediction_bins <- function(pred, n_bins = 5L) {
  n_bins <- max(2L, as.integer(n_bins))
  pred <- as.numeric(pred)
  qs <- unique(as.numeric(stats::quantile(
    pred, probs = seq(0, 1, length.out = n_bins + 1L),
    na.rm = TRUE, names = FALSE
  )))
  if (length(qs) < 3L) {
    return(rep(1L, length(pred)))
  }
  as.integer(cut(pred, breaks = qs, include.lowest = TRUE, labels = FALSE))
}

.calibration_curve_table <- function(object, n_bins = 5L) {
  pred_tab <- .risk_prediction_horizon_table(object)
  if (nrow(pred_tab) == 0L) return(data.frame())
  rows <- lapply(split(pred_tab, pred_tab$horizon), function(dat) {
    horizon <- unique(dat$horizon)[1L]
    usable <- !(dat$status == 0L & dat$time < horizon) &
      is.finite(dat$predicted_event_probability)
    dat <- dat[usable, , drop = FALSE]
    if (nrow(dat) < 8L) return(NULL)
    bins <- .prediction_bins(dat$predicted_event_probability,
                             n_bins = min(n_bins, max(2L, floor(nrow(dat) / 5L))))
    out <- lapply(sort(unique(bins)), function(bin) {
      sub <- dat[bins == bin, , drop = FALSE]
      data.frame(
        horizon = horizon,
        bin = bin,
        n = nrow(sub),
        predicted_event_probability = mean(sub$predicted_event_probability,
                                           na.rm = TRUE),
        observed_event_probability = .observed_event_probability(sub, horizon),
        mean_risk_score = mean(sub$risk_score, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, out)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) data.frame() else out
}

.dca_curve_table <- function(object, thresholds = seq(0.05, 0.80, by = 0.05)) {
  pred_tab <- .risk_prediction_horizon_table(object)
  if (nrow(pred_tab) == 0L) return(data.frame())
  thresholds <- thresholds[is.finite(thresholds) & thresholds > 0 & thresholds < 1]
  rows <- lapply(split(pred_tab, pred_tab$horizon), function(dat) {
    horizon <- unique(dat$horizon)[1L]
    usable <- !(dat$status == 0L & dat$time < horizon) &
      is.finite(dat$predicted_event_probability)
    dat <- dat[usable, , drop = FALSE]
    if (nrow(dat) < 8L) return(NULL)
    event <- dat$status == 1L & dat$time <= horizon
    n <- length(event)
    prevalence <- mean(event)
    do.call(rbind, lapply(thresholds, function(thr) {
      high <- dat$predicted_event_probability >= thr
      tp <- sum(high & event)
      fp <- sum(high & !event)
      weight <- thr / (1 - thr)
      data.frame(
        horizon = horizon,
        threshold = thr,
        net_benefit_model = (tp / n) - (fp / n) * weight,
        net_benefit_treat_all = prevalence - (1 - prevalence) * weight,
        net_benefit_treat_none = 0,
        n = n,
        event_rate = prevalence,
        stringsAsFactors = FALSE
      )
    }))
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) data.frame() else out
}

.model_cindex_forest_table <- function(object, top_n = 12L, bootstrap = 100L) {
  y <- object$training$y
  tab <- object$evaluation$summary
  results <- object$evaluation$results
  if (is.null(y) || is.null(tab) || nrow(tab) == 0L || is.null(results)) {
    return(data.frame())
  }
  tab <- tab[is.finite(tab$cindex), , drop = FALSE]
  if (nrow(tab) == 0L) return(data.frame())
  tab <- utils::head(tab[order(-tab$cindex, tab$candidate_key), , drop = FALSE], top_n)
  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  seed <- object$params$seed %||% 1L
  rows <- lapply(seq_len(nrow(tab)), function(i) {
    key <- tab$candidate_key[i]
    risk <- as.numeric(results[[key]]$risk %||% rep(NA_real_, length(time_vec)))
    ok <- is.finite(time_vec) & !is.na(status_vec) & is.finite(risk)
    cidx <- cindex_harrell(time_vec[ok], status_vec[ok], risk[ok])
    boot_vals <- rep(NA_real_, max(0L, as.integer(bootstrap)))
    if (sum(ok) >= 8L && length(boot_vals) > 0L) {
      set.seed(derive_seed(seed, key, "model_cindex_forest"))
      ok_idx <- which(ok)
      boot_vals <- vapply(seq_along(boot_vals), function(j) {
        idx <- sample(ok_idx, length(ok_idx), replace = TRUE)
        cindex_harrell(time_vec[idx], status_vec[idx], risk[idx])
      }, numeric(1))
    }
    boot_vals <- boot_vals[is.finite(boot_vals)]
    ci <- if (length(boot_vals) >= 5L) {
      as.numeric(stats::quantile(boot_vals, probs = c(0.025, 0.975),
                                 na.rm = TRUE, names = FALSE))
    } else {
      c(NA_real_, NA_real_)
    }
    data.frame(
      candidate_key = key,
      algo_key = tab$algo_key[i] %||% NA_character_,
      hparam_label = tab$hparam_label[i] %||% NA_character_,
      cindex = cidx,
      ci_low = ci[1L],
      ci_high = ci[2L],
      n_bootstrap = length(boot_vals),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.feature_screen_candidates <- function(X, risk, max_features = 60L) {
  if (ncol(X) == 0L) return(integer(0))
  max_features <- min(ncol(X), max(1L, as.integer(max_features)))
  cors <- vapply(seq_len(ncol(X)), function(j) {
    x <- as.numeric(X[, j])
    suppressWarnings(abs(stats::cor(x, risk, method = "spearman",
                                    use = "pairwise.complete.obs")))
  }, numeric(1))
  cors[!is.finite(cors)] <- 0
  utils::head(order(cors, decreasing = TRUE), max_features)
}

.feature_importance_table <- function(object, top_n = 20L, max_features = 60L) {
  X <- .training_matrix(object)
  y <- object$training$y
  base_risk <- as.numeric(object$training$risk)
  if (nrow(X) == 0L || ncol(X) == 0L || is.null(y) || length(base_risk) != nrow(X)) {
    return(data.frame())
  }
  feature_idx <- .feature_screen_candidates(X, base_risk,
                                            max_features = max(max_features, top_n))
  if (length(feature_idx) == 0L) return(data.frame())
  time_vec <- as.numeric(y[, "time"])
  status_vec <- as.integer(y[, "status"])
  base_cindex <- cindex_harrell(time_vec, status_vec, base_risk)
  seed <- object$params$seed %||% 1L
  rows <- lapply(seq_along(feature_idx), function(rank_i) {
    j <- feature_idx[rank_i]
    set.seed(derive_seed(seed, colnames(X)[j], "feature_permutation_importance"))
    Xp <- X
    Xp[, j] <- sample(Xp[, j], nrow(Xp), replace = FALSE)
    perm_risk <- tryCatch(as.numeric(stats::predict(object, Xp)),
                          error = function(e) rep(NA_real_, nrow(Xp)))
    perm_cindex <- cindex_harrell(time_vec, status_vec, perm_risk)
    X0 <- X
    baseline <- stats::median(X0[, j], na.rm = TRUE)
    if (!is.finite(baseline)) baseline <- 0
    X0[, j] <- baseline
    ablated_risk <- tryCatch(as.numeric(stats::predict(object, X0)),
                             error = function(e) rep(NA_real_, nrow(X0)))
    shap_approx <- base_risk - ablated_risk
    data.frame(
      feature = colnames(X)[j],
      screen_rank = rank_i,
      apparent_cindex = base_cindex,
      permuted_cindex = perm_cindex,
      cindex_drop = if (is.finite(base_cindex) && is.finite(perm_cindex)) {
        base_cindex - perm_cindex
      } else {
        NA_real_
      },
      mean_abs_risk_change = mean(abs(base_risk - perm_risk), na.rm = TRUE),
      mean_abs_shap = mean(abs(shap_approx), na.rm = TRUE),
      mean_shap = mean(shap_approx, na.rm = TRUE),
      pct_positive_shap = mean(shap_approx > 0, na.rm = TRUE),
      baseline_value = baseline,
      total_feature_n = ncol(X),
      screened_feature_n = length(feature_idx),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(-out$mean_abs_shap, -out$cindex_drop,
                   -out$mean_abs_risk_change, out$feature, na.last = TRUE), ,
             drop = FALSE]
  rownames(out) <- NULL
  utils::head(out, top_n)
}

.feature_contributions_table <- function(object, top_n_features = 10L,
                                         max_samples = 200L) {
  X <- .training_matrix(object)
  base_risk <- as.numeric(object$training$risk)
  if (nrow(X) == 0L || ncol(X) == 0L || length(base_risk) != nrow(X)) {
    return(data.frame())
  }
  imp <- .feature_importance_table(object, top_n = top_n_features,
                                   max_features = max(60L, top_n_features * 3L))
  if (nrow(imp) == 0L) return(data.frame())
  sample_id <- object$training$sample_id
  if (is.null(sample_id) || length(sample_id) != nrow(X)) {
    sample_id <- as.character(seq_len(nrow(X)))
  }
  idx <- seq_len(nrow(X))
  if (length(idx) > max_samples) {
    idx <- unique(round(seq(1, nrow(X), length.out = max_samples)))
  }
  rows <- lapply(seq_len(nrow(imp)), function(i) {
    feature <- imp$feature[i]
    if (!feature %in% colnames(X)) return(NULL)
    X0 <- X
    baseline <- stats::median(X0[, feature], na.rm = TRUE)
    if (!is.finite(baseline)) baseline <- 0
    X0[, feature] <- baseline
    ablated_risk <- tryCatch(as.numeric(stats::predict(object, X0)),
                             error = function(e) rep(NA_real_, nrow(X0)))
    contrib <- base_risk[idx] - ablated_risk[idx]
    data.frame(
      sample_id = sample_id[idx],
      feature = feature,
      feature_rank = i,
      feature_value = as.numeric(X[idx, feature]),
      feature_value_scaled = .scale01(as.numeric(X[idx, feature])),
      baseline_value = baseline,
      risk_score = base_risk[idx],
      shap_approx = contrib,
      abs_shap_approx = abs(contrib),
      approximation = "median_ablation",
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) data.frame() else out
}

.risk_nomogram_table <- function(object, grid_n = 101L) {
  risk_tab <- .risk_scores_table(object)
  times <- .eval_times_for_report(object, risk_tab)
  if (nrow(risk_tab) == 0L || length(times) == 0L) return(data.frame())
  rng <- stats::quantile(risk_tab$risk_score, probs = c(0.02, 0.98),
                         na.rm = TRUE, names = FALSE)
  if (!all(is.finite(rng)) || diff(rng) == 0) {
    rng <- range(risk_tab$risk_score, na.rm = TRUE)
  }
  if (!all(is.finite(rng)) || diff(rng) == 0) return(data.frame())
  risk_grid <- seq(rng[1L], rng[2L], length.out = max(10L, as.integer(grid_n)))
  surv <- .risk_survival_probabilities(risk_tab, times, new_risk = risk_grid)
  if (ncol(surv) == 0L) return(data.frame())
  points <- 100 * (risk_grid - min(risk_grid)) / diff(range(risk_grid))
  rows <- lapply(seq_along(times), function(i) {
    data.frame(
      risk_score = risk_grid,
      points = points,
      horizon = times[i],
      predicted_survival = as.numeric(surv[, i]),
      predicted_event_probability = 1 - as.numeric(surv[, i]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.nomogram_probability_ticks <- function(prob, points, n = 6L) {
  ok <- is.finite(prob) & is.finite(points)
  if (sum(ok) < 3L) return(data.frame())
  prob <- prob[ok]
  points <- points[ok]
  ord <- order(prob, points)
  prob <- prob[ord]
  points <- points[ord]
  keep <- !duplicated(round(prob, 6))
  prob <- prob[keep]
  points <- points[keep]
  rng <- range(prob, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) <= 0) return(data.frame())
  ticks <- pretty(rng, n = n)
  ticks <- ticks[ticks >= rng[1L] & ticks <= rng[2L]]
  ticks <- ticks[ticks >= 0 & ticks <= 1]
  if (length(ticks) == 0L) return(data.frame())
  data.frame(
    probability = ticks,
    points = as.numeric(stats::approx(prob, points, xout = ticks, rule = 2)$y),
    stringsAsFactors = FALSE
  )
}

.risk_to_points <- function(risk, risk_range) {
  100 * (as.numeric(risk) - risk_range[1L]) / diff(risk_range)
}

.plot_pub_feature_importance <- function(object, file, format, top_n, dpi) {
  tab <- .feature_importance_table(object, top_n = top_n)
  if (nrow(tab) == 0L) return(FALSE)
  tab <- tab[order(tab$mean_abs_shap, tab$feature, na.last = TRUE), , drop = FALSE]
  vals <- tab$mean_abs_shap
  if (!any(is.finite(vals) & vals > 0)) vals <- tab$mean_abs_risk_change
  bar_cols <- ifelse(tab$mean_shap >= 0, "#C7897D", "#7F9DB9")
  left_mar <- .automlr_left_margin(tab$feature, base = 7.8)
  .open_pub_device(file, format, width = max(7.8, 3.6 + 0.24 * left_mar),
                   height = max(4.6, 0.32 * nrow(tab) + 1.6),
                   dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.8, left_mar, 2.4, 1.2))
  xlim <- .automlr_metric_limits(vals, default = range(c(0, vals), na.rm = TRUE),
                                 lower_bound = 0,
                                 min_span = max(0.05, 0.05 * max(vals, na.rm = TRUE)),
                                 include = 0)
  xlim[2L] <- xlim[2L] + 0.16 * diff(xlim)
  bp <- graphics::barplot(vals, names.arg = tab$feature, horiz = TRUE, las = 1,
                          col = bar_cols, border = NA,
                          xlim = xlim,
                          xlab = "Mean |SHAP-style contribution|",
                          main = "Top features by contribution magnitude",
                          cex.names = .automlr_label_cex(tab$feature,
                                                          base = 0.68))
  graphics::grid(nx = NA, ny = NULL, col = "#ECE7E1")
  graphics::text(vals + 0.02 * diff(xlim), bp, labels = .fmt_num(vals),
                 adj = 0, cex = 0.62, col = "#333333", xpd = NA)
  graphics::legend("bottomright",
                   legend = c("Mean contribution increases risk",
                              "Mean contribution decreases risk"),
                   fill = c("#C7897D", "#7F9DB9"), border = NA,
                   bty = "n", cex = 0.68)
  TRUE
}

.plot_pub_shap_summary <- function(object, file, format, top_n, dpi) {
  tab <- .feature_contributions_table(object, top_n_features = min(12L, top_n))
  if (nrow(tab) == 0L) return(FALSE)
  imp <- stats::aggregate(abs_shap_approx ~ feature + feature_rank, data = tab,
                          FUN = mean, na.rm = TRUE)
  imp <- imp[order(-imp$abs_shap_approx, imp$feature), , drop = FALSE]
  features <- rev(imp$feature)
  left_mar <- .automlr_left_margin(features, base = 7.6)
  point_cex <- .automlr_point_cex(nrow(tab), base = 0.55,
                                  min_cex = 0.24, max_cex = 0.60,
                                  ref_n = 260L)
  .open_pub_device(file, format, width = max(7.8, 3.8 + 0.23 * left_mar),
                   height = max(4.9, 0.36 * length(features) + 1.8), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.8, left_mar, 2.4, 2.4))
  lim <- max(abs(stats::quantile(tab$shap_approx, probs = c(0.01, 0.99),
                                 na.rm = TRUE, names = FALSE)))
  if (!is.finite(lim) || lim == 0) lim <- max(abs(tab$shap_approx), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  xlim <- c(-lim, lim)
  graphics::plot(NA_real_, NA_real_, xlim = xlim, ylim = c(0.5, length(features) + 0.5),
                 xlab = "SHAP-style value (impact on predicted risk)",
                 ylab = "", yaxt = "n", main = "SHAP-style summary")
  graphics::axis(2, at = seq_along(features), labels = features, las = 1,
                 cex.axis = .automlr_label_cex(features, base = 0.72))
  graphics::abline(v = 0, col = "#9E9E9E", lty = 2)
  pal <- grDevices::colorRampPalette(c("#6F93B8", "#F4EEE8", "#B66A63"))(100)
  for (i in seq_along(features)) {
    sub <- tab[tab$feature == features[i], , drop = FALSE]
    score <- sub$feature_value_scaled
    cols <- pal[pmax(1L, pmin(100L, floor(score * 99) + 1L))]
    y <- rep(i, nrow(sub)) + .beeswarm_offsets(sub$shap_approx, width = 0.30)
    graphics::points(sub$shap_approx, y, pch = 19, cex = point_cex,
                     col = grDevices::adjustcolor(cols, alpha.f = 0.75))
  }
  graphics::grid(nx = NULL, ny = NA, col = "#ECE7E1")
  usr <- graphics::par("usr")
  .draw_vertical_colorbar(pal, usr[2] + 0.035 * diff(usr[1:2]),
                          usr[2] + 0.055 * diff(usr[1:2]),
                          usr[3] + 0.12 * diff(usr[3:4]),
                          usr[4] - 0.12 * diff(usr[3:4]),
                          label = "Feature value")
  TRUE
}

.plot_pub_shap_dependence <- function(object, file, format, top_n, dpi) {
  tab <- .feature_contributions_table(object, top_n_features = min(6L, top_n))
  if (nrow(tab) == 0L) return(FALSE)
  imp <- stats::aggregate(abs_shap_approx ~ feature + feature_rank, data = tab,
                          FUN = mean, na.rm = TRUE)
  imp <- imp[order(-imp$abs_shap_approx, imp$feature), , drop = FALSE]
  feature <- imp$feature[1L]
  top <- tab[tab$feature == feature, , drop = FALSE]
  sample_id <- object$training$sample_id
  X <- .training_matrix(object)
  row_idx <- match(top$sample_id, sample_id)
  interaction_feature <- NULL
  interaction_value <- NULL
  if (nrow(X) > 0L && all(!is.na(row_idx))) {
    candidates <- setdiff(colnames(X), feature)
    cors <- vapply(candidates, function(candidate) {
      suppressWarnings(abs(stats::cor(as.numeric(X[row_idx, candidate]),
                                      top$shap_approx,
                                      method = "spearman",
                                      use = "pairwise.complete.obs")))
    }, numeric(1))
    cors[!is.finite(cors)] <- 0
    if (length(cors) > 0L && max(cors) > 0) {
      interaction_feature <- names(cors)[which.max(cors)]
      interaction_value <- as.numeric(X[row_idx, interaction_feature])
    }
  }
  if (is.null(interaction_value)) {
    interaction_feature <- feature
    interaction_value <- top$feature_value
  }
  ok <- is.finite(top$feature_value) & is.finite(top$shap_approx)
  if (sum(ok) < 3L) return(FALSE)
  color_score <- .scale01(interaction_value)
  pal <- grDevices::colorRampPalette(c("#6F93B8", "#F4EEE8", "#B66A63"))(100)
  cols <- pal[pmax(1L, pmin(100L, floor(color_score * 99) + 1L))]
  .open_pub_device(file, format, width = 6.4, height = 5.1, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.8, 4.8, 2.4, 2.3))
  x <- top$feature_value[ok]
  y <- top$shap_approx[ok]
  xlim <- as.numeric(stats::quantile(x, probs = c(0.01, 0.99),
                                     na.rm = TRUE, names = FALSE))
  if (!all(is.finite(xlim)) || diff(xlim) == 0) xlim <- range(x, na.rm = TRUE)
  if (!all(is.finite(xlim)) || diff(xlim) == 0) xlim <- xlim + c(-0.5, 0.5)
  ylim <- range(y, na.rm = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- ylim + c(-1, 1)
  graphics::plot(NA_real_, NA_real_, xlim = xlim, ylim = ylim,
                 xlab = feature,
                 ylab = "SHAP-style value (impact on predicted risk)",
                 main = "SHAP-style dependence")
  hist_obj <- graphics::hist(x, plot = FALSE, breaks = "FD")
  usr <- graphics::par("usr")
  hmax <- max(hist_obj$counts, na.rm = TRUE)
  if (is.finite(hmax) && hmax > 0) {
    hheight <- 0.14 * diff(usr[3:4])
    graphics::rect(hist_obj$breaks[-length(hist_obj$breaks)], usr[3],
                   hist_obj$breaks[-1L],
                   usr[3] + hheight * hist_obj$counts / hmax,
                   col = grDevices::adjustcolor("#C7B7A3", alpha.f = 0.40),
                   border = NA)
  }
  graphics::points(x, y, pch = 19,
                   cex = .automlr_point_cex(length(x), base = 0.78),
                   col = grDevices::adjustcolor(cols[ok], alpha.f = 0.78))
  graphics::abline(h = 0, col = "#9E9E9E", lty = 2)
  sm <- tryCatch(stats::lowess(x, y),
                 error = function(e) NULL)
  if (!is.null(sm)) graphics::lines(sm, col = "#7E9AA8", lwd = 2.2)
  graphics::grid(col = "#ECE7E1")
  usr <- graphics::par("usr")
  .draw_vertical_colorbar(pal, usr[2] + 0.035 * diff(usr[1:2]),
                          usr[2] + 0.055 * diff(usr[1:2]),
                          usr[3] + 0.18 * diff(usr[3:4]),
                          usr[4] - 0.14 * diff(usr[3:4]),
                          label = interaction_feature)
  TRUE
}

.plot_pub_risk_nomogram <- function(object, file, format, dpi) {
  tab <- .risk_nomogram_table(object)
  if (nrow(tab) == 0L) return(FALSE)
  risk_grid <- unique(tab$risk_score)
  risk_range <- range(risk_grid, na.rm = TRUE)
  horizons <- unique(tab$horizon)
  risk_tab <- .risk_scores_table(object)
  time_unit <- .infer_time_unit(object, risk_tab)
  rows_n <- 3L + length(horizons)
  row_step <- if (rows_n > 8L) 0.78 else 0.68
  .open_pub_device(file, format, width = 10.2,
                   height = max(4.8, row_step * rows_n + 1.8),
                   dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(3.2, 7.1, 2.4, 2.2))
  graphics::plot.new()
  graphics::plot.window(xlim = c(-3, 103), ylim = c(0.5, rows_n + 0.8),
                        xaxs = "i", yaxs = "i")
  axis_row <- function(y, label, tick_x, tick_lab, col = "#333333",
                       lwd = 1.35, label_cex = 0.74) {
    graphics::segments(0, y, 100, y, col = "#777777", lwd = lwd)
    graphics::segments(tick_x, y - 0.07, tick_x, y + 0.07,
                       col = "#777777", lwd = lwd)
    graphics::text(tick_x, y + 0.20, labels = tick_lab, cex = 0.62,
                   col = col)
    graphics::text(0, y, labels = label, adj = c(1.08, 0.5),
                   cex = label_cex, font = 2, xpd = NA)
  }
  point_ticks <- seq(0, 100, by = 20)
  axis_row(rows_n, "Points", point_ticks, as.character(point_ticks),
           col = "#8FA6C8", lwd = 1.6)
  risk_ticks <- pretty(risk_range, n = 6)
  risk_ticks <- risk_ticks[risk_ticks >= risk_range[1L] & risk_ticks <= risk_range[2L]]
  risk_points <- .risk_to_points(risk_ticks, risk_range)
  axis_row(rows_n - 1L, "Ensemble risk score", risk_points,
           .fmt_num(risk_ticks, 2L), col = "#333333")
  dist_y <- rows_n - 2L
  axis_row(dist_y, "Risk score distribution", c(0, 100), c("Low", "High"),
           col = "#666666", label_cex = 0.70)
  risk_points_obs <- .risk_to_points(risk_tab$risk_score, risk_range)
  risk_points_obs <- risk_points_obs[is.finite(risk_points_obs)]
  risk_points_obs <- pmax(0, pmin(100, risk_points_obs))
  if (length(risk_points_obs) > 1L) {
    qs <- as.numeric(stats::quantile(risk_points_obs,
                                     probs = c(0.25, 0.5, 0.75),
                                     na.rm = TRUE, names = FALSE))
    graphics::rect(qs[1L], dist_y - 0.16, qs[3L], dist_y + 0.16,
                   col = grDevices::adjustcolor("#C7B7A3", alpha.f = 0.55),
                   border = "#777777")
    graphics::segments(qs[2L], dist_y - 0.22, qs[2L], dist_y + 0.22,
                       col = "#333333", lwd = 1.6)
    graphics::segments(min(risk_points_obs), dist_y, qs[1L], dist_y,
                       col = "#777777")
    graphics::segments(qs[3L], dist_y, max(risk_points_obs), dist_y,
                       col = "#777777")
    graphics::segments(risk_points_obs, dist_y - 0.34, risk_points_obs,
                       dist_y - 0.27,
                       col = grDevices::adjustcolor("#8D9E91", alpha.f = 0.60))
  }
  cols <- .morandi_palette(length(horizons))
  for (i in seq_along(horizons)) {
    sub <- tab[tab$horizon == horizons[i], , drop = FALSE]
    ticks <- .nomogram_probability_ticks(sub$predicted_event_probability,
                                         sub$points, n = 6L)
    if (nrow(ticks) == 0L) next
    lab <- paste0(.time_label(horizons[i], time_unit), " event risk")
    axis_row(rows_n - 2L - i, lab, ticks$points,
             paste0(.fmt_num(100 * ticks$probability, 0L), "%"),
             col = cols[i])
  }
  graphics::title("Risk-score nomogram")
  graphics::mtext("Final ensemble risk score calibrated by Cox PH; event-risk scales use the analysis time unit.",
                  side = 1, line = 1.8, adj = 0, cex = 0.66, col = "#666666")
  TRUE
}

.plot_pub_calibration_curve <- function(object, file, format, dpi) {
  tab <- .calibration_curve_table(object)
  if (nrow(tab) == 0L) return(FALSE)
  horizons <- unique(tab$horizon)
  cols <- .morandi_palette(length(horizons))
  risk_tab <- .risk_scores_table(object)
  time_unit <- .infer_time_unit(object, risk_tab)
  .open_pub_device(file, format, width = 5.8, height = 5.2, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.5, 4.8, 2.4, 1))
  graphics::plot(NA_real_, NA_real_, xlim = c(0, 1), ylim = c(0, 1),
                 xlab = "Predicted event probability",
                 ylab = "Observed event probability",
                 main = "Calibration curve")
  graphics::abline(0, 1, col = "#9E9E9E", lty = 2)
  graphics::grid(col = "#ECE7E1")
  labs <- character(length(horizons))
  legend_x <- numeric(0)
  legend_y <- numeric(0)
  for (i in seq_along(horizons)) {
    sub <- tab[tab$horizon == horizons[i], , drop = FALSE]
    sub <- sub[order(sub$predicted_event_probability), , drop = FALSE]
    graphics::lines(sub$predicted_event_probability, sub$observed_event_probability,
                    col = cols[i], lwd = 1.8)
    graphics::points(sub$predicted_event_probability, sub$observed_event_probability,
                     col = cols[i], pch = 19)
    legend_x <- c(legend_x, sub$predicted_event_probability)
    legend_y <- c(legend_y, sub$observed_event_probability)
    labs[i] <- .time_label(horizons[i], time_unit)
  }
  graphics::legend(.automlr_legend_position(legend_x, legend_y, "topleft"),
                   legend = labs, col = cols, lwd = 1.8,
                   pch = 19, bty = "n",
                   cex = .automlr_legend_cex(labs, base = 0.72))
  TRUE
}

.plot_pub_dca_curve <- function(object, file, format, dpi) {
  tab <- .dca_curve_table(object)
  if (nrow(tab) == 0L) return(FALSE)
  horizons <- unique(tab$horizon)
  cols <- .morandi_palette(length(horizons))
  risk_tab <- .risk_scores_table(object)
  time_unit <- .infer_time_unit(object, risk_tab)
  ylim <- range(c(tab$net_benefit_model, tab$net_benefit_treat_all, 0),
                na.rm = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- c(-0.05, 0.25)
  .open_pub_device(file, format, width = 7.4, height = 5.4, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(6.4, 4.8, 2.4, 1.2))
  graphics::plot(NA_real_, NA_real_, xlim = range(tab$threshold, na.rm = TRUE),
                 ylim = ylim, xlab = "Threshold probability",
                 ylab = "Net benefit", main = "Decision curve analysis")
  graphics::abline(h = 0, col = "#333333", lwd = 1.2)
  graphics::grid(col = "#ECE7E1")
  labs <- character(length(horizons))
  legend_x <- numeric(0)
  legend_y <- numeric(0)
  for (i in seq_along(horizons)) {
    sub <- tab[tab$horizon == horizons[i], , drop = FALSE]
    sub <- sub[order(sub$threshold), , drop = FALSE]
    graphics::lines(sub$threshold, sub$net_benefit_model,
                    col = cols[i], lwd = 2)
    graphics::lines(sub$threshold, sub$net_benefit_treat_all,
                    col = grDevices::adjustcolor(cols[i], alpha.f = 0.45),
                    lwd = 1.2, lty = 2)
    legend_x <- c(legend_x, sub$threshold)
    legend_y <- c(legend_y, sub$net_benefit_model,
                  sub$net_benefit_treat_all)
    labs[i] <- paste0("Model ", .time_label(horizons[i], time_unit))
  }
  legend_labels <- c(labs, "Treat none", "Treat all")
  graphics::legend("bottom", inset = c(0, -0.36),
                   legend = legend_labels,
                   col = c(cols, "#333333", "#999999"),
                   lwd = c(rep(2, length(cols)), 1.2, 1.2),
                   lty = c(rep(1, length(cols)), 1, 2),
                   bty = "n", xpd = NA, horiz = TRUE,
                   cex = .automlr_legend_cex(legend_labels, base = 0.72))
  TRUE
}

.plot_pub_model_cindex_forest <- function(object, file, format, top_n, dpi) {
  tab <- .model_cindex_forest_table(object, top_n = min(15L, top_n))
  if (nrow(tab) == 0L) return(FALSE)
  tab <- tab[order(tab$cindex, tab$candidate_key, na.last = TRUE), , drop = FALSE]
  y <- seq_len(nrow(tab))
  xlim <- .automlr_metric_limits(c(tab$ci_low, tab$ci_high, tab$cindex),
                                 default = c(0.45, 1.0),
                                 lower_bound = 0, upper_bound = 1,
                                 min_span = 0.05)
  .open_pub_device(file, format, width = 7.0, height = max(4.5, 0.28 * nrow(tab) + 1.5),
                   dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.5, .automlr_left_margin(tab$candidate_key, base = 7.5), 2.4, 1.6))
  graphics::plot(NA_real_, NA_real_, xlim = xlim, ylim = c(0.5, nrow(tab) + 0.5),
                 xlab = "C-index with bootstrap 95% CI",
                 ylab = "", yaxt = "n", main = "Model predictive performance")
  graphics::axis(2, at = y, labels = tab$candidate_key, las = 1,
                 cex.axis = .automlr_label_cex(tab$candidate_key, base = 0.72))
  if (0.5 >= xlim[1L] && 0.5 <= xlim[2L]) graphics::abline(v = 0.5, col = "#9E9E9E", lty = 2)
  graphics::grid(nx = NULL, ny = NA, col = "#ECE7E1")
  cols <- .morandi_palette(nrow(tab))
  for (i in seq_len(nrow(tab))) {
    if (is.finite(tab$ci_low[i]) && is.finite(tab$ci_high[i])) {
      graphics::segments(tab$ci_low[i], y[i], tab$ci_high[i], y[i],
                         col = "#555555", lwd = 1.4)
    }
    graphics::points(tab$cindex[i], y[i], pch = 15, cex = 1.0, col = cols[i])
    graphics::text(min(xlim[2L], tab$cindex[i] + 0.025 * diff(xlim)), y[i],
                   labels = .fmt_num(tab$cindex[i]), adj = 0, cex = 0.62)
  }
  TRUE
}

.km_stats <- function(risk_tab) {
  if (nrow(risk_tab) == 0L || length(unique(risk_tab$risk_group)) < 2L) {
    return(list(p = NA_real_, hr = NA_real_, hr_low = NA_real_, hr_high = NA_real_))
  }
  surv <- survival::Surv(risk_tab$time, risk_tab$status)
  lr <- tryCatch(survival::survdiff(surv ~ risk_group, data = risk_tab),
                 error = function(e) NULL)
  p <- if (!is.null(lr)) stats::pchisq(lr$chisq, df = length(lr$n) - 1L,
                                       lower.tail = FALSE) else NA_real_
  cx <- tryCatch(survival::coxph(surv ~ stats::relevel(risk_group, ref = "Low"),
                                 data = risk_tab),
                 error = function(e) NULL)
  if (is.null(cx)) {
    return(list(p = p, hr = NA_real_, hr_low = NA_real_, hr_high = NA_real_))
  }
  ci <- suppressMessages(stats::confint(cx))
  beta <- stats::coef(cx)[1L]
  list(p = p, hr = exp(beta), hr_low = exp(ci[1L, 1L]), hr_high = exp(ci[1L, 2L]))
}

.time_roc_fit_vectors <- function(time, status, risk, times) {
  if (!requireNamespace("timeROC", quietly = TRUE)) return(NULL)
  if (length(time) == 0L || length(times) == 0L) return(NULL)
  times <- times[times > 0 & times < max(time, na.rm = TRUE)]
  if (length(times) == 0L) return(NULL)
  ok <- is.finite(time) & !is.na(status) & is.finite(risk)
  if (sum(ok) < 3L || sum(status[ok] == 1L) < 1L) return(NULL)
  tr <- tryCatch(
    timeROC::timeROC(T = time[ok], delta = status[ok],
                     marker = risk[ok], cause = 1,
                     times = times, iid = FALSE),
    error = function(e) NULL
  )
  if (is.null(tr) || is.null(tr$AUC)) return(NULL)
  list(fit = tr, times = times)
}

.time_roc_fit <- function(object) {
  risk_tab <- .risk_scores_table(object)
  times <- object$params$eval_times %||% numeric(0)
  if (nrow(risk_tab) == 0L) return(NULL)
  .time_roc_fit_vectors(risk_tab$time, risk_tab$status, risk_tab$risk_score, times)
}

.time_auc_table <- function(object) {
  roc <- .time_roc_fit(object)
  if (is.null(roc)) return(data.frame())
  tr <- roc$fit
  times <- roc$times
  auc <- as.numeric(tr$AUC)
  if (length(auc) != length(times)) {
    auc <- utils::tail(auc, length(times))
  }
  data.frame(time = as.numeric(times),
             auc = auc,
             stringsAsFactors = FALSE)
}

.time_roc_curve_table_from_fit <- function(roc, cohort = "Overall") {
  if (is.null(roc)) return(data.frame())
  tr <- roc$fit
  times <- roc$times
  if (is.null(tr$TP) || is.null(tr$FP)) return(data.frame())
  tp <- as.matrix(tr$TP)
  fp <- as.matrix(tr$FP)
  if (ncol(tp) != length(times) && ncol(tp) >= length(times)) {
    tp <- tp[, utils::tail(seq_len(ncol(tp)), length(times)), drop = FALSE]
  }
  if (ncol(fp) != length(times) && ncol(fp) >= length(times)) {
    fp <- fp[, utils::tail(seq_len(ncol(fp)), length(times)), drop = FALSE]
  }
  if (ncol(tp) != length(times) || ncol(fp) != length(times) ||
      nrow(tp) != nrow(fp)) {
    return(data.frame())
  }
  auc <- as.numeric(tr$AUC)
  if (length(auc) != length(times)) {
    auc <- utils::tail(auc, length(times))
  }

  rows <- lapply(seq_along(times), function(j) {
    fpr <- c(0, as.numeric(fp[, j]), 1)
    sens <- c(0, as.numeric(tp[, j]), 1)
    ok <- is.finite(fpr) & is.finite(sens)
    fpr <- fpr[ok]
    sens <- sens[ok]
    ord <- order(fpr, sens)
    data.frame(
      cohort = cohort,
      time = as.numeric(times[j]),
      auc = auc[j],
      point_index = seq_along(fpr[ord]),
      false_positive_rate = fpr[ord],
      sensitivity = sens[ord],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.time_roc_curve_table <- function(object) {
  .time_roc_curve_table_from_fit(.time_roc_fit(object), cohort = "Overall")
}

.cohort_time_roc_curve_table <- function(object) {
  risk_tab <- .risk_scores_table(object)
  times <- object$params$eval_times %||% numeric(0)
  if (nrow(risk_tab) == 0L || length(times) == 0L) return(data.frame())
  groups <- as.character(risk_tab$cohort)
  groups[is.na(groups) | groups == ""] <- "All"
  panel_names <- .automlr_panel_names(groups)
  rows <- lapply(panel_names, function(cohort) {
    dat <- .automlr_panel_data(risk_tab, groups, cohort)
    .time_roc_curve_table_from_fit(
      .time_roc_fit_vectors(dat$time, dat$status, dat$risk_score, times),
      cohort = cohort
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) data.frame() else out
}

.plot_pub_cohort_time_roc_panel <- function(object, file, format, dpi) {
  roc_tab <- .cohort_time_roc_curve_table(object)
  if (nrow(roc_tab) == 0L) return(FALSE)
  risk_tab <- .risk_scores_table(object)
  time_unit <- .infer_time_unit(object, risk_tab)
  cohorts <- unique(roc_tab$cohort)
  n_col <- min(3L, max(1L, ceiling(sqrt(length(cohorts)))))
  n_row <- ceiling(length(cohorts) / n_col)
  .open_pub_device(file, format, width = max(4.2, 3.8 * n_col),
                   height = max(3.8, 3.6 * n_row), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(n_row, n_col), mar = c(4.1, 4.2, 2.2, 0.8))
  for (cohort in cohorts) {
    sub <- roc_tab[roc_tab$cohort == cohort, , drop = FALSE]
    times <- unique(sub$time)
    cols <- grDevices::colorRampPalette(c("#E45756", "#4C78A8", "#54A24B",
                                          "#B279A2"))(length(times))
    graphics::plot(NA_real_, NA_real_, xlim = c(0, 1), ylim = c(0, 1),
                   xlab = "1 - specificity", ylab = "Sensitivity",
                   main = cohort)
    graphics::abline(0, 1, col = "#BDBDBD", lty = 2)
    graphics::grid(col = "#E6E6E6", lty = 1)
    legend_labels <- character(length(times))
    for (i in seq_along(times)) {
      one <- sub[sub$time == times[i], , drop = FALSE]
      graphics::lines(one$false_positive_rate, one$sensitivity,
                      col = cols[i], lwd = 1.7)
      legend_labels[i] <- sprintf("%s AUC=%s",
                                  .time_label(times[i], time_unit),
                                  .fmt_num(stats::median(one$auc, na.rm = TRUE)))
    }
    graphics::legend(.automlr_legend_position(sub$false_positive_rate,
                                               sub$sensitivity,
                                               "bottomright"),
                     legend = legend_labels, col = cols, lwd = 1.7,
                     bty = "n",
                     cex = .automlr_legend_cex(legend_labels, base = 0.62,
                                               min_cex = 0.42))
  }
  TRUE
}

.cohort_km_stats_table <- function(object) {
  risk_tab <- .risk_scores_table(object)
  if (nrow(risk_tab) == 0L) return(data.frame())
  groups <- as.character(risk_tab$cohort)
  groups[is.na(groups) | groups == ""] <- "All"
  panel_names <- .automlr_panel_names(groups)
  rows <- lapply(panel_names, function(cohort) {
    dat <- .automlr_panel_data(risk_tab, groups, cohort)
    tab <- table(dat$risk_group)
    stats <- .km_stats(dat)
    data.frame(
      cohort = cohort,
      n = nrow(dat),
      events = sum(dat$status == 1L, na.rm = TRUE),
      low_risk_n = as.integer(tab["Low"] %||% 0L),
      high_risk_n = as.integer(tab["High"] %||% 0L),
      logrank_p = stats$p,
      hr_high_vs_low = stats$hr,
      hr_low_95 = stats$hr_low,
      hr_high_95 = stats$hr_high,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.plot_pub_cohort_km_panel <- function(object, file, format, dpi) {
  risk_tab <- .risk_scores_table(object)
  if (nrow(risk_tab) == 0L) return(FALSE)
  time_unit <- .infer_time_unit(object, risk_tab)
  groups <- as.character(risk_tab$cohort)
  groups[is.na(groups) | groups == ""] <- "All"
  panel_names <- .automlr_panel_names(groups)
  panel_data <- lapply(panel_names, function(cohort) {
    dat <- .automlr_panel_data(risk_tab, groups, cohort)
    if (nrow(dat) == 0L || length(unique(dat$risk_group)) < 2L) return(NULL)
    dat
  })
  keep <- !vapply(panel_data, is.null, logical(1))
  panel_data <- panel_data[keep]
  panel_names <- panel_names[keep]
  if (length(panel_data) == 0L) return(FALSE)

  n_panel <- length(panel_data)
  if (n_panel <= 1L) {
    n_col <- 1L
    n_row <- 1L
  } else if (n_panel == 2L) {
    n_col <- 2L
    n_row <- 1L
  } else if (n_panel == 3L) {
    n_col <- 3L
    n_row <- 1L
  } else if (n_panel == 4L) {
    n_col <- 2L
    n_row <- 2L
  } else {
    n_col <- min(3L, max(1L, ceiling(sqrt(n_panel))))
    n_row <- ceiling(n_panel / n_col)
  }
  .open_pub_device(file, format, width = max(4.8, 4.4 * n_col),
                   height = max(4.8, 4.6 * n_row), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(n_row, n_col), mar = c(8.4, 5.4, 3.0, 1.0))
  cols <- c(Low = "#4C78A8", High = "#E45756")
  for (i in seq_along(panel_data)) {
    dat <- panel_data[[i]]
    fit <- tryCatch(
      survival::survfit(survival::Surv(time, status) ~ risk_group, data = dat),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      graphics::plot.new()
      graphics::title(panel_names[i])
      next
    }
    stats <- .km_stats(dat)
    graphics::plot(fit, col = cols, lwd = 1.8, mark.time = TRUE,
                   xlab = "", ylab = "Overall survival",
                   ylim = c(-0.60, 1.08),
                   main = sprintf("%s (n=%d)", panel_names[i], nrow(dat)),
                   conf.int = FALSE, yaxt = "n")
    graphics::axis(2, at = seq(0, 1, by = 0.25), labels = seq(0, 1, by = 0.25))
    graphics::abline(h = 0, col = "#D9D9D9")
    usr <- graphics::par("usr")
    graphics::legend(usr[1] + 0.42 * diff(usr[1:2]), 1.065,
                     legend = c("Low-risk", "High-risk"),
                     col = cols, lwd = 1.8, bty = "n", cex = 0.66,
                     horiz = TRUE, xpd = NA)
    stat_x <- usr[1] + 0.04 * diff(usr[1:2])
    graphics::text(stat_x, 0.15,
                   labels = sprintf("Log-rank p=%s",
                                    .fmt_pval(stats$p, digits = 2, eps = 1e-4)),
                   adj = 0, cex = 0.66)
    graphics::text(stat_x, 0.09,
                   labels = sprintf("HR=%s",
                                    .fmt_hr_ci(stats$hr, stats$hr_low,
                                               stats$hr_high, digits = 2L)),
                   adj = 0, cex = 0.66)
    at <- pretty(c(0, max(dat$time, na.rm = TRUE)), n = 4)
    at <- at[at >= 0 & at <= max(dat$time, na.rm = TRUE)]
    if (length(at) > 0L) {
      y_low <- -0.28
      y_high <- -0.46
      low_n <- vapply(at, function(tt) {
        sum(dat$risk_group == "Low" & dat$time >= tt, na.rm = TRUE)
      }, integer(1))
      high_n <- vapply(at, function(tt) {
        sum(dat$risk_group == "High" & dat$time >= tt, na.rm = TRUE)
      }, integer(1))
      label_x <- usr[1] - 0.16 * diff(usr[1:2])
      graphics::text(label_x, y_low + 0.12, "No. at risk",
                     adj = 0, cex = 0.58, font = 2, xpd = NA)
      graphics::text(label_x, y_low, "Low", adj = 0, cex = 0.58,
                     col = cols["Low"], xpd = NA)
      graphics::text(label_x, y_high, "High", adj = 0, cex = 0.58,
                     col = cols["High"], xpd = NA)
      graphics::text(at, rep(y_low, length(at)), low_n, cex = 0.58,
                     col = cols["Low"])
      graphics::text(at, rep(y_high, length(at)), high_n, cex = 0.58,
                     col = cols["High"])
    }
    graphics::mtext(sprintf("Time (%s)", .time_unit_axis_label(time_unit)),
                    side = 1, line = 6.7, cex = 0.78)
  }
  TRUE
}

.single_model_cohort_cindex_table <- function(object) {
  y <- object$training$y
  tab <- object$evaluation$summary
  results <- object$evaluation$results
  if (is.null(y) || is.null(tab) || nrow(tab) == 0L || is.null(results)) {
    return(data.frame())
  }
  groups <- object$training$stability_groups
  if (is.null(groups) || length(groups) != nrow(y)) {
    groups <- rep("All", nrow(y))
  }
  groups <- as.character(groups)
  groups[is.na(groups) | groups == ""] <- "Missing"
  cohorts <- unique(groups)
  get_val <- function(i, name, default = NA_character_) {
    if (name %in% names(tab)) tab[[name]][i] else default
  }

  rows <- lapply(seq_len(nrow(tab)), function(i) {
    key <- tab$candidate_key[i]
    risk <- results[[key]]$risk
    if (is.null(risk) || length(risk) != nrow(y)) {
      risk <- rep(NA_real_, nrow(y))
    }
    vals <- vapply(cohorts, function(cohort) {
      idx <- which(groups == cohort)
      cindex_harrell(as.numeric(y[idx, "time"]), as.integer(y[idx, "status"]),
                     as.numeric(risk[idx]))
    }, numeric(1))
    data.frame(
      candidate_key = key,
      algo_key = get_val(i, "algo_key"),
      algo_label = get_val(i, "algo_label", get_val(i, "algo_key")),
      hparam_label = get_val(i, "hparam_label"),
      overall_cindex = as.numeric(get_val(i, "cindex", NA_real_)),
      cohort = cohorts,
      cindex = vals,
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  })
  do.call(rbind, rows)
}

.plot_pub_all_model_heatmap <- function(object, file, format, top_n, dpi) {
  tab <- .single_model_cohort_cindex_table(object)
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  models <- unique(tab$candidate_key[order(-tab$overall_cindex, tab$candidate_key,
                                           na.last = TRUE)])
  cohorts <- unique(tab$cohort)
  columns <- .automlr_panel_names(cohorts)
  mat <- matrix(NA_real_, nrow = length(models), ncol = length(columns),
                dimnames = list(models, columns))
  overall <- tab$overall_cindex[match(models, tab$candidate_key)]
  if ("Overall" %in% colnames(mat)) mat[, "Overall"] <- overall
  for (i in seq_len(nrow(tab))) {
    if (tab$cohort[i] %in% colnames(mat)) {
      mat[tab$candidate_key[i], tab$cohort[i]] <- tab$cindex[i]
    }
  }
  mat <- .automlr_drop_empty_metric_rows(mat)
  if (nrow(mat) == 0L) return(FALSE)

  .open_pub_device(file, format, width = max(5.8, 1.0 + 0.78 * ncol(mat)),
                   height = max(5.0, 1.6 + 0.30 * nrow(mat)), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(7, .automlr_left_margin(rownames(mat), base = 7.5), 3, 5))
  z <- mat[nrow(mat):1, , drop = FALSE]
  pal <- .automlr_metric_palette(100)
  limits <- .automlr_metric_limits(z, default = c(0.4, 1.0),
                                   lower_bound = 0, upper_bound = 1,
                                   min_span = 0.08)
  idx <- matrix(.automlr_color_index(z, limits, length(pal)),
                nrow = nrow(z), ncol = ncol(z), dimnames = dimnames(z))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, ncol(z) + 0.5), ylim = c(0.5, nrow(z) + 0.5),
                        xaxs = "i", yaxs = "i")
  for (r in seq_len(nrow(z))) {
    for (c in seq_len(ncol(z))) {
      col <- if (is.na(z[r, c])) "#F1F1F1" else pal[idx[r, c]]
      text_col <- if (is.finite(z[r, c]) && z[r, c] >= mean(limits)) "white" else "#222222"
      graphics::rect(c - 0.5, r - 0.5, c + 0.5, r + 0.5,
                     col = col, border = "white")
      if (is.finite(z[r, c])) {
        graphics::text(c, r, .fmt_num(z[r, c]), cex = 0.58, col = text_col)
      } else {
        graphics::text(c, r, "NA", cex = 0.45, col = "#8A8A8A")
      }
    }
  }
  graphics::axis(1, at = seq_len(ncol(z)), labels = colnames(z), las = 2,
                 cex.axis = .automlr_label_cex(colnames(z), base = 0.72))
  graphics::axis(2, at = seq_len(nrow(z)), labels = rownames(z), las = 2,
                 cex.axis = .automlr_label_cex(rownames(z), base = 0.68))
  graphics::title("All single-model cohort heatmap", xlab = "", ylab = "")
  graphics::mtext("Overall / cohort", side = 1, line = 5.5, cex = 0.78)
  graphics::box()

  legend_x <- ncol(z) + 0.85
  legend_y <- seq(0.7, nrow(z) + 0.3, length.out = length(pal))
  for (i in seq_along(pal)) {
    graphics::rect(legend_x, legend_y[i],
                   legend_x + 0.18, legend_y[i] + diff(legend_y)[1],
                   col = pal[i], border = NA, xpd = TRUE)
  }
  graphics::text(legend_x + 0.28, c(min(legend_y), max(legend_y)),
                 labels = .fmt_num(limits), adj = 0, cex = 0.62, xpd = TRUE)
  graphics::text(legend_x, max(legend_y) + 0.35, labels = "C-index",
                 adj = 0, cex = 0.68, xpd = TRUE)
  TRUE
}

.save_pub_plot <- function(object, type, output_dir, formats, top_n, dpi) {
  stem <- switch(type,
                 all_model_heatmap = "fig1_all_model_cohort_heatmap",
                 combination_benchmark = "fig2_combination_benchmark_matrix",
                 cohort_km_panel = "fig3_multi_cohort_km_panel",
                 cohort_time_roc_panel = "fig4_multi_cohort_time_roc_panel",
                 feature_importance = "fig5_feature_importance_barplot",
                 shap_summary = "fig6_shap_summary_plot",
                 shap_dependence = "fig7_shap_dependence_plot",
                 risk_nomogram = "fig8_risk_score_nomogram",
                 calibration_curve = "fig9_calibration_curve",
                 dca_curve = "fig10_decision_curve_analysis",
                 model_cindex_forest = "fig11_model_cindex_forest")
  if (is.null(stem)) {
    stop(sprintf("Unknown publication plot type: %s", type), call. = FALSE)
  }
  out <- character(0)
  for (fmt in formats) {
    file <- file.path(output_dir, sprintf("%s.%s", stem, fmt))
    ok <- switch(type,
                 all_model_heatmap = .plot_pub_all_model_heatmap(object, file, fmt, top_n, dpi),
                 combination_benchmark = .plot_pub_combination_benchmark_heatmap(object, file, fmt, top_n, dpi),
                 cohort_km_panel = .plot_pub_cohort_km_panel(object, file, fmt, dpi),
                 cohort_time_roc_panel = .plot_pub_cohort_time_roc_panel(object, file, fmt, dpi),
                 feature_importance = .plot_pub_feature_importance(object, file, fmt, top_n, dpi),
                 shap_summary = .plot_pub_shap_summary(object, file, fmt, top_n, dpi),
                 shap_dependence = .plot_pub_shap_dependence(object, file, fmt, top_n, dpi),
                 risk_nomogram = .plot_pub_risk_nomogram(object, file, fmt, dpi),
                 calibration_curve = .plot_pub_calibration_curve(object, file, fmt, dpi),
                 dca_curve = .plot_pub_dca_curve(object, file, fmt, dpi),
                 model_cindex_forest = .plot_pub_model_cindex_forest(object, file, fmt, top_n, dpi))
    if (isTRUE(ok)) out <- c(out, file)
  }
  out
}

.publication_plot_types <- function() {
  c("all_model_heatmap", "combination_benchmark",
    "cohort_km_panel", "cohort_time_roc_panel",
    "feature_importance", "shap_summary", "shap_dependence",
    "risk_nomogram", "calibration_curve", "dca_curve",
    "model_cindex_forest")
}

.known_publication_stems <- function() {
  c(
    "fig1_all_model_cohort_heatmap",
    "fig2_combination_benchmark_matrix",
    "fig3_multi_cohort_km_panel",
    "fig4_multi_cohort_time_roc_panel",
    "fig5_feature_importance_barplot",
    "fig6_shap_summary_plot",
    "fig7_shap_dependence_plot",
    "fig8_risk_score_nomogram",
    "fig9_calibration_curve",
    "fig10_decision_curve_analysis",
    "fig11_model_cindex_forest",
    "fig1_model_performance",
    "fig2_combination_ranking",
    "fig3_cohort_stability_heatmap",
    "fig4_risk_stratification_km",
    "fig5_time_dependent_auc",
    "fig6_time_roc_curves",
    "fig7_all_model_cohort_heatmap",
    "fig8_combination_benchmark_matrix",
    "fig9_multi_cohort_km_panel",
    "fig10_multi_cohort_time_roc_panel"
  )
}

.clean_publication_figures <- function(output_dir, formats) {
  files <- as.vector(outer(.known_publication_stems(), formats, paste, sep = "."))
  unlink(file.path(output_dir, files), force = TRUE)
}

.publication_caption <- function(file) {
  stem <- tools::file_path_sans_ext(basename(file))
  switch(stem,
         fig1_all_model_cohort_heatmap = "All single-model C-index heatmap across overall and cohort-specific evaluations.",
         fig2_combination_benchmark_matrix = "Combination benchmark matrix showing overall and cohort-level C-index values.",
         fig3_multi_cohort_km_panel = "Kaplan-Meier risk stratification panels for the final ensemble score.",
         fig4_multi_cohort_time_roc_panel = "Time-dependent ROC panels for the final ensemble score.",
         fig5_feature_importance_barplot = "Top features ranked by mean absolute SHAP-style contribution to the final ensemble risk score.",
         fig6_shap_summary_plot = "SHAP-style beeswarm summary, colored by feature values. This is a model-agnostic median-ablation approximation, not exact Shapley values.",
         fig7_shap_dependence_plot = "SHAP-style dependence plot for the top explanatory feature, with feature density and interaction-color diagnostics.",
         fig8_risk_score_nomogram = "Regplot-style risk-score nomogram mapping total points to calibrated event-risk probabilities.",
         fig9_calibration_curve = "Calibration curve comparing predicted and observed event probabilities.",
         fig10_decision_curve_analysis = "Decision curve analysis showing net benefit across threshold probabilities.",
         fig11_model_cindex_forest = "Forest plot of single-model C-index with bootstrap confidence intervals.",
         basename(file))
}

#' Render an HTML report for a fitted survival ensemble.
#'
#' Writes a self-contained HTML summary plus separate `figures/` and `tables/`
#' folders. Model selection remains whatever was used by `fit_surv_ensemble()`;
#' this function only reports diagnostics.
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param output_dir Directory where the report folder should be written.
#' @param report_file HTML file name.
#' @param title Report title.
#' @param top_n Number of top single models / combinations to show.
#' @param overwrite Logical, overwrite existing report files.
#' @param summary_language Language used in `summary_report.md`, either
#'   `"bilingual"`, `"en"`, or `"zh"`.
#' @return Invisibly returns the HTML report path.
#' @export
#' @importFrom graphics abline axis barplot box grid layout legend mtext par plot
#'   plot.new plot.window rect segments text title
#' @importFrom grDevices dev.off png
render_surv_report <- function(object,
                               output_dir = "automlr_report",
                               report_file = "index.html",
                               title = "AutoMLR Survival Report",
                               top_n = 20L,
                               overwrite = TRUE,
                               summary_language = c("bilingual", "en", "zh")) {
  stopifnot(inherits(object, "automlr_surv_ensemble"))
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

  single_tab <- object$evaluation$summary
  combo_tab <- object$combination_evaluation$summary %||% data.frame()
  utils::write.csv(single_tab, file.path(table_dir, "single_models.csv"),
                   row.names = FALSE)
  utils::write.csv(combo_tab, file.path(table_dir, "combinations.csv"),
                   row.names = FALSE)
  summary_path <- file.path(output_dir, "summary_report.md")
  writeLines(summarize_surv_analysis_results(
    object, top_n = min(5L, top_n), language = summary_language
  ), summary_path)

  figures <- character(0)
  top_single <- utils::head(single_tab[order(-single_tab$cindex,
                                             single_tab$candidate_key,
                                             na.last = TRUE), ],
                            top_n)
  f1 <- file.path(fig_dir, "single_model_cindex.png")
  if (.save_barplot(top_single$cindex, top_single$candidate_key, f1,
                    "Single-model LOOCV C-index")) {
    figures <- c(figures, "figures/single_model_cindex.png")
  }

  if (nrow(combo_tab) > 0L) {
    top_combo <- utils::head(combo_tab[order(-combo_tab$selection_score,
                                             -combo_tab$cindex,
                                             combo_tab$combination_key,
                                             na.last = TRUE), ],
                             top_n)
    f2 <- file.path(fig_dir, "combination_cindex.png")
    if (.save_barplot(top_combo$cindex, top_combo$combination_key, f2,
                      "Top Combination C-index")) {
      figures <- c(figures, "figures/combination_cindex.png")
    }
    f3 <- file.path(fig_dir, "stability_vs_cindex.png")
    if (.save_stability_plot(combo_tab, f3)) {
      figures <- c(figures, "figures/stability_vs_cindex.png")
    }
  }

  publication_files <- unlist(lapply(.publication_plot_types(), function(type) {
    .save_pub_plot(object, type, fig_dir, formats = "png",
                   top_n = top_n, dpi = 160L)
  }), use.names = FALSE)
  publication_figures <- if (length(publication_files) > 0L) {
    file.path("figures", basename(publication_files))
  } else {
    character(0)
  }

  single_show <- .select_report_columns(
    single_tab,
    c("candidate_key", "algo_key", "hparam_label", "cindex", "failure_rate",
      "risk_sd", "stability_score", "stability_cindex_mean",
      "stability_cindex_sd", "elapsed_sec")
  )
  combo_show <- .select_report_columns(
    combo_tab,
    c("combination_key", "n_models", "weight_method", "selection_score",
      "cindex", "stability_score", "stability_cindex_mean",
      "stability_cindex_sd", "mean_failure_rate", "mean_risk_sd", "weights")
  )

  selected <- paste(.html_escape(object$selected_candidates), collapse = ", ")
  input_line <- if (!is.null(object$input)) {
    sprintf("%d samples, %d features, cohorts: %s",
            object$input$n_samples, object$input$n_features,
            paste(.html_escape(object$input$cohorts), collapse = ", "))
  } else {
    sprintf("%d features", length(object$feature_names))
  }
  figure_html <- if (length(figures) > 0L) {
    paste(sprintf('<figure><img src="%s" alt="%s"><figcaption>%s</figcaption></figure>',
                  figures, .html_escape(basename(figures)), .html_escape(basename(figures))),
          collapse = "\n")
  } else {
    "<p>No figures were generated.</p>"
  }
  publication_figure_html <- if (length(publication_figures) > 0L) {
    paste(sprintf('<figure><img src="%s" alt="%s"><figcaption>%s</figcaption></figure>',
                  publication_figures,
                  .html_escape(basename(publication_figures)),
                  .html_escape(vapply(publication_figures, .publication_caption,
                                      character(1)))),
          collapse = "\n")
  } else {
    "<p>No publication-ready figures were generated.</p>"
  }

  html <- c(
    "<!doctype html>",
    "<html lang=\"en\">",
    "<head>",
    "<meta charset=\"utf-8\">",
    sprintf("<title>%s</title>", .html_escape(title)),
    "<style>",
    "body{font-family:-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif;margin:32px;color:#222;line-height:1.45}",
    "h1,h2{line-height:1.15} .meta{color:#555} table{border-collapse:collapse;width:100%;font-size:13px}",
    "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top} th{background:#f3f5f7}",
    "img{max-width:100%;height:auto;border:1px solid #ddd} figure{margin:20px 0} code{background:#f6f8fa;padding:2px 4px}",
    "</style>",
    "</head>",
    "<body>",
    sprintf("<h1>%s</h1>", .html_escape(title)),
    sprintf("<p class=\"meta\">Generated: %s</p>", .html_escape(as.character(Sys.time()))),
    "<h2>Run Summary</h2>",
    sprintf("<p><strong>Input:</strong> %s</p>", input_line),
    sprintf("<p><strong>Selection strategy:</strong> %s; <strong>weight method:</strong> %s; <strong>rank by:</strong> %s</p>",
            .html_escape(object$strategy), .html_escape(object$weight_method),
            .html_escape(object$rank_by %||% "cindex")),
    sprintf("<p><strong>Selected candidates:</strong> %s</p>", selected),
    "<p>Default model selection is driven by C-index. Stability, failure-rate, risk-spread, optional time-dependent AUC, calibration, decision-curve, and explainability outputs are reported as diagnostics.</p>",
    "<h2>Diagnostic Figures</h2>",
    figure_html,
    "<h2>Publication Figures</h2>",
    publication_figure_html,
    "<h2>Interpretation Notes</h2>",
    "<p>The SHAP-style plots use a median-ablation approximation to explain the final ensemble risk score. They should be interpreted as model-agnostic contribution diagnostics, not exact Shapley values. The nomogram, calibration curve, and DCA are based on the final risk score calibrated through a Cox model.</p>",
    "<h2>Top Single Models</h2>",
    .table_to_html(single_show, max_rows = top_n),
    "<h2>Top Combinations</h2>",
    .table_to_html(combo_show, max_rows = top_n),
    "<h2>Files</h2>",
    "<p>The exported bundle includes four step-specific interpretation documents: data preparation, base-model screening, ensemble selection, and explainability / clinical utility.</p>",
    "<ul><li><code>summaries/summary_report.md</code> - integrated bilingual summary</li><li><code>summaries/data_summary.md</code> - data-preparation interpretation</li><li><code>summaries/base_model_summary.md</code> - base-model screening interpretation</li><li><code>summaries/ensemble_summary.md</code> - ensemble-selection interpretation</li><li><code>summaries/explainability_summary.md</code> - SHAP, nomogram, calibration, DCA, and forest-plot interpretation</li><li><code>tables/single_models.csv</code></li><li><code>tables/combinations.csv</code></li><li><code>tables/risk_scores.csv</code></li><li><code>figures/</code></li></ul>",
    "</body></html>"
  )
  writeLines(html, html_path, useBytes = TRUE)
  invisible(normalizePath(html_path, winslash = "/", mustWork = TRUE))
}

#' Export AutoMLR survival results as a reproducible result bundle.
#'
#' Creates a directory containing an HTML report, publication figures, diagnostic
#' figures, CSV tables, fitted R objects, risk scores, optional timeROC
#' diagnostics, cohort diagnostics, a deduplicated final publication figure
#' set, and session metadata.
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param output_dir Directory for the exported result bundle.
#' @param publication Logical, create publication-style figures.
#' @param formats Figure formats. Supported values are `"pdf"` and `"png"`.
#' @param dpi Resolution for PNG figures.
#' @param top_n Number of top models / combinations to show in figures.
#' @param overwrite Logical, overwrite report files where applicable.
#' @param summary_language Language used in Markdown summaries, either
#'   `"bilingual"`, `"en"`, or `"zh"`.
#' @return A list with paths to exported files.
#' @export
#' @importFrom grDevices colorRampPalette pdf
#' @importFrom stats coef confint median pchisq relevel
#' @importFrom survival coxph survdiff survfit Surv
#' @importFrom utils capture.output sessionInfo write.csv
export_surv_results <- function(object,
                                output_dir = "automlr_results",
                                publication = TRUE,
                                formats = c("pdf", "png"),
                                dpi = 300L,
                                top_n = 20L,
                                overwrite = TRUE,
                                summary_language = c("bilingual", "en", "zh")) {
  stopifnot(inherits(object, "automlr_surv_ensemble"))
  formats <- match.arg(formats, c("pdf", "png"), several.ok = TRUE)
  summary_language <- match.arg(summary_language)
  dirs <- list(
    report = file.path(output_dir, "report"),
    pub_fig = file.path(output_dir, "figures", "publication"),
    diag_fig = file.path(output_dir, "figures", "diagnostic"),
    tables = file.path(output_dir, "tables"),
    summaries = file.path(output_dir, "summaries"),
    objects = file.path(output_dir, "objects"),
    logs = file.path(output_dir, "logs")
  )
  for (dir in dirs) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  report_path <- render_surv_report(
    object,
    output_dir = dirs$report,
    report_file = "index.html",
    title = "AutoMLR Survival Report",
    top_n = top_n,
    overwrite = overwrite,
    summary_language = summary_language
  )
  diag_files <- list.files(file.path(dirs$report, "figures"),
                           pattern = "^(single_model_cindex|combination_cindex|stability_vs_cindex)\\.png$",
                           full.names = TRUE, recursive = FALSE)
  if (length(diag_files) > 0L) {
    file.copy(diag_files, dirs$diag_fig, overwrite = TRUE)
  }

  single_tab <- object$evaluation$summary
  combo_tab <- object$combination_evaluation$summary %||% data.frame()
  cohort_tab <- .cohort_cindex_table(object, top_n = top_n)
  all_combo_cohort_tab <- .combination_cohort_cindex_table(object, top_n = Inf)
  all_model_cohort_tab <- .single_model_cohort_cindex_table(object)
  risk_tab <- .risk_scores_table(object)
  km_stats_tab <- .cohort_km_stats_table(object)
  auc_tab <- .time_auc_table(object)
  roc_tab <- .time_roc_curve_table(object)
  cohort_roc_tab <- .cohort_time_roc_curve_table(object)
  risk_prediction_tab <- .risk_prediction_horizon_table(object)
  feature_importance_tab <- .feature_importance_table(object, top_n = top_n)
  shap_tab <- .feature_contributions_table(object, top_n_features = min(12L, top_n))
  nomogram_tab <- .risk_nomogram_table(object)
  calibration_tab <- .calibration_curve_table(object)
  dca_tab <- .dca_curve_table(object)
  forest_tab <- .model_cindex_forest_table(object, top_n = min(15L, top_n))
  selected_tab <- single_tab[single_tab$candidate_key %in% object$selected_candidates,
                             , drop = FALSE]

  tables <- c(
    single_models = file.path(dirs$tables, "single_models.csv"),
    combinations = file.path(dirs$tables, "combinations.csv"),
    cohort_stability = file.path(dirs$tables, "cohort_stability.csv"),
    all_combination_cohort_cindex = file.path(dirs$tables, "all_combination_cohort_cindex.csv"),
    all_model_cohort_cindex = file.path(dirs$tables, "all_model_cohort_cindex.csv"),
    risk_scores = file.path(dirs$tables, "risk_scores.csv"),
    cohort_km_stats = file.path(dirs$tables, "cohort_km_stats.csv"),
    time_auc = file.path(dirs$tables, "time_auc.csv"),
    time_roc_curve = file.path(dirs$tables, "time_roc_curve.csv"),
    cohort_time_roc_curve = file.path(dirs$tables, "cohort_time_roc_curve.csv"),
    risk_prediction_horizon = file.path(dirs$tables, "risk_prediction_horizon.csv"),
    feature_importance = file.path(dirs$tables, "feature_importance.csv"),
    shap_approx_contributions = file.path(dirs$tables, "shap_approx_contributions.csv"),
    risk_score_nomogram = file.path(dirs$tables, "risk_score_nomogram.csv"),
    calibration_curve = file.path(dirs$tables, "calibration_curve.csv"),
    dca_curve = file.path(dirs$tables, "dca_curve.csv"),
    model_cindex_forest = file.path(dirs$tables, "model_cindex_forest.csv"),
    selected_model_summary = file.path(dirs$tables, "selected_model_summary.csv")
  )
  utils::write.csv(single_tab, tables["single_models"], row.names = FALSE)
  utils::write.csv(combo_tab, tables["combinations"], row.names = FALSE)
  utils::write.csv(cohort_tab, tables["cohort_stability"], row.names = FALSE)
  utils::write.csv(all_combo_cohort_tab, tables["all_combination_cohort_cindex"], row.names = FALSE)
  utils::write.csv(all_model_cohort_tab, tables["all_model_cohort_cindex"], row.names = FALSE)
  utils::write.csv(risk_tab, tables["risk_scores"], row.names = FALSE)
  utils::write.csv(km_stats_tab, tables["cohort_km_stats"], row.names = FALSE)
  utils::write.csv(auc_tab, tables["time_auc"], row.names = FALSE)
  utils::write.csv(roc_tab, tables["time_roc_curve"], row.names = FALSE)
  utils::write.csv(cohort_roc_tab, tables["cohort_time_roc_curve"], row.names = FALSE)
  utils::write.csv(risk_prediction_tab, tables["risk_prediction_horizon"], row.names = FALSE)
  utils::write.csv(feature_importance_tab, tables["feature_importance"], row.names = FALSE)
  utils::write.csv(shap_tab, tables["shap_approx_contributions"], row.names = FALSE)
  utils::write.csv(nomogram_tab, tables["risk_score_nomogram"], row.names = FALSE)
  utils::write.csv(calibration_tab, tables["calibration_curve"], row.names = FALSE)
  utils::write.csv(dca_tab, tables["dca_curve"], row.names = FALSE)
  utils::write.csv(forest_tab, tables["model_cindex_forest"], row.names = FALSE)
  utils::write.csv(selected_tab, tables["selected_model_summary"], row.names = FALSE)

  summaries <- c(
    summary_report = file.path(dirs$summaries, "summary_report.md"),
    data_summary = file.path(dirs$summaries, "data_summary.md"),
    base_model_summary = file.path(dirs$summaries, "base_model_summary.md"),
    ensemble_summary = file.path(dirs$summaries, "ensemble_summary.md"),
    explainability_summary = file.path(dirs$summaries, "explainability_summary.md")
  )
  writeLines(summarize_surv_analysis_results(
    object, top_n = min(5L, top_n), language = summary_language
  ), summaries["summary_report"])
  writeLines(summarize_data_preparation(
    object, top_n = min(10L, top_n), language = summary_language
  ), summaries["data_summary"])
  writeLines(summarize_base_models(
    object, top_n = min(5L, top_n), language = summary_language
  ), summaries["base_model_summary"])
  writeLines(summarize_ensemble_results(
    object, top_n = min(5L, top_n), language = summary_language
  ), summaries["ensemble_summary"])
  writeLines(summarize_explainability_results(
    object, top_n = min(5L, top_n), language = summary_language
  ), summaries["explainability_summary"])

  objects <- c(
    fitted_ensemble = file.path(dirs$objects, "fitted_ensemble.rds"),
    params = file.path(dirs$objects, "params.rds")
  )
  saveRDS(object, objects["fitted_ensemble"])
  saveRDS(object$params, objects["params"])

  logs <- c(session_info = file.path(dirs$logs, "session_info.txt"))
  writeLines(capture.output(utils::sessionInfo()), logs["session_info"])

  pub_files <- character(0)
  if (isTRUE(publication)) {
    .clean_publication_figures(dirs$pub_fig, formats)
    pub_files <- unlist(lapply(.publication_plot_types(), function(type) {
      .save_pub_plot(object, type, dirs$pub_fig, formats, top_n, dpi)
    }), use.names = FALSE)
  }

  invisible(list(
    output_dir = normalizePath(output_dir, winslash = "/", mustWork = TRUE),
    report = report_path,
    publication_figures = normalizePath(pub_files, winslash = "/", mustWork = FALSE),
    diagnostic_figures = normalizePath(file.path(dirs$diag_fig, basename(diag_files)),
                                       winslash = "/", mustWork = FALSE),
    tables = normalizePath(unname(tables), winslash = "/", mustWork = TRUE),
    summaries = normalizePath(unname(summaries), winslash = "/", mustWork = TRUE),
    objects = normalizePath(unname(objects), winslash = "/", mustWork = TRUE),
    logs = normalizePath(unname(logs), winslash = "/", mustWork = TRUE)
  ))
}
