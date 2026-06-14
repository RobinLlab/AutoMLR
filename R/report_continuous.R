.continuous_prediction_table <- function(object) {
  y <- object$training$y
  apparent <- object$training$prediction
  oof <- object$training$oof_prediction %||% apparent
  groups <- object$training$stability_groups
  if (is.null(groups)) groups <- rep("All", length(y))
  data.frame(sample_id = object$training$sample_id %||% as.character(seq_along(y)),
             cohort = as.character(groups),
             outcome = as.numeric(y),
             prediction = as.numeric(oof),
             apparent_prediction = as.numeric(apparent),
             oof_prediction = as.numeric(oof),
             residual = as.numeric(y - oof),
             stringsAsFactors = FALSE)
}

.continuous_cohort_performance_table <- function(object) {
  pred <- .continuous_prediction_table(object)
  sample_groups <- as.character(pred$cohort)
  sample_groups[is.na(sample_groups) | sample_groups == ""] <- "All"
  groups <- .automlr_panel_names(sample_groups)
  rows <- lapply(groups, function(cohort) {
    dat <- .automlr_panel_data(pred, sample_groups, cohort)
    met <- .continuous_metrics(dat$outcome, dat$oof_prediction)
    data.frame(cohort = cohort, n = nrow(dat), t(as.data.frame(met)),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

.continuous_feature_importance_table <- function(object, top_n = 20L) {
  X <- object$training$X
  y <- object$training$y
  baseline <- .continuous_predict_processed(object, X)
  base_rmse <- continuous_rmse(y, baseline)
  rows <- lapply(seq_len(ncol(X)), function(j) {
    X2 <- X
    med <- stats::median(X2[, j], na.rm = TRUE)
    if (!is.finite(med)) med <- 0
    X2[, j] <- med
    pred2 <- .continuous_predict_processed(object, X2)
    data.frame(feature = colnames(X)[j],
               rmse_increase = continuous_rmse(y, pred2) - base_rmse,
               mean_abs_prediction_change = mean(abs(baseline - pred2), na.rm = TRUE),
               mean_prediction_change = mean(baseline - pred2, na.rm = TRUE),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[order(-out$mean_abs_prediction_change, -out$rmse_increase,
                   out$feature, na.last = TRUE), , drop = FALSE]
  row.names(out) <- NULL
  utils::head(out, top_n)
}

.plot_continuous_ranking <- function(tab, file, format, top_n, dpi,
                                     title = "Continuous model ranking") {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  tab <- utils::head(tab, top_n)
  labs <- rev(tab[[1L]])
  left_mar <- .automlr_left_margin(labs, base = 8.2, max_margin = 22)
  .open_pub_device(file, format, width = max(7.2, 3.4 + 0.25 * left_mar),
                   height = max(4.2, 0.32 * nrow(tab) + 1.4), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(5.8, left_mar, 2.5, 1))
  vals <- rev(tab$rmse)
  xlim <- .automlr_metric_limits(vals, default = range(c(0, vals), na.rm = TRUE),
                                 lower_bound = 0,
                                 min_span = max(0.05, 0.05 * max(vals, na.rm = TRUE)),
                                 include = 0)
  xlim[2L] <- xlim[2L] + 0.14 * diff(xlim)
  bp <- graphics::barplot(vals, horiz = TRUE, names.arg = labs, las = 2,
                          col = "#8DAEAA", border = NA,
                          xlim = xlim, xlab = "OOF RMSE", main = title,
                          axes = FALSE,
                          cex.names = .automlr_label_cex(labs, base = 0.68))
  graphics::axis(1, las = 2, cex.axis = 0.68)
  graphics::box()
  graphics::text(vals + 0.02 * diff(xlim), bp, labels = .fmt_num(vals),
                 adj = 0, cex = 0.62, xpd = NA)
  TRUE
}

.plot_continuous_observed <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  .open_pub_device(file, format, width = 5.6, height = 5.2, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.6, 4.8, 2.5, 1))
  graphics::plot(tab$outcome, tab$oof_prediction, pch = 19,
                 cex = .automlr_point_cex(nrow(tab), base = 0.78),
                 col = grDevices::adjustcolor("#7E9AA6", alpha.f = 0.72),
                 xlab = "Observed outcome", ylab = "OOF prediction",
                 main = "Observed vs predicted")
  ab <- range(c(tab$outcome, tab$oof_prediction), finite = TRUE)
  graphics::abline(0, 1, col = "#BDBDBD", lty = 2)
  graphics::grid(col = "#ECE7E1")
  graphics::text(ab[1], ab[2], labels = sprintf("R2=%s; RMSE=%s",
                                                .fmt_num(continuous_r2(tab$outcome, tab$oof_prediction)),
                                                .fmt_num(continuous_rmse(tab$outcome, tab$oof_prediction))),
                 adj = c(0, 1), cex = 0.72)
  TRUE
}

.plot_continuous_residuals <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  .open_pub_device(file, format, width = 5.8, height = 4.6, dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(4.6, 4.8, 2.5, 1))
  residual <- as.numeric(tab$residual)
  residual <- residual[is.finite(residual)]
  if (length(residual) == 0L) return(FALSE)
  breaks <- .automlr_hist_breaks(residual)
  xlim <- .automlr_metric_limits(residual, default = range(residual),
                                 min_span = stats::sd(residual) %||% 1,
                                 include = 0)
  hist_obj <- graphics::hist(residual, breaks = breaks, plot = FALSE)
  ylim <- c(0, max(hist_obj$counts, na.rm = TRUE) * 1.12)
  graphics::plot(hist_obj, col = "#D8C99B", border = "white",
                 main = "OOF residual distribution", xlab = "Observed - predicted",
                 xlim = xlim, ylim = ylim)
  graphics::abline(v = 0, col = "#4F6D7A", lwd = 1.5, lty = 2)
  graphics::grid(nx = NA, ny = NULL, col = "#ECE7E1")
  TRUE
}

.plot_continuous_importance <- function(tab, file, format, dpi) {
  if (is.null(tab) || nrow(tab) == 0L) return(FALSE)
  left_mar <- .automlr_left_margin(tab$feature, base = 7.2, max_margin = 22)
  .open_pub_device(file, format, width = max(6.6, 3.2 + 0.25 * left_mar),
                   height = max(4.3, 0.32 * nrow(tab) + 1.4), dpi = dpi)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(5.8, left_mar, 2.4, 1))
  vals <- rev(tab$mean_abs_prediction_change)
  labs <- rev(tab$feature)
  xlim <- .automlr_metric_limits(vals, default = range(c(0, vals), na.rm = TRUE),
                                 lower_bound = 0,
                                 min_span = max(0.05, 0.05 * max(vals, na.rm = TRUE)),
                                 include = 0)
  xlim[2L] <- xlim[2L] + 0.14 * diff(xlim)
  bp <- graphics::barplot(vals, horiz = TRUE, names.arg = labs, las = 2,
                          col = "#8DAEAA", border = NA,
                          xlim = xlim,
                          xlab = "Mean absolute prediction change",
                          main = "Feature importance",
                          axes = FALSE,
                          cex.names = .automlr_label_cex(labs, base = 0.68))
  graphics::axis(1, las = 2, cex.axis = 0.68)
  graphics::box()
  graphics::text(vals + 0.02 * diff(xlim), bp, labels = .fmt_num(vals),
                 adj = 0, cex = 0.62, xpd = NA)
  TRUE
}

.continuous_save_pub_plot <- function(object, type, output_dir, formats, top_n, dpi) {
  stem <- switch(type,
                 model_ranking = "fig1_model_performance_ranking",
                 combination_ranking = "fig2_combination_ranking",
                 observed_predicted = "fig3_observed_vs_predicted",
                 residuals = "fig4_residual_distribution",
                 feature_importance = "fig5_feature_importance")
  out <- character(0)
  for (fmt in formats) {
    file <- file.path(output_dir, sprintf("%s.%s", stem, fmt))
    ok <- switch(type,
                 model_ranking = .plot_continuous_ranking(
                   object$evaluation$summary[, c("candidate_key", "rmse")],
                   file, fmt, top_n, dpi, "Single-model OOF RMSE"
                 ),
                 combination_ranking = .plot_continuous_ranking(
                   object$combination_evaluation$summary[, c("combination_key", "rmse")],
                   file, fmt, top_n, dpi, "Combination OOF RMSE"
                 ),
                 observed_predicted = .plot_continuous_observed(.continuous_prediction_table(object), file, fmt, dpi),
                 residuals = .plot_continuous_residuals(.continuous_prediction_table(object), file, fmt, dpi),
                 feature_importance = .plot_continuous_importance(.continuous_feature_importance_table(object, top_n), file, fmt, dpi))
    if (isTRUE(ok)) out <- c(out, file)
  }
  out
}

.continuous_publication_plot_types <- function() {
  c("model_ranking", "combination_ranking", "observed_predicted",
    "residuals", "feature_importance")
}

#' Render an HTML report for a fitted continuous ensemble.
#' @param object Object returned by `fit_continuous_ensemble()`.
#' @param output_dir Report directory.
#' @param report_file HTML file name.
#' @param title Report title.
#' @param top_n Number of top rows.
#' @param overwrite Logical.
#' @return Invisibly returns report path.
#' @export
render_continuous_report <- function(object, output_dir = "automlr_continuous_report",
                                     report_file = "index.html",
                                     title = "AutoMLR Continuous Report",
                                     top_n = 20L, overwrite = TRUE) {
  stopifnot(inherits(object, "automlr_continuous_ensemble"))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  fig_dir <- file.path(output_dir, "figures")
  table_dir <- file.path(output_dir, "tables")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  html_path <- file.path(output_dir, report_file)
  if (file.exists(html_path) && !isTRUE(overwrite)) {
    stop(sprintf("Report already exists: %s", html_path), call. = FALSE)
  }
  pub_files <- unlist(lapply(.continuous_publication_plot_types(), function(type) {
    .continuous_save_pub_plot(object, type, fig_dir, formats = "png",
                              top_n = top_n, dpi = 160L)
  }), use.names = FALSE)
  pub_figures <- file.path("figures", basename(pub_files))
  utils::write.csv(object$evaluation$summary,
                   file.path(table_dir, "single_models.csv"), row.names = FALSE)
  utils::write.csv(object$combination_evaluation$summary,
                   file.path(table_dir, "combinations.csv"), row.names = FALSE)
  figure_html <- if (length(pub_figures) > 0L) {
    paste(sprintf('<figure><img src="%s" alt="%s"></figure>',
                  pub_figures, .html_escape(basename(pub_figures))),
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
    sprintf("<p><strong>Selected candidates:</strong> %s</p>",
            paste(.html_escape(object$selected_candidates), collapse = ", ")),
    "<p>Continuous model selection is driven by out-of-fold RMSE by default; R-squared, MAE, Pearson, and Spearman correlations are diagnostics.</p>",
    "<h2>Publication Figures</h2>", figure_html,
    "<h2>Top Single Models</h2>", .table_to_html(object$evaluation$summary, max_rows = top_n),
    "<h2>Top Combinations</h2>", .table_to_html(object$combination_evaluation$summary, max_rows = top_n),
    "</body></html>"
  )
  writeLines(html, html_path, useBytes = TRUE)
  invisible(normalizePath(html_path, winslash = "/", mustWork = TRUE))
}

#' Export continuous AutoMLR results.
#' @param object Object returned by `fit_continuous_ensemble()`.
#' @param output_dir Output directory.
#' @param publication Logical, write publication-style figures.
#' @param formats Figure formats.
#' @param dpi PNG resolution.
#' @param top_n Number of top rows.
#' @param overwrite Logical.
#' @return A list of exported paths.
#' @export
export_continuous_results <- function(object, output_dir = "automlr_continuous_results",
                                      publication = TRUE, formats = c("pdf", "png"),
                                      dpi = 300L, top_n = 20L,
                                      overwrite = TRUE) {
  stopifnot(inherits(object, "automlr_continuous_ensemble"))
  formats <- match.arg(formats, c("pdf", "png"), several.ok = TRUE)
  dirs <- list(report = file.path(output_dir, "report"),
               pub_fig = file.path(output_dir, "figures", "publication"),
               tables = file.path(output_dir, "tables"),
               objects = file.path(output_dir, "objects"),
               logs = file.path(output_dir, "logs"))
  for (dir in dirs) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  report_path <- render_continuous_report(object, output_dir = dirs$report,
                                          top_n = top_n, overwrite = overwrite)
  tables <- c(single_models = file.path(dirs$tables, "single_models.csv"),
              combinations = file.path(dirs$tables, "combinations.csv"),
              predictions = file.path(dirs$tables, "predictions.csv"),
              cohort_performance = file.path(dirs$tables, "cohort_performance.csv"),
              preprocessing_report = file.path(dirs$tables, "preprocessing_report.csv"),
              resampling_manifest = file.path(dirs$tables, "resampling_manifest.csv"),
              feature_importance = file.path(dirs$tables, "feature_importance.csv"))
  utils::write.csv(object$evaluation$summary, tables["single_models"], row.names = FALSE)
  utils::write.csv(object$combination_evaluation$summary, tables["combinations"], row.names = FALSE)
  utils::write.csv(.continuous_prediction_table(object), tables["predictions"], row.names = FALSE)
  utils::write.csv(.continuous_cohort_performance_table(object), tables["cohort_performance"], row.names = FALSE)
  utils::write.csv(object$preprocessing_audit %||% data.frame(), tables["preprocessing_report"], row.names = FALSE)
  utils::write.csv(object$evaluation$resampling_manifest %||% data.frame(), tables["resampling_manifest"], row.names = FALSE)
  utils::write.csv(.continuous_feature_importance_table(object, top_n), tables["feature_importance"], row.names = FALSE)
  objects <- c(fitted_ensemble = file.path(dirs$objects, "fitted_continuous_ensemble.rds"),
               params = file.path(dirs$objects, "continuous_params.rds"))
  saveRDS(object, objects["fitted_ensemble"])
  saveRDS(object$params, objects["params"])
  logs <- c(session_info = file.path(dirs$logs, "session_info.txt"))
  writeLines(capture.output(utils::sessionInfo()), logs["session_info"])
  pub_files <- character(0)
  if (isTRUE(publication)) {
    pub_files <- unlist(lapply(.continuous_publication_plot_types(), function(type) {
      .continuous_save_pub_plot(object, type, dirs$pub_fig, formats, top_n, dpi)
    }), use.names = FALSE)
  }
  invisible(list(output_dir = normalizePath(output_dir, winslash = "/", mustWork = TRUE),
                 report = report_path,
                 publication_figures = normalizePath(pub_files, winslash = "/", mustWork = FALSE),
                 tables = normalizePath(unname(tables), winslash = "/", mustWork = TRUE),
                 objects = normalizePath(unname(objects), winslash = "/", mustWork = TRUE),
                 logs = normalizePath(unname(logs), winslash = "/", mustWork = TRUE)))
}
