.summary_fmt <- function(x, digits = 3L) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.finite(x), formatC(x, format = "f", digits = digits), "NA")
}

.summary_fmt_int <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.finite(x), formatC(x, format = "f", digits = 0), "NA")
}

.summary_md_table <- function(tab, cols, headers = cols, max_rows = 5L,
                              digits = 3L) {
  if (is.null(tab) || nrow(tab) == 0L) return("_No rows available._")
  cols <- intersect(cols, names(tab))
  if (length(cols) == 0L) return("_No requested columns available._")
  headers <- headers[seq_along(cols)]
  tab <- utils::head(tab[, cols, drop = FALSE], max_rows)
  integer_cols <- c("n_samples", "n_events", "n_raw_features",
                    "n_shared_features", "n_folds", "n_failed", "n_models",
                    "n_complete", "stability_n", "screened_feature_n",
                    "total_feature_n")
  for (col in cols) {
    if (is.numeric(tab[[col]]) || is.integer(tab[[col]])) {
      if (col %in% integer_cols) {
        tab[[col]] <- .summary_fmt_int(tab[[col]])
      } else {
        tab[[col]] <- .summary_fmt(tab[[col]], digits)
      }
    } else {
      tab[[col]] <- as.character(tab[[col]])
      tab[[col]][is.na(tab[[col]])] <- "NA"
    }
  }
  lines <- c(
    paste0("| ", paste(headers, collapse = " | "), " |"),
    paste0("| ", paste(rep("---", length(cols)), collapse = " | "), " |")
  )
  rows <- apply(tab, 1L, function(row) {
    paste0("| ", paste(row, collapse = " | "), " |")
  })
  paste(c(lines, rows), collapse = "\n")
}

.summary_bilingual <- function(x, top_n, language, fun) {
  language <- match.arg(language, c("bilingual", "en", "zh"))
  if (identical(language, "bilingual")) {
    return(paste(c(
      fun(x, top_n = top_n, language = "en"),
      "",
      "---",
      "",
      fun(x, top_n = top_n, language = "zh")
    ), collapse = "\n"))
  }
  NULL
}

.summary_data_info <- function(x) {
  if (inherits(x, "automlr_input")) {
    summary_df <- x$summary %||% data.frame()
    if (nrow(summary_df) > 0L && all(c("n_events", "n_samples") %in% names(summary_df))) {
      summary_df$event_rate <- summary_df$n_events / pmax(summary_df$n_samples, 1L)
    }
    return(list(
      source = "automlr_input",
      cohorts = names(x$cohorts),
      cohort_summary = summary_df,
      n_samples = sum(summary_df$n_samples %||% 0L),
      n_events = sum(summary_df$n_events %||% 0L),
      n_features = length(x$shared_features),
      n_dropped_features = length(x$dropped_features)
    ))
  }
  if (inherits(x, "automlr_surv_ensemble")) {
    input <- x$input %||% list()
    summary_df <- input$cohort_summary %||% data.frame()
    if (nrow(summary_df) > 0L && all(c("n_events", "n_samples") %in% names(summary_df))) {
      summary_df$event_rate <- summary_df$n_events / pmax(summary_df$n_samples, 1L)
    }
    y <- x$training$y
    n_samples <- input$n_samples %||% length(x$training$risk)
    n_events <- if (!is.null(y)) sum(as.integer(y[, "status"]) == 1L, na.rm = TRUE) else NA_integer_
    return(list(
      source = input$source %||% "matrix",
      cohorts = input$cohorts %||% unique(as.character(x$training$stability_groups %||% "All")),
      cohort_summary = summary_df,
      n_samples = n_samples,
      n_events = input$n_events %||% n_events,
      n_features = input$n_features %||% length(x$feature_names),
      n_dropped_features = input$n_dropped_features %||% NA_integer_
    ))
  }
  stop("Expected an `automlr_input` or `automlr_surv_ensemble` object.",
       call. = FALSE)
}

.summary_data_lines <- function(x, top_n = 10L, language = c("en", "zh")) {
  language <- match.arg(language)
  info <- .summary_data_info(x)
  cohort_tab <- info$cohort_summary
  n_cohorts <- length(info$cohorts)
  n_samples <- as.integer(info$n_samples %||% NA_integer_)
  n_events <- as.integer(info$n_events %||% NA_integer_)
  event_rate <- n_events / max(n_samples, 1L)
  n_features <- as.integer(info$n_features %||% NA_integer_)
  n_dropped <- suppressWarnings(as.integer(info$n_dropped_features %||% NA_integer_))
  min_samples <- if (nrow(cohort_tab) > 0L && "n_samples" %in% names(cohort_tab)) {
    min(cohort_tab$n_samples, na.rm = TRUE)
  } else {
    NA_integer_
  }
  min_events <- if (nrow(cohort_tab) > 0L && "n_events" %in% names(cohort_tab)) {
    min(cohort_tab$n_events, na.rm = TRUE)
  } else {
    NA_integer_
  }

  risk_notes_en <- character(0)
  risk_notes_zh <- character(0)
  if (is.finite(min_samples) && min_samples < 20L) {
    risk_notes_en <- c(risk_notes_en, "- At least one cohort has fewer than 20 samples; cohort-level estimates may be unstable.")
    risk_notes_zh <- c(risk_notes_zh, "- \u81F3\u5C11\u4E00\u4E2A\u961F\u5217\u6837\u672C\u91CF\u5C11\u4E8E 20\uFF0C\u961F\u5217\u5C42\u9762\u7684\u4F30\u8BA1\u53EF\u80FD\u4E0D\u7A33\u5B9A\u3002")
  }
  if (is.finite(min_events) && min_events < 5L) {
    risk_notes_en <- c(risk_notes_en, "- At least one cohort has fewer than 5 events; survival discrimination metrics should be interpreted cautiously.")
    risk_notes_zh <- c(risk_notes_zh, "- \u81F3\u5C11\u4E00\u4E2A\u961F\u5217\u4E8B\u4EF6\u6570\u5C11\u4E8E 5\uFF0C\u751F\u5B58\u533A\u5206\u5EA6\u6307\u6807\u9700\u8981\u8C28\u614E\u89E3\u8BFB\u3002")
  }
  if (is.finite(n_dropped) && n_dropped > 0L) {
    risk_notes_en <- c(risk_notes_en, "- Some features were dropped because they were not shared by all cohorts.")
    risk_notes_zh <- c(risk_notes_zh, "- \u6709\u90E8\u5206\u7279\u5F81\u56E0\u4E3A\u5E76\u975E\u6240\u6709\u961F\u5217\u5171\u6709\u800C\u88AB\u79FB\u9664\u3002")
  }
  if (length(risk_notes_en) == 0L) {
    risk_notes_en <- "- No obvious data-preparation warning was detected by the template."
    risk_notes_zh <- "- \u6A21\u677F\u672A\u68C0\u6D4B\u5230\u660E\u663E\u7684\u6570\u636E\u51C6\u5907\u5C42\u9762\u98CE\u9669\u3002"
  }

  if (identical(language, "zh")) {
    return(c(
      "## \u6570\u636E\u51C6\u5907\u603B\u7ED3",
      sprintf("- \u6570\u636E\u6765\u6E90\uFF1A`%s`\u3002", info$source),
      sprintf("- \u7EB3\u5165\u961F\u5217\uFF1A%d \u4E2A\uFF08%s\uFF09\u3002", n_cohorts,
              paste(info$cohorts, collapse = ", ")),
      sprintf("- \u603B\u6837\u672C\u91CF\uFF1A%s\uFF1B\u4E8B\u4EF6\u6570\uFF1A%s\uFF1B\u6574\u4F53\u4E8B\u4EF6\u7387\uFF1A%s\u3002",
              .summary_fmt_int(n_samples), .summary_fmt_int(n_events),
              .summary_fmt(event_rate)),
      sprintf("- \u8FDB\u5165\u5EFA\u6A21\u7684\u5171\u4EAB\u7279\u5F81\u6570\uFF1A%s\uFF1B\u88AB\u79FB\u9664\u7684\u975E\u5171\u4EAB\u7279\u5F81\u6570\uFF1A%s\u3002",
              .summary_fmt_int(n_features), .summary_fmt_int(n_dropped)),
      "",
      .summary_md_table(
        cohort_tab,
        cols = c("cohort", "n_samples", "n_events", "event_rate",
                 "median_time", "n_raw_features", "n_shared_features"),
        headers = c("\u961F\u5217", "\u6837\u672C\u91CF", "\u4E8B\u4EF6\u6570", "\u4E8B\u4EF6\u7387",
                    "\u4E2D\u4F4D\u968F\u8BBF/\u65F6\u95F4", "\u539F\u59CB\u7279\u5F81", "\u5171\u4EAB\u7279\u5F81"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      risk_notes_zh
    ))
  }

  c(
    "## Data Preparation Summary",
    sprintf("- Data source: `%s`.", info$source),
    sprintf("- Cohorts included: %d (%s).", n_cohorts,
            paste(info$cohorts, collapse = ", ")),
    sprintf("- Total samples: %s; events: %s; overall event rate: %s.",
            .summary_fmt_int(n_samples), .summary_fmt_int(n_events),
            .summary_fmt(event_rate)),
    sprintf("- Shared features used for modeling: %s; non-shared dropped features: %s.",
            .summary_fmt_int(n_features), .summary_fmt_int(n_dropped)),
    "",
    .summary_md_table(
      cohort_tab,
      cols = c("cohort", "n_samples", "n_events", "event_rate",
               "median_time", "n_raw_features", "n_shared_features"),
      headers = c("Cohort", "Samples", "Events", "Event rate",
                  "Median time", "Raw features", "Shared features"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    risk_notes_en
  )
}

.summary_base_lines <- function(object, top_n = 5L,
                                language = c("en", "zh")) {
  language <- match.arg(language)
  stopifnot(inherits(object, "automlr_surv_ensemble"))
  tab <- object$evaluation$summary %||% data.frame()
  if (nrow(tab) > 0L) {
    tab <- tab[order(-tab$cindex, -tab$stability_score,
                     tab$candidate_key, na.last = TRUE), , drop = FALSE]
  }
  finite <- is.finite(tab$cindex)
  failed <- !finite | ((tab$failure_rate %||% rep(0, nrow(tab))) > 0)
  best <- if (nrow(tab) > 0L) tab[1L, , drop = FALSE] else data.frame()
  failures <- sum(failed, na.rm = TRUE)

  if (identical(language, "zh")) {
    best_line <- if (nrow(best) > 0L) {
      sprintf("- \u5F53\u524D\u6700\u4F73\u57FA\u7840\u5355\u6A21\u578B\uFF1A`%s`\uFF08%s\uFF09\uFF0CLOOCV C-index \u4E3A %s\uFF0C\u7A33\u5B9A\u6027\u5206\u6570\u4E3A %s\u3002",
              best$candidate_key[1L], best$algo_key[1L],
              .summary_fmt(best$cindex[1L]),
              .summary_fmt(best$stability_score[1L]))
    } else {
      "- \u5F53\u524D\u6700\u4F73\u57FA\u7840\u5355\u6A21\u578B\uFF1A\u6682\u65E0\u53EF\u7528\u7ED3\u679C\u3002"
    }
    return(c(
      "## \u57FA\u7840\u6A21\u578B\u7B5B\u9009\u603B\u7ED3",
      sprintf("- \u5B9E\u9645\u8BC4\u4F30 model variant\uFF1A%d \u4E2A\uFF1B\u5176\u4E2D C-index \u6709\u9650\u7684 variant\uFF1A%d \u4E2A\u3002",
              nrow(tab), sum(finite, na.rm = TRUE)),
      sprintf("- \u5B58\u5728 LOOCV \u5931\u8D25\u6216\u975E\u6709\u9650 C-index \u7684 variant\uFF1A%d \u4E2A\u3002", failures),
      best_line,
      "",
      .summary_md_table(
        tab,
        cols = c("candidate_key", "algo_key", "hparam_label", "cindex",
                 "stability_score", "failure_rate", "risk_sd"),
        headers = c("\u6A21\u578B", "\u7B97\u6CD5", "\u53C2\u6570", "C-index",
                    "\u7A33\u5B9A\u6027\u5206\u6570", "\u5931\u8D25\u7387", "Risk SD"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      "- \u57FA\u7840\u6A21\u578B\u6392\u540D\u4EE5 LOOCV C-index \u4E3A\u4E3B\uFF0C\u7A33\u5B9A\u6027\u3001\u5931\u8D25\u7387\u548C risk-score \u5206\u5E03\u7528\u4E8E\u8F85\u52A9\u5224\u65AD\u3002",
      "- \u5982\u679C\u5355\u6A21\u578B C-index \u8F83\u9AD8\u4F46\u7A33\u5B9A\u6027\u5206\u6570\u504F\u4F4E\uFF0C\u5EFA\u8BAE\u4F18\u5148\u67E5\u770B\u961F\u5217\u70ED\u56FE\u548C\u540E\u7EED\u7EC4\u5408\u6A21\u578B\u8868\u73B0\u3002"
    ))
  }

  best_line <- if (nrow(best) > 0L) {
    sprintf("- Best base model: `%s` (%s), with LOOCV C-index %s and stability score %s.",
            best$candidate_key[1L], best$algo_key[1L],
            .summary_fmt(best$cindex[1L]),
            .summary_fmt(best$stability_score[1L]))
  } else {
    "- Best base model: not available."
  }
  c(
    "## Base-Model Screening Summary",
    sprintf("- Model variants evaluated: %d; finite C-index variants: %d.",
            nrow(tab), sum(finite, na.rm = TRUE)),
    sprintf("- Variants with LOOCV failures or non-finite C-index: %d.", failures),
    best_line,
    "",
    .summary_md_table(
      tab,
      cols = c("candidate_key", "algo_key", "hparam_label", "cindex",
               "stability_score", "failure_rate", "risk_sd"),
      headers = c("Model", "Algorithm", "Params", "C-index",
                  "Stability score", "Failure rate", "Risk SD"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    "- Base-model ranking is primarily driven by LOOCV C-index; stability, failure rate, and risk-score spread are diagnostics.",
    "- If a single model has high C-index but weaker stability, inspect cohort heatmaps and ensemble results before treating it as robust."
  )
}

.summary_ensemble_lines <- function(object, top_n = 5L,
                                    language = c("en", "zh")) {
  language <- match.arg(language)
  stopifnot(inherits(object, "automlr_surv_ensemble"))
  single_tab <- object$evaluation$summary %||% data.frame()
  combo_tab <- object$combination_evaluation$summary %||% data.frame()
  best_single <- if (nrow(single_tab) > 0L) {
    single_tab[order(-single_tab$cindex, single_tab$candidate_key,
                     na.last = TRUE), , drop = FALSE][1L, , drop = FALSE]
  } else {
    data.frame()
  }
  best_combo <- if (nrow(combo_tab) > 0L) combo_tab[1L, , drop = FALSE] else data.frame()
  selected <- paste(object$selected_candidates %||% character(0), collapse = " + ")
  weights <- paste(sprintf("%s=%s", names(object$weights),
                           .summary_fmt(object$weights)), collapse = " | ")
  delta <- if (nrow(best_combo) > 0L && nrow(best_single) > 0L) {
    best_combo$cindex[1L] - best_single$cindex[1L]
  } else {
    NA_real_
  }

  if (identical(language, "zh")) {
    best_line <- if (nrow(best_combo) > 0L) {
      sprintf("- \u5F53\u524D\u6700\u4F73\u7EC4\u5408\uFF1A`%s`\uFF0CC-index \u4E3A %s\uFF0Cselection score \u4E3A %s\uFF0C\u76F8\u6BD4\u6700\u4F73\u5355\u6A21\u578B\u53D8\u5316 %s\u3002",
              best_combo$combination_key[1L],
              .summary_fmt(best_combo$cindex[1L]),
              .summary_fmt(best_combo$selection_score[1L]),
              .summary_fmt(delta))
    } else {
      sprintf("- \u5F53\u524D\u91C7\u7528 `%s` \u7B56\u7565\uFF0C\u5165\u9009\u6A21\u578B\u4E3A\uFF1A`%s`\u3002", object$strategy, selected)
    }
    return(c(
      "## \u7EC4\u5408\u6A21\u578B\u603B\u7ED3",
      sprintf("- \u6A21\u578B\u9009\u62E9\u7B56\u7565\uFF1A`%s`\uFF1B\u6743\u91CD\u65B9\u6CD5\uFF1A`%s`\uFF1B\u6392\u5E8F\u65B9\u5F0F\uFF1A`%s`\u3002",
              object$strategy, object$weight_method, object$rank_by %||% "cindex"),
      best_line,
      sprintf("- \u6700\u7EC8\u5165\u9009\u6A21\u578B\uFF1A`%s`\u3002", selected),
      sprintf("- \u6700\u7EC8\u6743\u91CD\uFF1A%s\u3002", weights),
      "",
      .summary_md_table(
        combo_tab,
        cols = c("combination_key", "n_models", "cindex",
                 "selection_score", "stability_score",
                 "mean_failure_rate", "weights"),
        headers = c("\u7EC4\u5408", "\u6A21\u578B\u6570", "C-index", "Selection score",
                    "\u7A33\u5B9A\u6027\u5206\u6570", "\u5E73\u5747\u5931\u8D25\u7387", "\u6743\u91CD"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      "- \u9ED8\u8BA4\u4ECD\u4EE5 C-index \u4F5C\u4E3A\u4E3B\u8981\u7B5B\u9009\u6807\u51C6\uFF1B\u961F\u5217\u7A33\u5B9A\u6027\u3001\u5931\u8D25\u7387\u3001\u590D\u6742\u5EA6\u548C time-dependent AUC \u662F\u8F85\u52A9\u8BCA\u65AD\u3002",
      "- \u5982\u679C\u6700\u4F73\u7EC4\u5408\u76F8\u5BF9\u6700\u4F73\u5355\u6A21\u578B\u63D0\u5347\u5F88\u5C0F\uFF0C\u5E94\u4F18\u5148\u8003\u8651\u7A33\u5B9A\u6027\u3001\u53EF\u89E3\u91CA\u6027\u548C\u8BA1\u7B97\u6210\u672C\u3002"
    ))
  }

  best_line <- if (nrow(best_combo) > 0L) {
    sprintf("- Best ensemble combination: `%s`, with C-index %s, selection score %s, and change vs. best single model %s.",
            best_combo$combination_key[1L],
            .summary_fmt(best_combo$cindex[1L]),
            .summary_fmt(best_combo$selection_score[1L]),
            .summary_fmt(delta))
  } else {
    sprintf("- Strategy `%s` selected candidates: `%s`.", object$strategy, selected)
  }
  c(
    "## Ensemble Selection Summary",
    sprintf("- Selection strategy: `%s`; weight method: `%s`; rank by: `%s`.",
            object$strategy, object$weight_method, object$rank_by %||% "cindex"),
    best_line,
    sprintf("- Final selected models: `%s`.", selected),
    sprintf("- Final weights: %s.", weights),
    "",
    .summary_md_table(
      combo_tab,
      cols = c("combination_key", "n_models", "cindex",
               "selection_score", "stability_score",
               "mean_failure_rate", "weights"),
      headers = c("Combination", "N", "C-index", "Selection score",
                  "Stability score", "Mean failure rate", "Weights"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    "- C-index remains the primary selection criterion by default; cohort stability, failure rate, complexity, and time-dependent AUC are diagnostics.",
    "- If the best ensemble only marginally improves over the best single model, prioritize stability, interpretability, and computational cost."
  )
}

#' Summarize data-preparation results in Markdown
#'
#' Creates a bilingual or single-language summary of cohort/sample/event counts,
#' shared features, dropped non-shared features, and simple data-risk notes.
#'
#' @param x An `automlr_input` object or an object returned by
#'   `fit_surv_ensemble()`.
#' @param top_n Number of cohort rows to show.
#' @param language Summary language: `"bilingual"`, `"en"`, or `"zh"`.
#' @return A Markdown string.
#' @export
summarize_data_preparation <- function(x,
                                       top_n = 10L,
                                       language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(x, top_n, language, summarize_data_preparation)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (identical(language, "zh")) "# \u6570\u636E\u51C6\u5907\u603B\u7ED3" else "# Data Preparation Summary"
  paste(c(title, "", .summary_data_lines(x, top_n, language)), collapse = "\n")
}

#' Summarize base-model screening results in Markdown
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param top_n Number of top model rows to show.
#' @param language Summary language: `"bilingual"`, `"en"`, or `"zh"`.
#' @return A Markdown string.
#' @export
summarize_base_models <- function(object,
                                  top_n = 5L,
                                  language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language, summarize_base_models)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (identical(language, "zh")) "# \u57FA\u7840\u6A21\u578B\u7B5B\u9009\u603B\u7ED3" else "# Base-Model Screening Summary"
  paste(c(title, "", .summary_base_lines(object, top_n, language)), collapse = "\n")
}

#' Summarize ensemble-selection results in Markdown
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param top_n Number of top combination rows to show.
#' @param language Summary language: `"bilingual"`, `"en"`, or `"zh"`.
#' @return A Markdown string.
#' @export
summarize_ensemble_results <- function(object,
                                       top_n = 5L,
                                       language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language, summarize_ensemble_results)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (identical(language, "zh")) "# \u7EC4\u5408\u6A21\u578B\u603B\u7ED3" else "# Ensemble Selection Summary"
  paste(c(title, "", .summary_ensemble_lines(object, top_n, language)), collapse = "\n")
}

.summary_explainability_lines <- function(object, top_n = 5L,
                                          language = c("en", "zh")) {
  language <- match.arg(language)
  stopifnot(inherits(object, "automlr_surv_ensemble"))
  imp <- tryCatch(.feature_importance_table(object, top_n = top_n),
                  error = function(e) data.frame())
  shap <- tryCatch(.feature_contributions_table(object, top_n_features = min(5L, top_n)),
                   error = function(e) data.frame())
  nom <- tryCatch(.risk_nomogram_table(object), error = function(e) data.frame())
  cal <- tryCatch(.calibration_curve_table(object), error = function(e) data.frame())
  dca <- tryCatch(.dca_curve_table(object), error = function(e) data.frame())
  forest <- tryCatch(.model_cindex_forest_table(object, top_n = top_n),
                     error = function(e) data.frame())
  horizons <- sort(unique(c(cal$horizon %||% numeric(0), dca$horizon %||% numeric(0))))
  top_feature <- if (nrow(imp) > 0L) {
    sprintf("`%s`", imp$feature[1L])
  } else {
    "`not available`"
  }
  top_effect <- if (nrow(imp) > 0L) .summary_fmt(imp$mean_abs_shap[1L]) else "NA"
  screened <- if (nrow(imp) > 0L) {
    sprintf("%s/%s", .summary_fmt_int(imp$screened_feature_n[1L]),
            .summary_fmt_int(imp$total_feature_n[1L]))
  } else {
    "NA"
  }
  horizon_text <- if (length(horizons) > 0L) {
    paste(.summary_fmt_int(horizons), collapse = ", ")
  } else {
    "NA"
  }

  if (identical(language, "zh")) {
    return(c(
      "## \u89E3\u91CA\u6027\u4E0E\u4E34\u5E8A\u51B3\u7B56\u8F93\u51FA",
      sprintf("- SHAP-style \u8D21\u732E\u5E45\u5EA6\u6392\u540D\u7B2C\u4E00\u7684\u7279\u5F81\uFF1A%s\uFF1Bmean |SHAP| \u4E3A %s\uFF1B\u672C\u8F6E\u7B5B\u67E5\u7279\u5F81\u6570\uFF1A%s\u3002",
              top_feature, top_effect, screened),
      sprintf("- SHAP-style \u8D21\u732E\u8868\u884C\u6570\uFF1A%s\uFF1B\u8BE5\u7ED3\u679C\u4F7F\u7528 median-ablation \u8FD1\u4F3C\uFF0C\u4E0D\u662F\u4E25\u683C Shapley value\u3002",
              .summary_fmt_int(nrow(shap))),
      sprintf("- Risk-score nomogram \u884C\u6570\uFF1A%s\uFF1B\u6821\u51C6\u66F2\u7EBF\u884C\u6570\uFF1A%s\uFF1BDCA \u884C\u6570\uFF1A%s\uFF1B\u8BC4\u4F30\u65F6\u95F4\u70B9\uFF1A%s\u3002",
              .summary_fmt_int(nrow(nom)), .summary_fmt_int(nrow(cal)),
              .summary_fmt_int(nrow(dca)), horizon_text),
      sprintf("- \u68EE\u6797\u56FE\u6BD4\u8F83\u7684\u5355\u6A21\u578B\u6570\uFF1A%s\u3002",
              .summary_fmt_int(nrow(forest))),
      "",
      .summary_md_table(
        imp,
        cols = c("feature", "mean_abs_shap", "mean_shap", "cindex_drop",
                 "screened_feature_n", "total_feature_n"),
        headers = c("\u7279\u5F81", "Mean abs SHAP", "Mean SHAP", "C-index drop",
                    "\u7B5B\u67E5\u7279\u5F81", "\u603B\u7279\u5F81"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      "- Nomogram\u3001calibration curve \u548C DCA \u5747\u57FA\u4E8E\u6700\u7EC8\u96C6\u6210 risk score \u518D\u901A\u8FC7 Cox \u6A21\u578B\u8FDB\u884C\u6821\u51C6\uFF0C\u4E3B\u8981\u7528\u4E8E\u4E34\u5E8A\u89E3\u8BFB\u548C\u51B3\u7B56\u66F2\u7EBF\u5206\u6790\u3002",
      "- \u8FD9\u4E9B\u56FE\u4E0D\u6539\u53D8\u9ED8\u8BA4\u7684 C-index \u7B5B\u9009\u903B\u8F91\uFF1B\u5B83\u4EEC\u662F\u7528\u4E8E\u89E3\u91CA\u3001\u6821\u51C6\u548C\u4E34\u5E8A\u53EF\u7528\u6027\u6838\u67E5\u7684\u8F85\u52A9\u8F93\u51FA\u3002"
    ))
  }

  c(
    "## Explainability and Clinical Utility Outputs",
    sprintf("- Top feature by SHAP-style contribution magnitude: %s; mean |SHAP| %s; screened features: %s.",
            top_feature, top_effect, screened),
    sprintf("- SHAP-style contribution rows: %s; this uses a median-ablation approximation and is not an exact Shapley-value calculation.",
            .summary_fmt_int(nrow(shap))),
    sprintf("- Risk-score nomogram rows: %s; calibration rows: %s; DCA rows: %s; evaluated horizons: %s.",
            .summary_fmt_int(nrow(nom)), .summary_fmt_int(nrow(cal)),
            .summary_fmt_int(nrow(dca)), horizon_text),
    sprintf("- Single-model forest plot rows: %s.", .summary_fmt_int(nrow(forest))),
    "",
    .summary_md_table(
      imp,
      cols = c("feature", "mean_abs_shap", "mean_shap", "cindex_drop",
               "screened_feature_n", "total_feature_n"),
      headers = c("Feature", "Mean abs SHAP", "Mean SHAP", "C-index drop",
                  "Screened features", "Total features"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    "- The nomogram, calibration curve, and DCA are based on the final ensemble risk score calibrated through a Cox model. They are intended for clinical interpretation and utility checks.",
    "- These outputs do not change the default C-index-driven model selection logic; they support explanation, calibration assessment, and clinical decision review."
  )
}

#' Summarize explainability and clinical-utility outputs in Markdown
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param top_n Number of top feature/model rows to show.
#' @param language Summary language: `"bilingual"`, `"en"`, or `"zh"`.
#' @return A Markdown string.
#' @export
summarize_explainability_results <- function(object,
                                             top_n = 5L,
                                             language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language,
                            summarize_explainability_results)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (identical(language, "zh")) {
    "# \u89E3\u91CA\u6027\u4E0E\u4E34\u5E8A\u51B3\u7B56\u56FE\u5F62\u603B\u7ED3"
  } else {
    "# Explainability and Clinical Utility Summary"
  }
  paste(c(title, "", .summary_explainability_lines(object, top_n, language)),
        collapse = "\n")
}

#' Summarize a complete regular survival AutoML analysis in Markdown
#'
#' Combines data-preparation, base-model, and ensemble-selection summaries.
#' This is the regular-analysis counterpart to
#' `summarize_extreme_screen_results()`.
#'
#' @param object An object returned by `fit_surv_ensemble()`.
#' @param top_n Number of top rows to show per section.
#' @param language Summary language: `"bilingual"`, `"en"`, or `"zh"`.
#' @return A Markdown string.
#' @export
summarize_surv_analysis_results <- function(object,
                                            top_n = 5L,
                                            language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language, summarize_surv_analysis_results)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (identical(language, "zh")) {
    "# AutoMLR \u751F\u5B58\u5206\u6790\u7ED3\u679C\u603B\u7ED3"
  } else {
    "# AutoMLR Survival Analysis Summary"
  }
  paste(c(
    title,
    "",
    .summary_data_lines(object, top_n, language),
    "",
    .summary_base_lines(object, top_n, language),
    "",
    .summary_ensemble_lines(object, top_n, language),
    "",
    .summary_explainability_lines(object, top_n, language)
  ), collapse = "\n")
}
