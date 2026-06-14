.summary_binary_data_info <- function(x) {
  if (inherits(x, "automlr_binary_input")) {
    summary_df <- x$summary %||% data.frame()
    return(list(
      source = "automlr_binary_input",
      cohorts = names(x$cohorts),
      cohort_summary = summary_df,
      n_samples = sum(summary_df$n_samples %||% 0L),
      n_positive = sum(summary_df$n_positive %||% 0L),
      n_negative = sum(summary_df$n_negative %||% 0L),
      n_features = length(x$shared_features),
      n_dropped_features = length(x$dropped_features)
    ))
  }
  if (inherits(x, "automlr_binary_ensemble")) {
    input <- x$input %||% list()
    summary_df <- input$cohort_summary %||% data.frame()
    y <- x$training$y
    return(list(
      source = input$source %||% "matrix",
      cohorts = input$cohorts %||% unique(as.character(x$training$stability_groups %||% "All")),
      cohort_summary = summary_df,
      n_samples = input$n_samples %||% length(y),
      n_positive = input$n_positive %||% sum(y == 1L, na.rm = TRUE),
      n_negative = input$n_negative %||% sum(y == 0L, na.rm = TRUE),
      n_features = input$n_features %||% length(x$feature_names),
      n_dropped_features = input$n_dropped_features %||% NA_integer_
    ))
  }
  stop("Expected an `automlr_binary_input` or `automlr_binary_ensemble` object.",
       call. = FALSE)
}

.summary_binary_data_lines <- function(x, top_n = 10L,
                                       language = c("en", "zh")) {
  language <- match.arg(language)
  info <- .summary_binary_data_info(x)
  n_samples <- as.integer(info$n_samples %||% NA_integer_)
  n_positive <- as.integer(info$n_positive %||% NA_integer_)
  n_negative <- as.integer(info$n_negative %||% NA_integer_)
  positive_rate <- n_positive / max(n_samples, 1L)
  n_features <- as.integer(info$n_features %||% NA_integer_)
  n_dropped <- suppressWarnings(as.integer(info$n_dropped_features %||% NA_integer_))
  cohort_tab <- info$cohort_summary
  risk_notes_en <- character(0)
  risk_notes_zh <- character(0)
  if (nrow(cohort_tab) > 0L) {
    if (any(cohort_tab$n_positive < 5L | cohort_tab$n_negative < 5L,
            na.rm = TRUE)) {
      risk_notes_en <- c(risk_notes_en, "- At least one cohort has fewer than 5 samples in a class; cohort-level AUC may be unstable.")
      risk_notes_zh <- c(risk_notes_zh, "- \u81F3\u5C11\u4E00\u4E2A\u961F\u5217\u67D0\u4E00\u7C7B\u522B\u6837\u672C\u6570\u5C11\u4E8E 5\uFF0C\u961F\u5217\u5C42\u9762\u7684 AUC \u53EF\u80FD\u4E0D\u7A33\u5B9A\u3002")
    }
    if (any(cohort_tab$positive_rate < 0.10 | cohort_tab$positive_rate > 0.90,
            na.rm = TRUE)) {
      risk_notes_en <- c(risk_notes_en, "- At least one cohort is strongly class-imbalanced; inspect PR-AUC and balanced accuracy.")
      risk_notes_zh <- c(risk_notes_zh, "- \u81F3\u5C11\u4E00\u4E2A\u961F\u5217\u7C7B\u522B\u6BD4\u4F8B\u660E\u663E\u4E0D\u5E73\u8861\uFF0C\u5EFA\u8BAE\u540C\u65F6\u67E5\u770B PR-AUC \u548C balanced accuracy\u3002")
    }
  }
  if (is.finite(n_dropped) && n_dropped > 0L) {
    risk_notes_en <- c(risk_notes_en, "- Some features were dropped because they were non-numeric or not shared by all cohorts.")
    risk_notes_zh <- c(risk_notes_zh, "- \u90E8\u5206\u7279\u5F81\u56E0\u975E\u6570\u503C\u578B\u6216\u5E76\u975E\u6240\u6709\u961F\u5217\u5171\u6709\u800C\u88AB\u79FB\u9664\u3002")
  }
  if (length(risk_notes_en) == 0L) {
    risk_notes_en <- "- No obvious data-preparation warning was detected by the template."
    risk_notes_zh <- "- \u6A21\u677F\u672A\u68C0\u6D4B\u5230\u660E\u663E\u7684\u6570\u636E\u51C6\u5907\u5C42\u9762\u98CE\u9669\u3002"
  }

  if (language == "zh") {
    return(c(
      "## \u4E8C\u5206\u7C7B\u6570\u636E\u51C6\u5907\u603B\u7ED3",
      sprintf("- \u6570\u636E\u6765\u6E90\uFF1A`%s`\u3002", info$source),
      sprintf("- \u7EB3\u5165\u961F\u5217\uFF1A%d \u4E2A\uFF08%s\uFF09\u3002", length(info$cohorts),
              paste(info$cohorts, collapse = ", ")),
      sprintf("- \u603B\u6837\u672C\u91CF\uFF1A%s\uFF1B\u9633\u6027\uFF1A%s\uFF1B\u9634\u6027\uFF1A%s\uFF1B\u9633\u6027\u7387\uFF1A%s\u3002",
              .summary_fmt_int(n_samples), .summary_fmt_int(n_positive),
              .summary_fmt_int(n_negative), .summary_fmt(positive_rate)),
      sprintf("- \u8FDB\u5165\u5EFA\u6A21\u7684\u5171\u4EAB\u6570\u503C\u7279\u5F81\u6570\uFF1A%s\uFF1B\u79FB\u9664\u7279\u5F81\u6570\uFF1A%s\u3002",
              .summary_fmt_int(n_features), .summary_fmt_int(n_dropped)),
      "",
      .summary_md_table(
        cohort_tab,
        cols = c("cohort", "n_samples", "n_positive", "n_negative",
                 "positive_rate", "n_raw_features", "n_shared_features"),
        headers = c("\u961F\u5217", "\u6837\u672C\u91CF", "\u9633\u6027", "\u9634\u6027", "\u9633\u6027\u7387",
                    "\u539F\u59CB\u7279\u5F81", "\u5171\u4EAB\u7279\u5F81"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      risk_notes_zh
    ))
  }
  c(
    "## Binary Data Preparation Summary",
    sprintf("- Data source: `%s`.", info$source),
    sprintf("- Cohorts included: %d (%s).", length(info$cohorts),
            paste(info$cohorts, collapse = ", ")),
    sprintf("- Total samples: %s; positives: %s; negatives: %s; positive rate: %s.",
            .summary_fmt_int(n_samples), .summary_fmt_int(n_positive),
            .summary_fmt_int(n_negative), .summary_fmt(positive_rate)),
    sprintf("- Shared numeric features used for modeling: %s; dropped features: %s.",
            .summary_fmt_int(n_features), .summary_fmt_int(n_dropped)),
    "",
    .summary_md_table(
      cohort_tab,
      cols = c("cohort", "n_samples", "n_positive", "n_negative",
               "positive_rate", "n_raw_features", "n_shared_features"),
      headers = c("Cohort", "Samples", "Positive", "Negative",
                  "Positive rate", "Raw features", "Shared features"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    risk_notes_en
  )
}

.summary_binary_base_lines <- function(object, top_n = 5L,
                                       language = c("en", "zh")) {
  language <- match.arg(language)
  tab <- object$evaluation$summary %||% data.frame()
  if (nrow(tab) > 0L) {
    tab <- tab[order(-tab$auc, -tab$stability_score, tab$candidate_key,
                     na.last = TRUE), , drop = FALSE]
  }
  best <- if (nrow(tab) > 0L) tab[1L, , drop = FALSE] else data.frame()
  failures <- sum(!is.finite(tab$auc) | tab$failure_rate > 0, na.rm = TRUE)
  if (language == "zh") {
    best_line <- if (nrow(best) > 0L) {
      sprintf("- \u5F53\u524D\u6700\u4F73\u57FA\u7840\u5355\u6A21\u578B\uFF1A`%s`\uFF08%s\uFF09\uFF0COOF AUC \u4E3A %s\uFF0CPR-AUC \u4E3A %s\u3002",
              best$candidate_key[1L], best$algo_key[1L],
              .summary_fmt(best$auc[1L]), .summary_fmt(best$pr_auc[1L]))
    } else "- \u5F53\u524D\u6700\u4F73\u57FA\u7840\u5355\u6A21\u578B\uFF1A\u6682\u65E0\u53EF\u7528\u7ED3\u679C\u3002"
    return(c(
      "## \u4E8C\u5206\u7C7B\u57FA\u7840\u6A21\u578B\u7B5B\u9009\u603B\u7ED3",
      sprintf("- \u5B9E\u9645\u8BC4\u4F30 model variant\uFF1A%d \u4E2A\uFF1B\u5B58\u5728\u5931\u8D25\u6216\u975E\u6709\u9650 AUC \u7684 variant\uFF1A%d \u4E2A\u3002",
              nrow(tab), failures),
      best_line,
      "",
      .summary_md_table(
        tab,
        cols = c("candidate_key", "algo_key", "hparam_label", "auc",
                 "pr_auc", "brier", "stability_score", "failure_rate"),
        headers = c("\u6A21\u578B", "\u7B97\u6CD5", "\u53C2\u6570", "AUC", "PR-AUC", "Brier",
                    "\u7A33\u5B9A\u6027\u5206\u6570", "\u5931\u8D25\u7387"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      "- \u4E8C\u5206\u7C7B\u9ED8\u8BA4\u4EE5 OOF ROC AUC \u4F5C\u4E3A\u4E3B\u8981\u7B5B\u9009\u6307\u6807\uFF1BPR-AUC\u3001Brier\u3001\u7A33\u5B9A\u6027\u548C\u5931\u8D25\u7387\u7528\u4E8E\u8F85\u52A9\u6838\u67E5\u3002",
      "- \u7C7B\u522B\u4E0D\u5E73\u8861\u660E\u663E\u65F6\uFF0CPR-AUC \u548C balanced accuracy \u5F80\u5F80\u6BD4 accuracy \u66F4\u6709\u89E3\u91CA\u4EF7\u503C\u3002"
    ))
  }
  best_line <- if (nrow(best) > 0L) {
    sprintf("- Best base model: `%s` (%s), with OOF AUC %s and PR-AUC %s.",
            best$candidate_key[1L], best$algo_key[1L],
            .summary_fmt(best$auc[1L]), .summary_fmt(best$pr_auc[1L]))
  } else "- Best base model: not available."
  c(
    "## Binary Base-Model Screening Summary",
    sprintf("- Model variants evaluated: %d; variants with failures or non-finite AUC: %d.",
            nrow(tab), failures),
    best_line,
    "",
    .summary_md_table(
      tab,
      cols = c("candidate_key", "algo_key", "hparam_label", "auc",
               "pr_auc", "brier", "stability_score", "failure_rate"),
      headers = c("Model", "Algorithm", "Params", "AUC", "PR-AUC", "Brier",
                  "Stability score", "Failure rate"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    "- Binary model ranking is primarily driven by out-of-fold ROC AUC; PR-AUC, Brier score, stability, and failure rate are diagnostics.",
    "- Under class imbalance, PR-AUC and balanced accuracy are usually more informative than raw accuracy."
  )
}

.summary_binary_ensemble_lines <- function(object, top_n = 5L,
                                           language = c("en", "zh")) {
  language <- match.arg(language)
  single_tab <- object$evaluation$summary %||% data.frame()
  combo_tab <- object$combination_evaluation$summary %||% data.frame()
  best_single <- if (nrow(single_tab) > 0L) {
    single_tab[order(-single_tab$auc, single_tab$candidate_key,
                     na.last = TRUE), , drop = FALSE][1L, , drop = FALSE]
  } else data.frame()
  best_combo <- if (nrow(combo_tab) > 0L) combo_tab[1L, , drop = FALSE] else data.frame()
  delta <- if (nrow(best_combo) > 0L && nrow(best_single) > 0L) {
    best_combo$auc[1L] - best_single$auc[1L]
  } else NA_real_
  selected <- paste(object$selected_candidates %||% character(0), collapse = " + ")
  weights <- paste(sprintf("%s=%s", names(object$weights),
                           .summary_fmt(object$weights)), collapse = " | ")
  if (language == "zh") {
    best_line <- if (nrow(best_combo) > 0L) {
      sprintf("- \u5F53\u524D\u6700\u4F73\u7EC4\u5408\uFF1A`%s`\uFF0CAUC \u4E3A %s\uFF0CPR-AUC \u4E3A %s\uFF0C\u76F8\u6BD4\u6700\u4F73\u5355\u6A21\u578B AUC \u53D8\u5316 %s\u3002",
              best_combo$combination_key[1L], .summary_fmt(best_combo$auc[1L]),
              .summary_fmt(best_combo$pr_auc[1L]), .summary_fmt(delta))
    } else sprintf("- \u5F53\u524D\u7B56\u7565 `%s` \u5165\u9009\u6A21\u578B\uFF1A`%s`\u3002", object$strategy, selected)
    return(c(
      "## \u4E8C\u5206\u7C7B\u7EC4\u5408\u6A21\u578B\u603B\u7ED3",
      sprintf("- \u6A21\u578B\u9009\u62E9\u7B56\u7565\uFF1A`%s`\uFF1B\u6743\u91CD\u65B9\u6CD5\uFF1A`%s`\uFF1B\u6392\u5E8F\u65B9\u5F0F\uFF1A`%s`\u3002",
              object$strategy, object$weight_method, object$rank_by),
      best_line,
      sprintf("- \u6700\u7EC8\u5165\u9009\u6A21\u578B\uFF1A`%s`\u3002", selected),
      sprintf("- \u6700\u7EC8\u6743\u91CD\uFF1A%s\u3002", weights),
      sprintf("- \u9ED8\u8BA4\u5206\u7C7B\u9608\u503C\uFF1A%s\uFF08method: `%s`\uFF09\u3002",
              .summary_fmt(object$threshold), object$threshold_method),
      "",
      .summary_md_table(
        combo_tab,
        cols = c("combination_key", "n_models", "auc", "pr_auc",
                 "brier", "selection_score", "stability_score", "weights"),
        headers = c("\u7EC4\u5408", "\u6A21\u578B\u6570", "AUC", "PR-AUC", "Brier",
                    "Selection score", "\u7A33\u5B9A\u6027\u5206\u6570", "\u6743\u91CD"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      "- \u9ED8\u8BA4\u4ECD\u4EE5 ROC AUC \u4F5C\u4E3A\u4E3B\u8981\u7B5B\u9009\u6807\u51C6\uFF1B\u9608\u503C\u76F8\u5173\u6307\u6807\u3001\u6821\u51C6\u3001DCA \u548C\u961F\u5217\u7A33\u5B9A\u6027\u4F5C\u4E3A\u89E3\u91CA\u4E0E\u6838\u67E5\u8F93\u51FA\u3002",
      "- \u5982\u679C\u7EC4\u5408\u76F8\u5BF9\u6700\u4F73\u5355\u6A21\u578B\u63D0\u5347\u5F88\u5C0F\uFF0C\u5E94\u4F18\u5148\u8003\u8651\u6A21\u578B\u7B80\u6D01\u6027\u3001\u7A33\u5B9A\u6027\u548C\u53EF\u89E3\u91CA\u6027\u3002"
    ))
  }
  best_line <- if (nrow(best_combo) > 0L) {
    sprintf("- Best ensemble combination: `%s`, with AUC %s, PR-AUC %s, and AUC change vs. best single model %s.",
            best_combo$combination_key[1L], .summary_fmt(best_combo$auc[1L]),
            .summary_fmt(best_combo$pr_auc[1L]), .summary_fmt(delta))
  } else sprintf("- Strategy `%s` selected candidates: `%s`.", object$strategy, selected)
  c(
    "## Binary Ensemble Selection Summary",
    sprintf("- Selection strategy: `%s`; weight method: `%s`; rank by: `%s`.",
            object$strategy, object$weight_method, object$rank_by),
    best_line,
    sprintf("- Final selected models: `%s`.", selected),
    sprintf("- Final weights: %s.", weights),
    sprintf("- Default class threshold: %s (method: `%s`).",
            .summary_fmt(object$threshold), object$threshold_method),
    "",
    .summary_md_table(
      combo_tab,
      cols = c("combination_key", "n_models", "auc", "pr_auc",
               "brier", "selection_score", "stability_score", "weights"),
      headers = c("Combination", "N", "AUC", "PR-AUC", "Brier",
                  "Selection score", "Stability score", "Weights"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    "- ROC AUC remains the primary selection criterion by default; threshold metrics, calibration, DCA, and cohort stability are diagnostics.",
    "- If the ensemble only marginally improves over the best single model, prioritize simplicity, stability, and interpretability."
  )
}

.summary_binary_explainability_lines <- function(object, top_n = 5L,
                                                 language = c("en", "zh")) {
  language <- match.arg(language)
  imp <- tryCatch(.binary_feature_importance_table(object, top_n = top_n),
                  error = function(e) data.frame())
  top_feature <- if (nrow(imp) > 0L) sprintf("`%s`", imp$feature[1L]) else "`not available`"
  top_change <- if (nrow(imp) > 0L) .summary_fmt(imp$mean_abs_prob_change[1L]) else "NA"
  if (language == "zh") {
    return(c(
      "## \u4E8C\u5206\u7C7B\u89E3\u91CA\u6027\u4E0E\u4E34\u5E8A\u6548\u7528\u8F93\u51FA",
      sprintf("- \u6982\u7387\u8D21\u732E\u53D8\u5316\u6700\u5927\u7684\u7279\u5F81\uFF1A%s\uFF1Bmean absolute probability change \u4E3A %s\u3002",
              top_feature, top_change),
      "",
      .summary_md_table(
        imp,
        cols = c("feature", "auc_drop", "mean_abs_prob_change",
                 "mean_prob_change"),
        headers = c("\u7279\u5F81", "AUC drop", "Mean abs prob change",
                    "Mean prob change"),
        max_rows = top_n
      ),
      "",
      "\u89E3\u8BFB\u63D0\u9192\uFF1A",
      "- \u5F53\u524D\u89E3\u91CA\u6027\u8868\u4F7F\u7528 median-ablation \u8FD1\u4F3C\uFF1A\u5C06\u67D0\u4E2A\u7279\u5F81\u66FF\u6362\u4E3A\u8BAD\u7EC3\u96C6\u4E2D\u4F4D\u6570\uFF0C\u518D\u89C2\u5BDF\u9884\u6D4B\u6982\u7387\u548C AUC \u7684\u53D8\u5316\u3002",
      "- ROC/PR\u3001calibration\u3001confusion matrix \u548C DCA \u662F\u4E34\u5E8A\u89E3\u91CA\u4E0E\u9608\u503C\u9009\u62E9\u8F85\u52A9\u8F93\u51FA\uFF0C\u4E0D\u6539\u53D8\u9ED8\u8BA4 AUC \u7B5B\u9009\u903B\u8F91\u3002"
    ))
  }
  c(
    "## Binary Explainability and Clinical Utility Outputs",
    sprintf("- Top feature by probability-change magnitude: %s; mean absolute probability change %s.",
            top_feature, top_change),
    "",
    .summary_md_table(
      imp,
      cols = c("feature", "auc_drop", "mean_abs_prob_change",
               "mean_prob_change"),
      headers = c("Feature", "AUC drop", "Mean abs prob change",
                  "Mean prob change"),
      max_rows = top_n
    ),
    "",
    "Interpretation notes:",
    "- The explainability table uses a median-ablation approximation: each feature is replaced by its training-set median and the probability / AUC change is recorded.",
    "- ROC/PR, calibration, confusion matrix, and DCA support clinical interpretation and threshold review; they do not alter the default AUC-driven selection logic."
  )
}

#' Summarize binary data preparation in Markdown.
#' @param x An `automlr_binary_input` or fitted binary ensemble.
#' @param top_n Number of rows.
#' @param language `"bilingual"`, `"en"`, or `"zh"`.
#' @return Markdown string.
#' @export
summarize_binary_data_preparation <- function(x, top_n = 10L,
                                              language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(x, top_n, language, summarize_binary_data_preparation)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (language == "zh") "# \u4E8C\u5206\u7C7B\u6570\u636E\u51C6\u5907\u603B\u7ED3" else "# Binary Data Preparation Summary"
  paste(c(title, "", .summary_binary_data_lines(x, top_n, language)),
        collapse = "\n")
}

#' Summarize binary base-model screening in Markdown.
#' @param object A fitted binary ensemble.
#' @param top_n Number of rows.
#' @param language `"bilingual"`, `"en"`, or `"zh"`.
#' @return Markdown string.
#' @export
summarize_binary_base_models <- function(object, top_n = 5L,
                                         language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language, summarize_binary_base_models)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (language == "zh") "# \u4E8C\u5206\u7C7B\u57FA\u7840\u6A21\u578B\u7B5B\u9009\u603B\u7ED3" else "# Binary Base-Model Screening Summary"
  paste(c(title, "", .summary_binary_base_lines(object, top_n, language)),
        collapse = "\n")
}

#' Summarize binary ensemble selection in Markdown.
#' @param object A fitted binary ensemble.
#' @param top_n Number of rows.
#' @param language `"bilingual"`, `"en"`, or `"zh"`.
#' @return Markdown string.
#' @export
summarize_binary_ensemble_results <- function(object, top_n = 5L,
                                              language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language,
                            summarize_binary_ensemble_results)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (language == "zh") "# \u4E8C\u5206\u7C7B\u7EC4\u5408\u6A21\u578B\u603B\u7ED3" else "# Binary Ensemble Selection Summary"
  paste(c(title, "", .summary_binary_ensemble_lines(object, top_n, language)),
        collapse = "\n")
}

#' Summarize binary explainability outputs in Markdown.
#' @param object A fitted binary ensemble.
#' @param top_n Number of rows.
#' @param language `"bilingual"`, `"en"`, or `"zh"`.
#' @return Markdown string.
#' @export
summarize_binary_explainability_results <- function(object, top_n = 5L,
                                                    language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language,
                            summarize_binary_explainability_results)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (language == "zh") "# \u4E8C\u5206\u7C7B\u89E3\u91CA\u6027\u4E0E\u4E34\u5E8A\u6548\u7528\u603B\u7ED3" else "# Binary Explainability and Clinical Utility Summary"
  paste(c(title, "", .summary_binary_explainability_lines(object, top_n, language)),
        collapse = "\n")
}

#' Summarize a complete binary AutoMLR analysis in Markdown.
#' @param object A fitted binary ensemble.
#' @param top_n Number of rows per section.
#' @param language `"bilingual"`, `"en"`, or `"zh"`.
#' @return Markdown string.
#' @export
summarize_binary_analysis_results <- function(object, top_n = 5L,
                                              language = c("bilingual", "en", "zh")) {
  out <- .summary_bilingual(object, top_n, language,
                            summarize_binary_analysis_results)
  if (!is.null(out)) return(out)
  language <- match.arg(language)
  title <- if (language == "zh") "# AutoMLR \u4E8C\u5206\u7C7B\u5206\u6790\u7ED3\u679C\u603B\u7ED3" else "# AutoMLR Binary Classification Summary"
  paste(c(
    title,
    "",
    .summary_binary_data_lines(object, top_n, language),
    "",
    .summary_binary_base_lines(object, top_n, language),
    "",
    .summary_binary_ensemble_lines(object, top_n, language),
    "",
    .summary_binary_explainability_lines(object, top_n, language)
  ), collapse = "\n")
}
