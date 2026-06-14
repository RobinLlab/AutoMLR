.extreme_morandi <- function() {
  c(
    ink = "#3F3A37",
    mist = "#F7F4EF",
    paper = "#FBFAF7",
    grid = "#D8D2C8",
    blue = "#7E9AA6",
    deep_blue = "#4F6D7A",
    green = "#9BAE9A",
    rose = "#C9A1A0",
    clay = "#C6A27E",
    gold = "#D8C99B",
    lavender = "#A8A3B8",
    teal = "#8DAEAA"
  )
}

.extreme_short_labels <- function(x, max_width = 34L) {
  x <- as.character(x)
  x <- gsub("__v0", " v", x, fixed = TRUE)
  x <- gsub("+", "\n+\n", x, fixed = TRUE)
  vapply(x, function(label) {
    parts <- strsplit(label, "\n", fixed = TRUE)[[1L]]
    parts <- vapply(parts, function(part) {
      part <- trimws(part)
      if (nchar(part, type = "width") <= max_width) return(part)
      wrapped <- strwrap(part, width = max_width)
      if (length(wrapped) <= 2L) return(paste(wrapped, collapse = "\n"))
      paste(c(wrapped[1L], paste0(substr(wrapped[2L], 1L, max_width - 1L), "...")),
            collapse = "\n")
    }, character(1))
    paste(parts, collapse = "\n")
  }, character(1))
}

.extreme_label_line_width <- function(labels) {
  labels <- as.character(labels)
  if (length(labels) == 0L) return(0L)
  max(vapply(strsplit(labels, "\n", fixed = TRUE), function(parts) {
    max(nchar(parts, type = "width"), na.rm = TRUE)
  }, numeric(1)), na.rm = TRUE)
}

.extreme_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

.extreme_failed_rows <- function(seed_search) {
  if (is.null(seed_search) || nrow(seed_search) == 0L) return(data.frame())
  validation <- .extreme_numeric(seed_search$validation_cindex)
  failed_members <- if ("n_failed_members" %in% names(seed_search)) {
    .extreme_numeric(seed_search$n_failed_members)
  } else {
    rep(0, nrow(seed_search))
  }
  seed_search[!is.finite(validation) | failed_members > 0, , drop = FALSE]
}

.extreme_best_by_seed <- function(seed_search) {
  if (is.null(seed_search) || nrow(seed_search) == 0L) return(data.frame())
  seed_search$seed <- as.integer(seed_search$seed)
  seed_search$validation_cindex <- .extreme_numeric(seed_search$validation_cindex)
  seed_search$train_cindex <- .extreme_numeric(seed_search$train_cindex)
  seed_search$stage1_rank <- as.integer(seed_search$stage1_rank)
  seed_search <- seed_search[is.finite(seed_search$seed), , drop = FALSE]
  if (nrow(seed_search) == 0L) return(data.frame())

  split_rows <- split(seed_search, seed_search$seed)
  rows <- lapply(split_rows, function(tab) {
    valid <- tab$validation_cindex
    valid[!is.finite(valid)] <- -Inf
    train <- tab$train_cindex
    train[!is.finite(train)] <- -Inf
    tab[order(-valid, -train, tab$stage1_rank, tab$combination_key,
              na.last = TRUE), , drop = FALSE][1L, , drop = FALSE]
  })
  out <- do.call(rbind, rows)
  valid <- out$validation_cindex
  valid[!is.finite(valid)] <- -Inf
  train <- out$train_cindex
  train[!is.finite(train)] <- -Inf
  out <- out[order(-valid, -train, out$seed, na.last = TRUE), , drop = FALSE]
  row.names(out) <- NULL
  out
}

.extreme_summary_by_combination <- function(seed_search, top_combinations = NULL) {
  if (is.null(seed_search) || nrow(seed_search) == 0L) return(data.frame())
  seed_search$validation_cindex <- .extreme_numeric(seed_search$validation_cindex)
  seed_search$train_cindex <- .extreme_numeric(seed_search$train_cindex)
  seed_search$validation_cohort_cindex_mean <-
    .extreme_numeric(seed_search$validation_cohort_cindex_mean)
  seed_search$n_failed_members <- .extreme_numeric(seed_search$n_failed_members)
  rows <- lapply(split(seed_search, seed_search$combination_key), function(tab) {
    finite <- is.finite(tab$validation_cindex)
    data.frame(
      combination_key = as.character(tab$combination_key[1L]),
      n_rows = nrow(tab),
      n_valid = sum(finite),
      n_failed = sum((tab$n_failed_members > 0) | !finite, na.rm = TRUE),
      validation_cindex_mean = mean(tab$validation_cindex, na.rm = TRUE),
      validation_cindex_median = stats::median(tab$validation_cindex, na.rm = TRUE),
      validation_cindex_sd = stats::sd(tab$validation_cindex, na.rm = TRUE),
      validation_cindex_min = min(tab$validation_cindex, na.rm = TRUE),
      validation_cindex_max = max(tab$validation_cindex, na.rm = TRUE),
      validation_cohort_cindex_mean = mean(tab$validation_cohort_cindex_mean,
                                           na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (!is.null(top_combinations) && nrow(top_combinations) > 0L) {
    add <- top_combinations[, intersect(c("combination_key", "stage1_rank",
                                          "apparent_cindex",
                                          "cohort_cindex_mean",
                                          "cohort_cindex_min"),
                                        names(top_combinations)), drop = FALSE]
    out <- merge(add, out, by = "combination_key", all.y = TRUE, sort = FALSE)
  }
  out <- out[order(-out$validation_cindex_max, -out$validation_cindex_mean,
                   out$stage1_rank, out$combination_key, na.last = TRUE), ,
             drop = FALSE]
  row.names(out) <- NULL
  out
}

.extreme_parse_cindices <- function(values, row_labels) {
  if (length(values) == 0L) return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  parsed <- lapply(values, function(item) {
    if (is.na(item) || !nzchar(item)) return(stats::setNames(numeric(0), character(0)))
    parts <- strsplit(as.character(item), "|", fixed = TRUE)[[1L]]
    pairs <- strsplit(parts, "=", fixed = TRUE)
    vals <- vapply(pairs, function(pair) {
      if (length(pair) < 2L) return(NA_real_)
      suppressWarnings(as.numeric(pair[2L]))
    }, numeric(1))
    names(vals) <- vapply(pairs, function(pair) pair[1L] %||% "", character(1))
    vals[nzchar(names(vals))]
  })
  cohorts <- unique(unlist(lapply(parsed, names), use.names = FALSE))
  mat <- matrix(NA_real_, nrow = length(parsed), ncol = length(cohorts),
                dimnames = list(row_labels, cohorts))
  for (i in seq_along(parsed)) {
    if (length(parsed[[i]]) > 0L) mat[i, names(parsed[[i]])] <- parsed[[i]]
  }
  mat
}

.extreme_open_device <- function(file, format, width, height, dpi) {
  if (format == "png") {
    grDevices::png(file, width = width, height = height, units = "in", res = dpi)
  } else {
    grDevices::pdf(file, width = width, height = height, useDingbats = FALSE)
  }
}

.extreme_write_figure <- function(stem, figure_dir, formats, plot_fun,
                                  width = 8, height = 5, dpi = 300) {
  files <- character(0)
  for (format in formats) {
    file <- file.path(figure_dir, paste0(stem, ".", format))
    .extreme_open_device(file, format, width = width, height = height, dpi = dpi)
    ok <- tryCatch({
      plot_fun()
      TRUE
    }, error = function(e) {
      warning(sprintf("Could not write %s: %s", stem, conditionMessage(e)),
              call. = FALSE)
      FALSE
    })
    grDevices::dev.off()
    if (ok) files <- c(files, file)
  }
  files
}

.extreme_heat_palette <- function(n = 120L) {
  grDevices::colorRampPalette(c("#F7F4EF", "#D8D2C8", "#A8B7A5",
                                "#7E9AA6", "#4F6D7A"))(n)
}

.plot_extreme_apparent_top <- function(top_tab, top_n = 10L) {
  pal <- .extreme_morandi()
  tab <- utils::head(top_tab, top_n)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(5, 12, 4, 2), bg = pal["paper"], fg = pal["ink"])
  ord <- rev(seq_len(nrow(tab)))
  xlim <- range(c(0.5, tab$apparent_cindex, tab$cohort_cindex_mean),
                finite = TRUE)
  xlim[2L] <- min(1, max(0.90, xlim[2L] + 0.12))
  graphics::plot.new()
  graphics::plot.window(xlim = xlim, ylim = c(0.5, length(ord) + 0.5),
                        xaxs = "i", yaxs = "i")
  graphics::abline(v = seq(0.5, 0.95, by = 0.05), col = "#E7E1D8", lwd = 0.7)
  graphics::rect(0.5, seq_along(ord) - 0.32, tab$apparent_cindex[ord],
                 seq_along(ord) + 0.32, col = pal["blue"], border = NA)
  graphics::points(tab$cohort_cindex_mean[ord], seq_along(ord),
                   pch = 21, bg = pal["rose"], col = pal["ink"], cex = 1.1)
  if ("cohort_cindex_min" %in% names(tab)) {
    graphics::points(tab$cohort_cindex_min[ord], seq_along(ord),
                     pch = 24, bg = pal["gold"], col = pal["ink"], cex = 1.0)
  }
  graphics::axis(1, col = pal["grid"], col.axis = pal["ink"])
  graphics::axis(2, at = seq_along(ord),
                 labels = .extreme_short_labels(tab$combination_key[ord]),
                 las = 2, col = NA, col.axis = pal["ink"], cex.axis = 0.72)
  graphics::box(col = pal["grid"])
  graphics::title("Optimistic Apparent C-index: Top Combinations",
                  xlab = "C-index", col.main = pal["ink"], col.lab = pal["ink"])
  graphics::legend("bottomright",
                   legend = c("Pooled apparent", "Mean cohort", "Minimum cohort"),
                   fill = c(pal["blue"], NA, NA), border = NA,
                   pch = c(NA, 21, 24),
                   pt.bg = c(NA, pal["rose"], pal["gold"]),
                   col = c(pal["blue"], pal["ink"], pal["ink"]),
                   bty = "n", cex = 0.82)
}

.plot_extreme_validation_distribution <- function(seed_search, top_tab) {
  pal <- .extreme_morandi()
  combos <- top_tab$combination_key
  plot_data <- seed_search[seed_search$combination_key %in% combos, , drop = FALSE]
  plot_data$combination_key <- factor(plot_data$combination_key, levels = combos)
  labels <- .extreme_short_labels(combos, 30L)
  left_mar <- min(24, max(7.5, 4.2 + 0.18 * .extreme_label_line_width(labels)))
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(5.4, left_mar, 4, 2), bg = pal["paper"], fg = pal["ink"])
  graphics::boxplot(validation_cindex ~ combination_key, data = plot_data,
                    horizontal = TRUE, las = 2, names = rep("", length(combos)),
                    yaxt = "n",
                    col = pal["gold"], border = pal["ink"],
                    xlab = "Validation C-index", ylab = "",
                    main = "Validation C-index Across Seeds")
  graphics::axis(2, at = seq_along(combos), labels = labels,
                 las = 2, tick = FALSE,
                 cex.axis = .automlr_label_cex(gsub("\n", " ", labels),
                                               base = 0.66, min_cex = 0.40))
  graphics::grid(nx = NULL, ny = NA, col = "#E7E1D8")
  graphics::stripchart(validation_cindex ~ combination_key, data = plot_data,
                       vertical = FALSE, method = "jitter", jitter = 0.18,
                       add = TRUE, pch = 16, cex = 0.28,
                       col = paste0(pal["deep_blue"], "88"))
}

.plot_extreme_seed_heatmap <- function(seed_search, top_tab) {
  pal <- .extreme_morandi()
  combos <- top_tab$combination_key
  seeds <- sort(unique(seed_search$seed[is.finite(seed_search$seed)]))
  mat <- matrix(NA_real_, nrow = length(seeds), ncol = length(combos),
                dimnames = list(seeds, combos))
  for (i in seq_len(nrow(seed_search))) {
    seed <- seed_search$seed[i]
    combo <- as.character(seed_search$combination_key[i])
    value <- seed_search$validation_cindex[i]
    if (is.finite(seed) && combo %in% combos && is.finite(value)) {
      mat[as.character(seed), combo] <- value
    }
  }
  z <- t(mat)
  z[!is.finite(z)] <- min(z, na.rm = TRUE)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(5, 12, 4, 6), bg = pal["paper"], fg = pal["ink"])
  heat_cols <- .extreme_heat_palette()
  graphics::image(x = seq_len(ncol(z)), y = seq_len(nrow(z)), z = t(z),
                  col = heat_cols, axes = FALSE, xlab = "Seed", ylab = "",
                  main = "Validation C-index Heatmap")
  by <- max(1L, floor(length(seeds) / 10L))
  at <- seq(1L, length(seeds), by = by)
  graphics::axis(1, at = at, labels = seeds[at], col.axis = pal["ink"])
  graphics::axis(2, at = seq_len(nrow(z)),
                 labels = .extreme_short_labels(rownames(z), 30L),
                 las = 2, col = NA, col.axis = pal["ink"], cex.axis = 0.72)
  graphics::box(col = pal["grid"])
  usr <- graphics::par("usr")
  y_seq <- seq(usr[3], usr[4], length.out = length(heat_cols))
  x0 <- usr[2] + 0.04 * diff(usr[1:2])
  graphics::rect(x0, y_seq[-length(y_seq)],
                 x0 + 0.02 * diff(usr[1:2]), y_seq[-1],
                 col = heat_cols, border = NA, xpd = NA)
  rng <- range(seed_search$validation_cindex, na.rm = TRUE)
  graphics::text(x0 + 0.04 * diff(usr[1:2]), range(y_seq),
                 labels = .fmt_num(rng, 2), xpd = NA, adj = 0,
                 col = pal["ink"], cex = 0.8)
}

.plot_extreme_best_by_seed <- function(best_by_seed, top_n = 3L) {
  pal <- .extreme_morandi()
  tab <- best_by_seed[order(best_by_seed$seed), , drop = FALSE]
  top <- utils::head(best_by_seed, top_n)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(6.6, 5, 4, 2), bg = pal["paper"], fg = pal["ink"])
  ylim <- range(tab$validation_cindex, finite = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- c(0.45, 1)
  pad <- max(0.02, 0.10 * diff(ylim))
  ylim <- c(max(0, ylim[1L] - pad), min(1, ylim[2L] + pad))
  graphics::plot(tab$seed, tab$validation_cindex, type = "l",
                 col = pal["deep_blue"], lwd = 1.2,
                 xlab = "Seed", ylab = "Best validation C-index",
                 main = "Best Validation C-index per Seed",
                 ylim = ylim)
  graphics::grid(col = "#E7E1D8")
  graphics::points(top$seed, top$validation_cindex, pch = 21,
                   bg = pal["rose"], col = pal["ink"], cex = 1.15)
  label_pos <- ifelse(top$validation_cindex > ylim[1L] + 0.82 * diff(ylim), 1, 3)
  graphics::text(top$seed, top$validation_cindex,
                 labels = paste0("seed ", top$seed),
                 pos = label_pos, col = pal["ink"], cex = 0.78)
  graphics::legend("bottom", inset = c(0, -0.36),
                   legend = c("Best per seed", "Top seeds"),
                   col = c(pal["deep_blue"], pal["ink"]),
                   pt.bg = c(NA, pal["rose"]), lty = c(1, NA),
                   pch = c(NA, 21), lwd = c(1.2, NA),
                   bty = "n", horiz = TRUE, xpd = NA, cex = 0.72)
}

.plot_extreme_top_seed_rows <- function(seed_search, top_rows = 30L) {
  pal <- .extreme_morandi()
  tab <- utils::head(seed_search, top_rows)
  if (nrow(tab) == 0L) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No seed-search rows")
    return(invisible(FALSE))
  }
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  labels <- sprintf("%02d | seed %d | %s",
                    tab$seed_search_rank, tab$seed, tab$combination_key)
  ord <- rev(seq_len(nrow(tab)))
  vals <- .extreme_numeric(tab$validation_cindex[ord])
  labels <- labels[ord]
  ok <- is.finite(vals)
  vals <- vals[ok]
  labels <- labels[ok]
  if (length(vals) == 0L) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No finite validation C-index values")
    return(invisible(FALSE))
  }
  row_labels <- .extreme_short_labels(labels, 46L)
  left_mar <- min(24, max(10, 4.5 + 0.18 * .extreme_label_line_width(row_labels)))
  graphics::par(mar = c(6.2, left_mar, 4, 4.5), bg = pal["paper"], fg = pal["ink"])
  xlim <- .automlr_metric_limits(vals, default = c(0.45, 1),
                                 lower_bound = 0, upper_bound = 1,
                                 min_span = 0.08, include = 0.5)
  xlim[2L] <- min(1, xlim[2L] + 0.16 * diff(xlim))
  y <- seq_along(vals)
  graphics::plot.new()
  graphics::plot.window(xlim = xlim, ylim = c(0.5, length(vals) + 0.5),
                        xaxs = "i", yaxs = "i")
  graphics::grid(nx = NULL, ny = NA, col = "#E7E1D8")
  graphics::rect(xlim[1L], y - 0.34, vals, y + 0.34,
                 col = pal["teal"], border = NA)
  graphics::axis(1, las = 2, cex.axis = 0.68)
  graphics::axis(2, at = y, labels = row_labels, las = 2, tick = FALSE,
                 cex.axis = .automlr_label_cex(gsub("\n", " ", row_labels),
                                               base = 0.64, min_cex = 0.40))
  if (0.5 >= xlim[1L] && 0.5 <= xlim[2L]) {
    graphics::abline(v = 0.5, col = pal["rose"], lty = 2)
  }
  graphics::text(pmin(xlim[2L], vals + 0.025 * diff(xlim)), y,
                 labels = .extreme_fmt(vals, 3L), adj = 0,
                 cex = 0.62, xpd = NA)
  graphics::title("Top Seed-search Rows", xlab = "Validation C-index",
                  col.main = pal["ink"], col.lab = pal["ink"])
  graphics::box()
}

.plot_extreme_apparent_vs_validation <- function(summary_tab) {
  pal <- .extreme_morandi()
  ok <- is.finite(summary_tab$apparent_cindex) &
    is.finite(summary_tab$validation_cindex_max)
  tab <- summary_tab[ok, , drop = FALSE]
  if (nrow(tab) == 0L) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No finite rows")
    return(invisible(FALSE))
  }
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(6.4, 5, 4, 2), bg = pal["paper"], fg = pal["ink"])
  lim <- range(c(tab$apparent_cindex, tab$validation_cindex_max,
                 tab$validation_cindex_mean), finite = TRUE)
  lim <- c(max(0.45, lim[1L] - 0.03), min(1, lim[2L] + 0.03))
  graphics::plot(tab$apparent_cindex, tab$validation_cindex_max,
                 xlim = lim, ylim = lim, pch = 21,
                 bg = grDevices::adjustcolor(pal["blue"], alpha.f = 0.52),
                 col = grDevices::adjustcolor(pal["ink"], alpha.f = 0.65),
                 cex = 0.82,
                 xlab = "Apparent C-index",
                 ylab = "Best validation C-index",
                 main = "Apparent Ranking vs Seed-search Ceiling")
  graphics::points(tab$apparent_cindex, tab$validation_cindex_mean,
                   pch = 21,
                   bg = grDevices::adjustcolor(pal["gold"], alpha.f = 0.50),
                   col = grDevices::adjustcolor(pal["ink"], alpha.f = 0.60),
                   cex = 0.62)
  graphics::abline(0, 1, lty = 2, col = pal["rose"])
  graphics::grid(col = "#E7E1D8")
  lab_idx <- seq_len(min(5L, nrow(tab)))
  graphics::text(tab$apparent_cindex[lab_idx],
                 tab$validation_cindex_max[lab_idx],
                 labels = tab$stage1_rank[lab_idx], pos = 3, cex = 0.62)
  graphics::legend("bottom", inset = c(0, -0.36),
                   legend = c("Max validation", "Mean validation", "y = x"),
                   pch = c(21, 21, NA),
                   pt.bg = c(grDevices::adjustcolor(pal["blue"], alpha.f = 0.52),
                             grDevices::adjustcolor(pal["gold"], alpha.f = 0.50),
                             NA),
                   col = c(pal["ink"], pal["ink"], pal["rose"]),
                   lty = c(NA, NA, 2), bty = "n", horiz = TRUE,
                   xpd = NA, cex = 0.72)
}

.plot_extreme_top_cohort_heatmap <- function(seed_search, top_rows = 20L) {
  pal <- .extreme_morandi()
  tab <- utils::head(seed_search, top_rows)
  labels <- sprintf("%02d seed %d | %s", tab$seed_search_rank, tab$seed,
                    tab$combination_key)
  mat <- .extreme_parse_cindices(tab$validation_cohort_cindices, labels)
  if (nrow(mat) == 0L || ncol(mat) == 0L) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No cohort c-index values")
    return(invisible(FALSE))
  }
  z <- mat[nrow(mat):1, , drop = FALSE]
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(5, 14, 4, 2), bg = pal["paper"], fg = pal["ink"])
  heat_cols <- .extreme_heat_palette()
  graphics::image(x = seq_len(ncol(z)), y = seq_len(nrow(z)), z = t(z),
                  col = heat_cols, axes = FALSE, xlab = "Validation cohort",
                  ylab = "", main = "Top Seed Rows: Cohort Validation C-index")
  graphics::axis(1, at = seq_len(ncol(z)), labels = colnames(z),
                 col.axis = pal["ink"])
  graphics::axis(2, at = seq_len(nrow(z)),
                 labels = .extreme_short_labels(rownames(z), 42L),
                 las = 2, col = NA, col.axis = pal["ink"], cex.axis = 0.65)
  for (r in seq_len(nrow(z))) {
    for (c in seq_len(ncol(z))) {
      if (is.finite(z[r, c])) {
        graphics::text(c, r, .fmt_num(z[r, c]), cex = 0.6,
                       col = if (z[r, c] > 0.76) "white" else pal["ink"])
      }
    }
  }
  graphics::box(col = pal["grid"])
}

.extreme_value <- function(x, default = NA) {
  if (is.null(x) || length(x) == 0L) return(default)
  x[1L]
}

.extreme_fmt <- function(x, digits = 3L) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.finite(x), formatC(x, digits = digits, format = "f"), "NA")
}

.extreme_fmt_int <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.finite(x), formatC(round(x), digits = 0L, format = "f"), "NA")
}

.extreme_md_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\|", "/", x)
  x <- gsub("\n", " ", x, fixed = TRUE)
  x
}

.extreme_md_table <- function(tab, cols, headers = cols, max_rows = 5L,
                              digits = 3L) {
  if (is.null(tab) || nrow(tab) == 0L) return("_No rows available._")
  cols <- intersect(cols, names(tab))
  if (length(cols) == 0L) return("_No requested columns available._")
  headers <- headers[seq_along(cols)]
  tab <- utils::head(tab[, cols, drop = FALSE], max_rows)
  for (col in names(tab)) {
    if (is.numeric(tab[[col]])) {
      if (col %in% c("stage1_rank", "seed_search_rank", "seed", "n_models",
                     "n_rows", "n_valid", "n_failed")) {
        tab[[col]] <- .extreme_fmt_int(tab[[col]])
      } else {
        tab[[col]] <- .extreme_fmt(tab[[col]], digits)
      }
    }
    tab[[col]] <- .extreme_md_escape(tab[[col]])
  }
  header <- paste0("| ", paste(headers, collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", length(cols)), collapse = " | "), " |")
  rows <- apply(tab, 1L, function(row) {
    paste0("| ", paste(row, collapse = " | "), " |")
  })
  paste(c(header, sep, rows), collapse = "\n")
}

.extreme_seed_range_label <- function(seeds) {
  seeds <- sort(unique(as.integer(seeds)))
  seeds <- seeds[is.finite(seeds)]
  if (length(seeds) == 0L) return("not recorded")
  if (length(seeds) > 2L && all(diff(seeds) == 1L)) {
    return(sprintf("%d:%d", min(seeds), max(seeds)))
  }
  paste(utils::head(seeds, 8L), collapse = ", ")
}

#' Summarize extreme-screening results in readable Markdown
#'
#' Creates a compact interpretation of an `extreme_surv_screen()` result:
#' apparent-screen leaders, best seed-search model, top seed rows, best rows
#' after seed de-duplication, combination-level stability, and failure notes.
#'
#' @param x An object returned by `extreme_surv_screen()`.
#' @param top_n Number of rows to include in each top-results section.
#' @param language Summary language, either `"bilingual"`, `"zh"`, or `"en"`.
#' @return A single Markdown string.
#' @export
summarize_extreme_screen_results <- function(x,
                                             top_n = 3L,
                                             language = c("bilingual", "en", "zh")) {
  stopifnot(inherits(x, "automlr_extreme_screen"))
  top_n <- max(1L, as.integer(top_n))
  language <- match.arg(language)

  if (identical(language, "bilingual")) {
    return(paste(c(
      summarize_extreme_screen_results(x, top_n = top_n, language = "en"),
      "",
      "---",
      "",
      summarize_extreme_screen_results(x, top_n = top_n, language = "zh")
    ), collapse = "\n"))
  }

  candidate_summary <- x$candidate_summary %||% data.frame()
  apparent <- x$combination_summary %||% data.frame()
  top_combinations <- x$top_combinations %||% data.frame()
  seed_search <- x$seed_search %||% data.frame()
  best <- x$best %||% data.frame()
  best_by_seed <- .extreme_best_by_seed(seed_search)
  failed_rows <- .extreme_failed_rows(seed_search)
  summary_by_combination <- .extreme_summary_by_combination(seed_search,
                                                            top_combinations)

  best_apparent <- if (nrow(apparent) > 0L && "apparent_cindex" %in% names(apparent)) {
    apparent[which.max(apparent$apparent_cindex), , drop = FALSE]
  } else {
    data.frame()
  }
  best_combo_summary <- if (nrow(summary_by_combination) > 0L) {
    summary_by_combination[1L, , drop = FALSE]
  } else {
    data.frame()
  }

  if (identical(language, "zh")) {
    lines <- c(
      "# \u6781\u9650\u7B5B\u9009\u7ED3\u679C\u603B\u7ED3",
      "",
      "## \u5206\u6790\u8303\u56F4",
      sprintf("- apparent \u521D\u7B5B\u5171\u8BC4\u4F30\u5019\u9009\u6A21\u578B variant\uFF1A%d \u4E2A\u3002",
              nrow(candidate_summary)),
      sprintf("- \u8FC7\u6EE4\u540E\u8FDB\u5165 apparent \u7EC4\u5408\u6392\u5E8F\u7684\u6A21\u578B/\u7EC4\u5408\uFF1A%d \u4E2A\u3002",
              nrow(apparent)),
      sprintf("- \u8FDB\u5165\u968F\u673A\u79CD\u5B50\u641C\u7D22\u7684 top \u7EC4\u5408\uFF1A%d \u4E2A\u3002",
              nrow(top_combinations)),
      sprintf("- \u968F\u673A\u79CD\u5B50\u641C\u7D22\u8BB0\u5F55\uFF1A%d \u884C\uFF0C\u79CD\u5B50\u8303\u56F4 %s\u3002",
              nrow(seed_search), .extreme_seed_range_label(x$settings$seeds)),
      sprintf("- \u6570\u636E\u5207\u5206\u6BD4\u4F8B\uFF1A%.0f%% \u8BAD\u7EC3\u96C6 / %.0f%% \u9A8C\u8BC1\u96C6\u3002",
              100 * as.numeric(x$settings$train_fraction %||% NA_real_),
              100 * (1 - as.numeric(x$settings$train_fraction %||% NA_real_))),
      sprintf("- apparent top-N \u7684\u6392\u5E8F\u6307\u6807\uFF1A`%s`\u3002",
              x$settings$rank_by %||% "not recorded"),
      sprintf("- risk-score \u6807\u51C6\u5DEE\u8FC7\u6EE4\u9608\u503C\uFF1A%s\u3002",
              x$settings$min_risk_sd %||% "not recorded"),
      "",
      "## Apparent \u521D\u7B5B\u7ED3\u679C",
      "\u8FD9\u4E00\u9636\u6BB5\u662F\u5728\u5B8C\u6574\u6570\u636E\u4E0A\u8BAD\u7EC3\u5E76\u5728\u540C\u4E00\u6279\u6837\u672C\u4E0A\u8BC4\u4F30\uFF0C\u9002\u5408\u89C2\u5BDF\u5F53\u524D\u6570\u636E\u96C6\u7684\u4E50\u89C2\u4E0A\u9650\uFF0C\u4F46\u4E0D\u80FD\u5F53\u4F5C\u5916\u90E8\u9A8C\u8BC1\u6027\u80FD\u3002",
      if (nrow(best_apparent) > 0L) {
        sprintf("- \u6700\u9AD8 apparent C-index\uFF1A`%s`\uFF0Capparent C-index \u4E3A %s\uFF0C\u5E73\u5747\u961F\u5217 C-index \u4E3A %s\uFF0C\u6700\u4F4E\u961F\u5217 C-index \u4E3A %s\u3002",
                best_apparent$combination_key[1L],
                .extreme_fmt(best_apparent$apparent_cindex[1L]),
                .extreme_fmt(best_apparent$cohort_cindex_mean[1L]),
                .extreme_fmt(best_apparent$cohort_cindex_min[1L]))
      } else {
        "- \u6700\u9AD8 apparent C-index\uFF1A\u6682\u65E0\u53EF\u7528\u7ED3\u679C\u3002"
      },
      "",
      .extreme_md_table(
        apparent,
        cols = c("stage1_rank", "combination_key", "n_models",
                 "apparent_cindex", "cohort_cindex_mean",
                 "cohort_cindex_min"),
        headers = c("\u6392\u540D", "\u6A21\u578B/\u7EC4\u5408", "\u6A21\u578B\u6570", "Apparent C",
                    "\u5E73\u5747\u961F\u5217 C", "\u6700\u4F4E\u961F\u5217 C"),
        max_rows = top_n
      ),
      "",
      "## \u968F\u673A\u79CD\u5B50\u641C\u7D22\u7ED3\u679C",
      if (nrow(best) > 0L) {
        c(
          sprintf("- \u9A8C\u8BC1\u96C6\u6700\u4F18\u8BB0\u5F55\uFF1Aseed `%s`\uFF0C\u7EC4\u5408 `%s`\u3002",
                  best$seed[1L], best$combination_key[1L]),
          sprintf("- \u8BAD\u7EC3\u96C6 C-index\uFF1A%s\uFF1B\u9A8C\u8BC1\u96C6 C-index\uFF1A%s\uFF1B\u9A8C\u8BC1\u96C6\u5E73\u5747\u961F\u5217 C-index\uFF1A%s\u3002",
                  .extreme_fmt(best$train_cindex[1L]),
                  .extreme_fmt(best$validation_cindex[1L]),
                  .extreme_fmt(best$validation_cohort_cindex_mean[1L])),
          sprintf("- \u8BE5\u7EC4\u5408\u5728 apparent \u521D\u7B5B\u4E2D\u6392\u540D\u7B2C %s\uFF0Capparent C-index \u4E3A %s\u3002",
                  best$stage1_rank[1L],
                  .extreme_fmt(best$stage1_rank_score[1L]))
        )
      } else {
        "- \u9A8C\u8BC1\u96C6\u6700\u4F18\u8BB0\u5F55\uFF1A\u6682\u65E0\u53EF\u7528\u7ED3\u679C\u3002"
      },
      "",
      "\u9A8C\u8BC1\u96C6 top \u8BB0\u5F55\uFF1A",
      "",
      .extreme_md_table(
        seed_search,
        cols = c("seed_search_rank", "seed", "combination_key",
                 "train_cindex", "validation_cindex",
                 "validation_cohort_cindex_mean"),
        headers = c("\u6392\u540D", "Seed", "\u6A21\u578B/\u7EC4\u5408", "\u8BAD\u7EC3 C",
                    "\u9A8C\u8BC1 C", "\u9A8C\u8BC1\u961F\u5217\u5E73\u5747 C"),
        max_rows = top_n
      ),
      "",
      "\u6BCF\u4E2A seed \u4EC5\u4FDD\u7559\u5176\u6700\u4F73\u7EC4\u5408\u540E\u7684 top \u7ED3\u679C\uFF1A",
      "",
      .extreme_md_table(
        best_by_seed,
        cols = c("seed", "combination_key", "train_cindex",
                 "validation_cindex", "validation_cohort_cindex_mean"),
        headers = c("Seed", "\u6A21\u578B/\u7EC4\u5408", "\u8BAD\u7EC3 C", "\u9A8C\u8BC1 C",
                    "\u9A8C\u8BC1\u961F\u5217\u5E73\u5747 C"),
        max_rows = top_n
      ),
      "",
      "## \u7EC4\u5408\u5C42\u9762\u7684\u7A33\u5B9A\u6027",
      if (nrow(best_combo_summary) > 0L) {
        sprintf("- \u6309\u9A8C\u8BC1\u96C6\u6700\u5927 C-index \u770B\uFF0C\u5F53\u524D\u6700\u4F18\u7EC4\u5408\u4E3A `%s`\uFF08\u6700\u5927 %s\uFF0C\u8DE8 seed \u5E73\u5747 %s\uFF0C\u4E2D\u4F4D\u6570 %s\uFF09\u3002",
                best_combo_summary$combination_key[1L],
                .extreme_fmt(best_combo_summary$validation_cindex_max[1L]),
                .extreme_fmt(best_combo_summary$validation_cindex_mean[1L]),
                .extreme_fmt(best_combo_summary$validation_cindex_median[1L]))
      } else {
        "- \u7EC4\u5408\u5C42\u9762\u7684\u7A33\u5B9A\u6027\uFF1A\u6682\u65E0\u53EF\u7528\u7ED3\u679C\u3002"
      },
      "",
      .extreme_md_table(
        summary_by_combination,
        cols = c("combination_key", "apparent_cindex",
                 "validation_cindex_mean", "validation_cindex_median",
                 "validation_cindex_max", "n_failed"),
        headers = c("\u6A21\u578B/\u7EC4\u5408", "Apparent C", "\u5E73\u5747\u9A8C\u8BC1 C",
                    "\u9A8C\u8BC1 C \u4E2D\u4F4D\u6570", "\u6700\u5927\u9A8C\u8BC1 C", "\u5931\u8D25\u884C\u6570"),
        max_rows = top_n
      ),
      "",
      "## \u89E3\u8BFB\u63D0\u9192",
      sprintf("- \u968F\u673A\u79CD\u5B50\u641C\u7D22\u5931\u8D25\u8BB0\u5F55\uFF1A%d \u884C\u3002", nrow(failed_rows)),
      if (nrow(failed_rows) > 0L && "errors" %in% names(failed_rows)) {
        sprintf("- \u6700\u5E38\u89C1\u5931\u8D25\u4FE1\u606F\uFF1A`%s`\u3002",
                names(sort(table(failed_rows$errors), decreasing = TRUE))[1L])
      } else {
        "- \u672C\u6B21\u6CA1\u6709\u8BB0\u5F55\u5230\u968F\u673A\u79CD\u5B50\u641C\u7D22\u5931\u8D25\u3002"
      },
      "- Apparent C-index \u548C\u9A8C\u8BC1\u96C6 C-index \u4E0D\u80FD\u76F4\u63A5\u4E92\u6362\uFF1A\u524D\u8005\u6765\u81EA\u5B8C\u6574\u6570\u636E\u7684\u62DF\u5408\u5185\u8BC4\u4F30\uFF0C\u540E\u8005\u6765\u81EA seed \u7279\u5F02\u6027\u7684\u9A8C\u8BC1\u96C6\u3002",
      "- \u5982\u679C\u67D0\u4E2A seed \u7684\u7ED3\u679C\u7279\u522B\u9AD8\uFF0C\u5EFA\u8BAE\u540C\u65F6\u67E5\u770B best-by-seed \u5206\u5E03\u548C\u7EC4\u5408\u5C42\u9762\u7684\u5E73\u5747/\u4E2D\u4F4D\u6570\u8868\u73B0\uFF0C\u518D\u5224\u65AD\u5B83\u662F\u5426\u7A33\u5065\u3002"
    )

    return(paste(lines, collapse = "\n"))
  }

  lines <- c(
    "# Extreme Screening Summary",
    "",
    "## Analysis Scope",
    sprintf("- Candidate variants evaluated in the apparent screen: %d.",
            nrow(candidate_summary)),
    sprintf("- Apparent model combinations retained after filtering: %d.",
            nrow(apparent)),
    sprintf("- Combinations carried into seed search: %d.",
            nrow(top_combinations)),
    sprintf("- Seed search rows: %d across seeds %s.",
            nrow(seed_search), .extreme_seed_range_label(x$settings$seeds)),
    sprintf("- Split: %.0f%% training / %.0f%% validation.",
            100 * as.numeric(x$settings$train_fraction %||% NA_real_),
            100 * (1 - as.numeric(x$settings$train_fraction %||% NA_real_))),
    sprintf("- Ranking criterion for apparent top-N: `%s`.",
            x$settings$rank_by %||% "not recorded"),
    sprintf("- Minimum risk-score SD filter: %s.",
            x$settings$min_risk_sd %||% "not recorded"),
    "",
    "## Apparent Screen",
    "The apparent screen fits and evaluates models on the full dataset. It is useful for upper-bound exploration, but it is optimistic and should not be interpreted as external validation.",
    if (nrow(best_apparent) > 0L) {
      sprintf("- Highest apparent C-index: `%s` with apparent C-index %s, mean cohort C-index %s, and minimum cohort C-index %s.",
              best_apparent$combination_key[1L],
              .extreme_fmt(best_apparent$apparent_cindex[1L]),
              .extreme_fmt(best_apparent$cohort_cindex_mean[1L]),
              .extreme_fmt(best_apparent$cohort_cindex_min[1L]))
    } else {
      "- Highest apparent C-index: not available."
    },
    "",
    .extreme_md_table(
      apparent,
      cols = c("stage1_rank", "combination_key", "n_models",
               "apparent_cindex", "cohort_cindex_mean",
               "cohort_cindex_min"),
      headers = c("Rank", "Combination", "N", "Apparent C",
                  "Mean cohort C", "Min cohort C"),
      max_rows = top_n
    ),
    "",
    "## Seed Search",
    if (nrow(best) > 0L) {
      c(
        sprintf("- Best validation row: seed `%s`, combination `%s`.",
                best$seed[1L], best$combination_key[1L]),
        sprintf("- Train C-index: %s; validation C-index: %s; validation mean cohort C-index: %s.",
                .extreme_fmt(best$train_cindex[1L]),
                .extreme_fmt(best$validation_cindex[1L]),
                .extreme_fmt(best$validation_cohort_cindex_mean[1L])),
        sprintf("- This combination was apparent rank %s with apparent C-index %s.",
                best$stage1_rank[1L],
                .extreme_fmt(best$stage1_rank_score[1L]))
      )
    } else {
      "- Best validation row: not available."
    },
    "",
    "Top seed-search rows:",
    "",
    .extreme_md_table(
      seed_search,
      cols = c("seed_search_rank", "seed", "combination_key",
               "train_cindex", "validation_cindex",
               "validation_cohort_cindex_mean"),
      headers = c("Rank", "Seed", "Combination", "Train C",
                  "Validation C", "Validation cohort mean C"),
      max_rows = top_n
    ),
    "",
    "Top seeds after keeping only the best combination per seed:",
    "",
    .extreme_md_table(
      best_by_seed,
      cols = c("seed", "combination_key", "train_cindex",
               "validation_cindex", "validation_cohort_cindex_mean"),
      headers = c("Seed", "Combination", "Train C", "Validation C",
                  "Validation cohort mean C"),
      max_rows = top_n
    ),
    "",
    "## Combination-Level Stability",
    if (nrow(best_combo_summary) > 0L) {
      sprintf("- Best combination by maximum validation C-index: `%s` (max %s, mean %s, median %s across seeds).",
              best_combo_summary$combination_key[1L],
              .extreme_fmt(best_combo_summary$validation_cindex_max[1L]),
              .extreme_fmt(best_combo_summary$validation_cindex_mean[1L]),
              .extreme_fmt(best_combo_summary$validation_cindex_median[1L]))
    } else {
      "- Combination-level stability: not available."
    },
    "",
    .extreme_md_table(
      summary_by_combination,
      cols = c("combination_key", "apparent_cindex",
               "validation_cindex_mean", "validation_cindex_median",
               "validation_cindex_max", "n_failed"),
      headers = c("Combination", "Apparent C", "Mean validation C",
                  "Median validation C", "Max validation C", "Failed rows"),
      max_rows = top_n
    ),
    "",
    "## Interpretation Notes",
    sprintf("- Failed seed-search rows: %d.", nrow(failed_rows)),
    if (nrow(failed_rows) > 0L && "errors" %in% names(failed_rows)) {
      sprintf("- Most common failure message: `%s`.",
              names(sort(table(failed_rows$errors), decreasing = TRUE))[1L])
    } else {
    "- No seed-search failures were recorded."
    },
    "- Apparent performance and validation performance are not directly interchangeable: apparent C-index is computed on the full fitted dataset, while validation C-index is computed on smaller seed-specific validation splits.",
    "- A high best seed can indicate a favorable split; inspect the best-by-seed distribution and combination-level summary before treating a single seed as robust.",
    "- Dense audit figures may wrap or abbreviate long model-combination labels. Use the complete CSV tables for exact model names and exact C-index values.",
    "- The top seed-search row plot uses a local C-index scale to make small validation differences visible; read the printed bar-end labels or `seed_search_top_rows.csv` for exact values."
  )

  paste(lines, collapse = "\n")
}

#' Export extreme-screening tables and publication-style audit figures
#'
#' Writes the complete apparent C-index table, apparent top-N table, seed-search
#' table, best rows, failure diagnostics, summary CSVs, a Markdown summary
#' report, and a Morandi-toned audit figure set for an object returned by
#' `extreme_surv_screen()`.
#'
#' @param x An object returned by `extreme_surv_screen()`.
#' @param output_dir Directory to write tables, figures, and the RDS object.
#' @param formats Figure formats. Any subset of `"png"` and `"pdf"`.
#' @param top_n Number of apparent top combinations to emphasize in figures.
#' @param top_seed_rows Number of seed-search rows to show in ranked-row
#'   figures.
#' @param dpi PNG resolution.
#' @param summary_language Language used in `summary_report.md`, either
#'   `"bilingual"`, `"zh"`, or `"en"`.
#' @return A list with written table and figure paths.
#' @export
export_extreme_screen_results <- function(x,
                                          output_dir,
                                          formats = c("png", "pdf"),
                                          top_n = 10L,
                                          top_seed_rows = 30L,
                                          dpi = 300L,
                                          summary_language = c("bilingual", "en", "zh")) {
  stopifnot(inherits(x, "automlr_extreme_screen"))
  formats <- match.arg(formats, c("png", "pdf"), several.ok = TRUE)
  top_n <- max(1L, as.integer(top_n))
  top_seed_rows <- max(1L, as.integer(top_seed_rows))
  summary_language <- match.arg(summary_language)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  table_dir <- file.path(output_dir, "tables")
  figure_dir <- file.path(output_dir, "figures")
  object_dir <- file.path(output_dir, "objects")
  dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(object_dir, showWarnings = FALSE, recursive = TRUE)

  candidate_summary <- x$candidate_summary %||% data.frame()
  apparent <- x$combination_summary %||% data.frame()
  top_combinations <- utils::head(x$top_combinations %||% apparent, top_n)
  seed_search <- x$seed_search %||% data.frame()
  best <- x$best %||% data.frame()
  best_by_seed <- .extreme_best_by_seed(seed_search)
  failed_rows <- .extreme_failed_rows(seed_search)
  summary_by_combination <- .extreme_summary_by_combination(seed_search,
                                                            top_combinations)

  tables <- c(
    candidate_summary = file.path(table_dir, "candidate_summary.csv"),
    complete_apparent_cindex_results = file.path(table_dir, "complete_apparent_cindex_results.csv"),
    apparent_cindex_top_for_seed_search = file.path(table_dir, "apparent_cindex_top_for_seed_search.csv"),
    seed_search = file.path(table_dir, "seed_search.csv"),
    best = file.path(table_dir, "best.csv"),
    best_by_seed = file.path(table_dir, "best_by_seed.csv"),
    best_by_seed_top3 = file.path(table_dir, "best_by_seed_top3.csv"),
    seed_search_top_rows = file.path(table_dir, "seed_search_top_rows.csv"),
    seed_search_summary_by_combination = file.path(table_dir, "seed_search_summary_by_combination.csv"),
    failed_seed_search_rows = file.path(table_dir, "failed_seed_search_rows.csv")
  )
  utils::write.csv(candidate_summary, tables["candidate_summary"], row.names = FALSE)
  utils::write.csv(apparent, tables["complete_apparent_cindex_results"],
                   row.names = FALSE)
  utils::write.csv(top_combinations, tables["apparent_cindex_top_for_seed_search"],
                   row.names = FALSE)
  utils::write.csv(seed_search, tables["seed_search"], row.names = FALSE)
  utils::write.csv(best, tables["best"], row.names = FALSE)
  utils::write.csv(best_by_seed, tables["best_by_seed"], row.names = FALSE)
  utils::write.csv(utils::head(best_by_seed, 3L), tables["best_by_seed_top3"],
                   row.names = FALSE)
  utils::write.csv(utils::head(seed_search, top_seed_rows),
                   tables["seed_search_top_rows"], row.names = FALSE)
  utils::write.csv(summary_by_combination,
                   tables["seed_search_summary_by_combination"], row.names = FALSE)
  utils::write.csv(failed_rows, tables["failed_seed_search_rows"],
                   row.names = FALSE)
  saveRDS(x, file.path(object_dir, "extreme_screen_result.rds"))

  note_file <- file.path(output_dir, "run_summary.txt")
  summary_lines <- c(
    sprintf("apparent_performance_note: %s", x$notes$apparent_performance %||% ""),
    sprintf("seed_search_note: %s", x$notes$seed_search %||% ""),
    sprintf("n_candidates: %d", nrow(candidate_summary)),
    sprintf("n_apparent_combinations: %d", nrow(apparent)),
    sprintf("n_top_combinations: %d", nrow(top_combinations)),
    sprintf("n_seed_search_rows: %d", nrow(seed_search)),
    sprintf("n_failed_seed_search_rows: %d", nrow(failed_rows)),
    sprintf("rank_by: %s", x$settings$rank_by %||% ""),
    sprintf("min_risk_sd: %s", x$settings$min_risk_sd %||% "")
  )
  if (nrow(best) > 0L) {
    summary_lines <- c(summary_lines,
                       sprintf("best_seed: %s", best$seed[1L]),
                       sprintf("best_combination: %s", best$combination_key[1L]),
                       sprintf("best_train_cindex: %.6f", best$train_cindex[1L]),
                       sprintf("best_validation_cindex: %.6f",
                               best$validation_cindex[1L]),
                       sprintf("best_validation_cohort_cindex_mean: %.6f",
                               best$validation_cohort_cindex_mean[1L]))
  }
  writeLines(summary_lines, note_file)
  summary_report <- file.path(output_dir, "summary_report.md")
  writeLines(summarize_extreme_screen_results(x,
                                              top_n = min(5L, top_n),
                                              language = summary_language),
             summary_report)

  figures <- character(0)
  if (nrow(top_combinations) > 0L) {
    figures <- c(figures, .extreme_write_figure(
      "fig1_apparent_top_cindex", figure_dir, formats,
      function() .plot_extreme_apparent_top(top_combinations, top_n = top_n),
      width = 9.5, height = max(5, 1.6 + 0.36 * nrow(top_combinations)),
      dpi = dpi
    ))
  }
  if (nrow(seed_search) > 0L && nrow(top_combinations) > 0L) {
    figures <- c(figures, .extreme_write_figure(
      "fig2_seed_validation_distribution", figure_dir, formats,
      function() .plot_extreme_validation_distribution(seed_search, top_combinations),
      width = 11.2,
      height = max(5.6, 1.7 + 0.42 * nrow(top_combinations)),
      dpi = dpi
    ))
    figures <- c(figures, .extreme_write_figure(
      "fig3_seed_combination_heatmap", figure_dir, formats,
      function() .plot_extreme_seed_heatmap(seed_search, top_combinations),
      width = 11.0, height = 7.0, dpi = dpi
    ))
    figures <- c(figures, .extreme_write_figure(
      "fig5_top_seed_search_rows", figure_dir, formats,
      function() .plot_extreme_top_seed_rows(seed_search, top_rows = top_seed_rows),
      width = 11.8, height = max(7.0, 1.7 + 0.28 * top_seed_rows), dpi = dpi
    ))
    figures <- c(figures, .extreme_write_figure(
      "fig6_apparent_vs_validation", figure_dir, formats,
      function() .plot_extreme_apparent_vs_validation(summary_by_combination),
      width = 7.2, height = 6.2, dpi = dpi
    ))
    figures <- c(figures, .extreme_write_figure(
      "fig7_top_seed_cohort_heatmap", figure_dir, formats,
      function() .plot_extreme_top_cohort_heatmap(seed_search,
                                                  top_rows = min(20L, top_seed_rows)),
      width = 10.5, height = 7.6, dpi = dpi
    ))
  }
  if (nrow(best_by_seed) > 0L) {
    figures <- c(figures, .extreme_write_figure(
      "fig4_best_validation_by_seed", figure_dir, formats,
      function() .plot_extreme_best_by_seed(best_by_seed, top_n = 3L),
      width = 8.2, height = 5.6, dpi = dpi
    ))
  }

  structure(
    list(
      output_dir = output_dir,
      tables = tables,
      figures = figures,
      object = file.path(object_dir, "extreme_screen_result.rds"),
      summary = note_file,
      summary_report = summary_report
    ),
    class = "automlr_extreme_export"
  )
}
