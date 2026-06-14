.automlr_label_cex <- function(labels, base = 0.72, min_cex = 0.45,
                               max_cex = 0.85) {
  labels <- as.character(labels)
  if (length(labels) == 0L) return(base)
  longest <- max(nchar(labels, type = "width"), na.rm = TRUE)
  crowding <- length(labels)
  cex <- base
  if (longest > 24L) cex <- cex * 24 / longest
  if (crowding > 18L) cex <- cex * sqrt(18 / crowding)
  max(min_cex, min(max_cex, cex))
}

.automlr_left_margin <- function(labels, base = 4.8, per_char = 0.18,
                                 max_margin = 16) {
  labels <- as.character(labels)
  if (length(labels) == 0L) return(base)
  longest <- max(nchar(labels, type = "width"), na.rm = TRUE)
  min(max_margin, max(base, 1.8 + per_char * longest))
}

.automlr_label_wrap <- function(labels, width = 24L) {
  labels <- as.character(labels)
  vapply(labels, function(label) {
    label <- gsub("+", " + ", label, fixed = TRUE)
    wrapped <- strwrap(label, width = width)
    if (length(wrapped) == 0L) "" else paste(wrapped, collapse = "\n")
  }, character(1))
}

.automlr_panel_names <- function(cohorts, overall = "Overall",
                                 all_label = "All") {
  cohorts <- as.character(cohorts)
  cohorts <- cohorts[!is.na(cohorts) & nzchar(cohorts)]
  if (length(cohorts) == 0L) return(overall)
  cohorts <- unique(cohorts)
  if (length(cohorts) == 1L) {
    if (identical(cohorts, all_label)) overall else cohorts
  } else {
    c(overall, cohorts)
  }
}

.automlr_panel_data <- function(data, groups, panel, overall = "Overall") {
  if (identical(panel, overall)) data else data[groups == panel, , drop = FALSE]
}

.automlr_point_cex <- function(n, base = 0.78, min_cex = 0.28,
                               max_cex = 0.85, ref_n = 120L) {
  n <- suppressWarnings(as.numeric(n)[1L])
  if (!is.finite(n) || n <= 0) return(base)
  max(min_cex, min(max_cex, base * sqrt(ref_n / max(n, ref_n))))
}

.automlr_legend_cex <- function(labels, base = 0.72, min_cex = 0.48,
                                max_cex = 0.78) {
  labels <- as.character(labels)
  if (length(labels) == 0L) return(base)
  longest <- max(nchar(labels, type = "width"), na.rm = TRUE)
  cex <- base
  if (length(labels) > 4L) cex <- cex * sqrt(4 / length(labels))
  if (longest > 24L) cex <- cex * 24 / longest
  max(min_cex, min(max_cex, cex))
}

.automlr_legend_position <- function(x, y, preferred = "topright") {
  x <- as.numeric(x)
  y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 2L) return(preferred)
  x <- x[ok]
  y <- y[ok]
  xr <- range(x)
  yr <- range(y)
  if (!all(is.finite(c(xr, yr))) || diff(xr) == 0 || diff(yr) == 0) {
    return(preferred)
  }
  xmid <- mean(xr)
  ymid <- mean(yr)
  scores <- c(
    topleft = sum(x <= xmid & y >= ymid),
    topright = sum(x >= xmid & y >= ymid),
    bottomleft = sum(x <= xmid & y <= ymid),
    bottomright = sum(x >= xmid & y <= ymid)
  )
  names(scores)[which.min(scores)]
}

.automlr_metric_limits <- function(values, default = c(0, 1),
                                   lower_bound = -Inf, upper_bound = Inf,
                                   pad_frac = 0.08, min_span = 0.05,
                                   include = NULL) {
  if (!is.finite(min_span) || min_span <= 0) min_span <- 0.05
  vals <- as.numeric(c(values, include))
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) return(default)
  rng <- range(vals)
  if (!is.finite(diff(rng)) || diff(rng) == 0) {
    center <- rng[1L]
    half <- min_span / 2
    rng <- c(center - half, center + half)
  }
  span <- diff(rng)
  if (span < min_span) {
    center <- mean(rng)
    rng <- c(center - min_span / 2, center + min_span / 2)
    span <- diff(rng)
  }
  pad <- span * pad_frac
  out <- rng + c(-pad, pad)
  out[1L] <- max(out[1L], lower_bound)
  out[2L] <- min(out[2L], upper_bound)
  if (!is.finite(diff(out)) || diff(out) <= 0) {
    out <- default
  }
  out
}

.automlr_metric_palette <- function(n = 100L) {
  grDevices::colorRampPalette(c("#F7F1EA", "#DECBB7", "#A8B7A1",
                                "#6F9A8D", "#3E6C5A"))(n)
}

.automlr_color_index <- function(values, limits, n = 100L) {
  idx <- round((values - limits[1L]) / diff(limits) * (n - 1L)) + 1L
  idx <- pmax(1L, pmin(n, idx))
  idx[!is.finite(values)] <- NA_integer_
  idx
}

.automlr_drop_empty_metric_rows <- function(mat) {
  if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) return(mat)
  keep <- rowSums(is.finite(mat)) > 0L
  mat[keep, , drop = FALSE]
}

.automlr_draw_metric_legend <- function(limits, palette, title,
                                        x, y0, y1, width = 0.18,
                                        cex = 0.62) {
  yy <- seq(y0, y1, length.out = length(palette) + 1L)
  for (i in seq_along(palette)) {
    graphics::rect(x, yy[i], x + width, yy[i + 1L],
                   col = palette[i], border = NA, xpd = TRUE)
  }
  graphics::rect(x, y0, x + width, y1, border = "#666666",
                 col = NA, xpd = TRUE)
  graphics::text(x + width * 1.45, c(y0, y1),
                 labels = .fmt_num(limits, 3L), adj = 0, cex = cex,
                 xpd = TRUE)
  graphics::text(x, y1 + 0.35, labels = title, adj = 0,
                 cex = cex + 0.05, xpd = TRUE)
}

.automlr_hist_breaks <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 2L) return("Sturges")
  br <- graphics::hist(x, plot = FALSE, breaks = "FD")$breaks
  if (length(br) < 5L) br <- graphics::hist(x, plot = FALSE, breaks = "Sturges")$breaks
  if (length(br) > 36L) br <- pretty(range(x), n = 24L)
  br
}
