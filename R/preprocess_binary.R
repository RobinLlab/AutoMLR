.binary_clean_matrix <- function(X) {
  X <- .matrix_with_feature_names(X)
  X[!is.finite(X)] <- NA_real_
  X
}

.binary_preprocess_fit <- function(X, params = binarymlr_parameters()) {
  original_names <- colnames(as.matrix(X))
  X <- .binary_clean_matrix(X)
  feature_names <- colnames(X)
  missing_fraction <- colMeans(is.na(X))
  missing_cutoff <- params$missing_fraction_cutoff %||% 1
  keep_missing <- missing_fraction <= missing_cutoff
  impute_values <- vapply(seq_len(ncol(X)), function(j) {
    med <- stats::median(X[, j], na.rm = TRUE)
    if (is.finite(med)) med else 0
  }, numeric(1))
  for (j in seq_len(ncol(X))) {
    idx <- is.na(X[, j])
    if (any(idx)) X[idx, j] <- impute_values[j]
  }
  variances <- vapply(seq_len(ncol(X)), function(j) {
    stats::var(X[, j], na.rm = TRUE)
  }, numeric(1))
  variances[!is.finite(variances)] <- 0
  keep_variance <- variances > 0
  if (isTRUE(params$screen_by_variance %||% FALSE)) {
    cutoff <- as.numeric(params$variance_quantile_cutoff %||% 0)
    if (cutoff > 0 && any(keep_variance)) {
      q <- stats::quantile(variances[keep_variance], probs = cutoff,
                           na.rm = TRUE, type = 8)
      keep_variance <- keep_variance & variances >= as.numeric(q)
    }
  }
  keep <- keep_missing & keep_variance
  if (!any(keep)) {
    stop("No features remain after missingness / variance preprocessing.",
         call. = FALSE)
  }
  X <- X[, keep, drop = FALSE]
  center <- rep(0, ncol(X))
  scale <- rep(1, ncol(X))
  names(center) <- names(scale) <- colnames(X)
  if (isTRUE(params$standardize_features %||% FALSE)) {
    center <- colMeans(X, na.rm = TRUE)
    scale <- apply(X, 2L, stats::sd, na.rm = TRUE)
    scale[!is.finite(scale) | scale == 0] <- 1
    X <- sweep(sweep(X, 2L, center, FUN = "-"), 2L, scale, FUN = "/")
  }
  audit <- data.frame(
    original_feature = original_names %||% feature_names,
    feature = feature_names,
    missing_fraction = missing_fraction,
    impute_value = impute_values,
    variance = variances,
    kept_missing = keep_missing,
    kept_variance = keep_variance,
    kept = keep,
    stringsAsFactors = FALSE
  )
  list(
    X = X,
    audit = audit,
    preprocessor = list(
      original_feature_names = original_names %||% feature_names,
      feature_names = feature_names,
      kept_features = feature_names[keep],
      impute_values = impute_values,
      center = center,
      scale = scale,
      standardize = isTRUE(params$standardize_features %||% FALSE),
      missing_fraction_cutoff = missing_cutoff,
      variance_quantile_cutoff = params$variance_quantile_cutoff %||% 0
    )
  )
}

.binary_preprocess_apply <- function(X, preprocessor) {
  if (is.null(preprocessor)) return(.matrix_with_feature_names(X))
  X <- as.matrix(X)
  if (is.null(colnames(X)) && ncol(X) == length(preprocessor$feature_names)) {
    colnames(X) <- preprocessor$feature_names
  }
  X <- .binary_clean_matrix(X)
  missing <- setdiff(preprocessor$kept_features, colnames(X))
  if (length(missing) > 0L) {
    stop(sprintf("`newX` is missing required feature(s): %s",
                 paste(utils::head(missing, 10L), collapse = ", ")),
         call. = FALSE)
  }
  X <- X[, preprocessor$kept_features, drop = FALSE]
  impute <- preprocessor$impute_values[preprocessor$kept_features]
  for (j in seq_len(ncol(X))) {
    idx <- is.na(X[, j])
    if (any(idx)) X[idx, j] <- impute[j]
  }
  if (isTRUE(preprocessor$standardize)) {
    X <- sweep(sweep(X, 2L, preprocessor$center[colnames(X)], FUN = "-"),
               2L, preprocessor$scale[colnames(X)], FUN = "/")
  }
  X
}
