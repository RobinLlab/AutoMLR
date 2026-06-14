.automlr_core_packages <- c("stats", "graphics", "grDevices", "utils", "survival")

.automlr_optional_feature_specs <- list(
  deterministic_seed_hash = list(
    label = "Deterministic hash-based seed derivation",
    packages = "digest",
    impact = "Falls back to an internal character-sum seed derivation."
  ),
  file_logging = list(
    label = "File logging",
    packages = "log4r",
    impact = "initialize_auto_logging() returns NULL and console messages still work."
  ),
  parallel_backend = list(
    label = "Parallel resampling backend",
    packages = c("future", "future.apply"),
    impact = "start_parallel() is disabled and model evaluation runs sequentially."
  ),
  time_dependent_roc = list(
    label = "Time-dependent ROC diagnostics",
    packages = "timeROC",
    impact = "Time-dependent ROC tables and figures are skipped."
  )
)

.automlr_package_available <- function(package) {
  vapply(package, requireNamespace, logical(1), quietly = TRUE)
}

.algorithm_required_packages <- function(algo_key, spec) {
  packages <- spec$packages %||% spec$package %||% character(0)
  if (identical(algo_key, "surv_svm")) {
    packages <- unique(c(packages, "quadprog"))
  }
  unique(packages[nzchar(packages)])
}

.registry_dependency_table <- function(registry, workflow) {
  rows <- lapply(names(registry), function(algo_key) {
    spec <- registry[[algo_key]]
    packages <- .algorithm_required_packages(algo_key, spec)
    installed <- .automlr_package_available(packages)
    missing <- packages[!installed]
    data.frame(
      workflow = workflow,
      algorithm = algo_key,
      label = spec$label %||% algo_key,
      family = spec$family %||% NA_character_,
      required_packages = paste(packages, collapse = ", "),
      available = length(missing) == 0L,
      missing_packages = paste(missing, collapse = ", "),
      install_command = if (length(missing) == 0L) "" else {
        sprintf("install.packages(c(%s))",
                paste(sprintf('"%s"', missing), collapse = ", "))
      },
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

.optional_feature_dependency_table <- function() {
  rows <- lapply(names(.automlr_optional_feature_specs), function(feature) {
    spec <- .automlr_optional_feature_specs[[feature]]
    packages <- spec$packages
    installed <- .automlr_package_available(packages)
    missing <- packages[!installed]
    data.frame(
      feature = feature,
      label = spec$label,
      required_packages = paste(packages, collapse = ", "),
      available = length(missing) == 0L,
      missing_packages = paste(missing, collapse = ", "),
      impact = spec$impact,
      install_command = if (length(missing) == 0L) "" else {
        sprintf("install.packages(c(%s))",
                paste(sprintf('"%s"', missing), collapse = ", "))
      },
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

#' Check optional AutoMLR model backends and feature dependencies.
#'
#' AutoMLR keeps heavyweight model engines in `Suggests` so the package can be
#' installed even when some optional modelling backends are unavailable. This
#' helper reports which model variants and optional features are currently
#' available in the user's R library and which packages would be needed to
#' enable the skipped pieces.
#'
#' @param workflow Character vector. Use `"all"` to check survival, binary,
#'   continuous, and ordinal workflows, or select any subset of
#'   `"survival"`, `"binary"`, `"continuous"`, and `"ordinal"`.
#' @return A list of class `"automlr_dependency_report"` with two data frames:
#'   `algorithms`, containing one row per algorithm registry entry, and
#'   `optional_features`, containing non-model optional capabilities such as
#'   logging, parallel execution, and time-dependent ROC diagnostics.
#' @export
check_automlr_dependencies <- function(workflow = "all") {
  workflow <- match.arg(
    workflow,
    choices = c("all", "survival", "binary", "continuous", "ordinal"),
    several.ok = TRUE
  )
  if ("all" %in% workflow) {
    workflow <- c("survival", "binary", "continuous", "ordinal")
  }
  workflow <- unique(workflow)
  registries <- list(
    survival = get_surv_registry(),
    binary = get_binary_registry(),
    continuous = get_continuous_registry(),
    ordinal = get_continuous_registry()
  )
  algorithm_tables <- lapply(workflow, function(one) {
    .registry_dependency_table(registries[[one]], one)
  })
  algorithms <- do.call(rbind, algorithm_tables)
  row.names(algorithms) <- NULL
  structure(
    list(
      algorithms = algorithms,
      optional_features = .optional_feature_dependency_table()
    ),
    class = "automlr_dependency_report"
  )
}

#' Print an AutoMLR dependency report.
#'
#' @param x An object returned by `check_automlr_dependencies()`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @method print automlr_dependency_report
#' @export
print.automlr_dependency_report <- function(x, ...) {
  alg <- x$algorithms
  feat <- x$optional_features
  missing_alg <- alg[!alg$available, , drop = FALSE]
  missing_feat <- feat[!feat$available, , drop = FALSE]
  cat("AutoMLR dependency report\n")
  cat(sprintf("- Algorithms available: %d/%d\n",
              sum(alg$available), nrow(alg)))
  cat(sprintf("- Optional features available: %d/%d\n",
              sum(feat$available), nrow(feat)))
  if (nrow(missing_alg) > 0L) {
    cat("\nModel backends that will be skipped until installed:\n")
    print(missing_alg[, c("workflow", "algorithm", "missing_packages",
                          "install_command"), drop = FALSE],
          row.names = FALSE)
  }
  if (nrow(missing_feat) > 0L) {
    cat("\nOptional features that will be skipped or degraded:\n")
    print(missing_feat[, c("feature", "missing_packages", "impact"),
                       drop = FALSE],
          row.names = FALSE)
  }
  invisible(x)
}
