#' @importFrom stats complete.cases median sd var
#' @importFrom utils head tail flush.console
NULL

#' NULL-coalescing helper.
#' @noRd
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) return(y)
  if (length(x) == 1 && is.na(x)) return(y)
  x
}

#' Derive a reproducible integer seed from a base seed + identifier.
#' Used wherever a model-specific or fold-specific RNG state is needed.
#' @noRd
derive_seed <- function(base_seed, identifier = "", purpose = "") {
  if (requireNamespace("digest", quietly = TRUE)) {
    hash_val <- digest::digest(paste(base_seed, identifier, purpose), algo = "crc32")
    hash_int <- sum(utf8ToInt(hash_val) * seq_along(utf8ToInt(hash_val)))
    return((as.integer(base_seed) + hash_int) %% 2147483647L)
  }
  char_sum <- sum(utf8ToInt(paste(base_seed, identifier, purpose, sep = "_")))
  (as.integer(base_seed) + char_sum) %% 2147483647L
}
