.binary_df <- function(X, y = NULL) {
  X <- .matrix_with_feature_names(X)
  df <- as.data.frame(X, check.names = FALSE)
  if (!is.null(y)) df$.outcome <- as.integer(y)
  df
}

.binary_formula <- function(X) {
  stats::as.formula(sprintf(".outcome ~ %s",
                            paste(.feature_names(X), collapse = " + ")))
}

.binary_safe_prob <- function(prob) {
  prob <- as.numeric(prob)
  prob[!is.finite(prob)] <- NA_real_
  pmin(pmax(prob, 1e-8), 1 - 1e-8)
}

.binary_y_factor <- function(y) {
  factor(ifelse(as.integer(y) == 1L, "pos", "neg"), levels = c("neg", "pos"))
}

# ---- Logistic regression ---------------------------------------------------
.fit_glm_logit <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  df <- .binary_df(X, y)
  stats::glm(.binary_formula(X), data = df, family = stats::binomial(),
             control = stats::glm.control(maxit = 50))
}

.predict_glm_logit <- function(model, X_new) {
  .binary_safe_prob(stats::predict(model, newdata = .binary_df(X_new),
                                   type = "response"))
}

.grid_glm_logit <- function(params) {
  data.frame(.default = TRUE)
}

.fit_stepwise_logit <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  df <- .binary_df(X, y)
  full <- stats::glm(.binary_formula(X), data = df, family = stats::binomial(),
                     control = stats::glm.control(maxit = 50))
  stats::step(full, direction = hparam$direction %||% "both", trace = 0)
}

.grid_stepwise_logit <- function(params) {
  data.frame(direction = "both", stringsAsFactors = FALSE)
}

# ---- Penalized logistic regression via glmnet ------------------------------
.fit_glmnet_bin <- function(X, y, hparam, alpha) {
  requireNamespace("glmnet", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  y <- as.integer(y)
  class_counts <- table(y)
  nfolds <- min(10L, max(3L, min(nrow(X) - 1L, min(class_counts))))
  fit <- glmnet::cv.glmnet(
    x = X, y = y, family = "binomial", alpha = alpha,
    nfolds = nfolds, standardize = TRUE, type.measure = "auc"
  )
  list(fit = fit, lambda = hparam$lambda %||% "lambda.min")
}

.predict_glmnet_bin <- function(model, X_new) {
  if (inherits(model, "cv.glmnet")) {
    return(.binary_safe_prob(stats::predict(model, newx = as.matrix(X_new),
                                            s = "lambda.min",
                                            type = "response")))
  }
  .binary_safe_prob(stats::predict(model$fit, newx = as.matrix(X_new),
                                   s = model$lambda, type = "response"))
}

.grid_glmnet_bin <- function(alpha) {
  data.frame(alpha = alpha, lambda = c("lambda.min", "lambda.1se"),
             stringsAsFactors = FALSE)
}

.fit_lasso_logit <- function(X, y, hparam) {
  .fit_glmnet_bin(X, y, hparam, alpha = 1)
}
.fit_ridge_logit <- function(X, y, hparam) {
  .fit_glmnet_bin(X, y, hparam, alpha = 0)
}
.fit_enet_logit <- function(X, y, hparam) {
  .fit_glmnet_bin(X, y, hparam, alpha = as.numeric(hparam$alpha %||% 0.5))
}
.grid_lasso_logit <- function(params) .grid_glmnet_bin(alpha = 1)
.grid_ridge_logit <- function(params) .grid_glmnet_bin(alpha = 0)
.grid_enet_logit <- function(params) {
  expand.grid(alpha = c(0.25, 0.5, 0.75),
              lambda = "lambda.min",
              stringsAsFactors = FALSE)
}

# ---- GBM Bernoulli ---------------------------------------------------------
.fit_gbm_bin <- function(X, y, hparam) {
  requireNamespace("gbm", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- .binary_df(X, y)
  gbm::gbm(
    .binary_formula(X),
    distribution = "bernoulli",
    data = df,
    n.trees = as.integer(hparam$n.trees %||% 50L),
    interaction.depth = as.integer(hparam$interaction.depth %||% 1L),
    shrinkage = as.numeric(hparam$shrinkage %||% 0.05),
    n.minobsinnode = as.integer(hparam$n.minobsinnode %||% 5L),
    bag.fraction = as.numeric(hparam$bag.fraction %||% 0.8),
    train.fraction = 1,
    keep.data = FALSE,
    verbose = FALSE
  )
}

.predict_gbm_bin <- function(model, X_new) {
  n.trees <- model$n.trees %||% length(model$trees)
  .binary_safe_prob(stats::predict(model, newdata = .binary_df(X_new),
                                   n.trees = n.trees, type = "response"))
}

.grid_gbm_bin <- function(params) {
  expand.grid(n.trees = c(50L, 100L),
              interaction.depth = c(1L, 2L),
              shrinkage = 0.05,
              n.minobsinnode = 5L,
              bag.fraction = 0.8)
}

# ---- Random forest classification -----------------------------------------
.fit_rf_bin <- function(X, y, hparam) {
  requireNamespace("randomForestSRC", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- as.data.frame(X, check.names = FALSE)
  df$.outcome <- .binary_y_factor(y)
  randomForestSRC::rfsrc(
    .outcome ~ .,
    data = df,
    ntree = as.integer(hparam$ntree %||% 100L),
    nodesize = as.integer(hparam$nodesize %||% 5L),
    forest = TRUE,
    seed = 1L
  )
}

.predict_rf_bin <- function(model, X_new) {
  pred <- stats::predict(model, newdata = .binary_df(X_new))
  prob <- pred$predicted
  if (is.matrix(prob) && "pos" %in% colnames(prob)) {
    return(.binary_safe_prob(prob[, "pos"]))
  }
  cls <- pred$class %||% pred$predicted
  .binary_safe_prob(as.numeric(cls == "pos"))
}

.grid_rf_bin <- function(params) {
  data.frame(ntree = c(100L, 200L), nodesize = 5L)
}

# ---- PCA logistic regression ----------------------------------------------
.fit_pca_logit <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  ncomp <- min(as.integer(hparam$ncomp %||% 2L), ncol(X), max(1L, nrow(X) - 2L))
  pr <- stats::prcomp(X, center = TRUE, scale. = FALSE)
  scores <- as.data.frame(pr$x[, seq_len(ncomp), drop = FALSE])
  scores$.outcome <- as.integer(y)
  fit <- stats::glm(.outcome ~ ., data = scores, family = stats::binomial(),
                    control = stats::glm.control(maxit = 50))
  list(pca = pr, fit = fit, ncomp = ncomp, feature_names = colnames(X))
}

.predict_pca_logit <- function(model, X_new) {
  X_new <- .matrix_with_feature_names(X_new)
  colnames(X_new) <- model$feature_names
  scores <- as.data.frame(stats::predict(model$pca, newdata = X_new)[,
    seq_len(model$ncomp), drop = FALSE])
  .binary_safe_prob(stats::predict(model$fit, newdata = scores,
                                   type = "response"))
}

.grid_pca_logit <- function(params) {
  data.frame(ncomp = c(2L, 3L))
}

# ---- Gaussian naive Bayes --------------------------------------------------
.fit_gaussian_nb <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  y <- as.integer(y)
  levels <- c(0L, 1L)
  priors <- vapply(levels, function(cls) mean(y == cls), numeric(1))
  means <- sds <- matrix(NA_real_, nrow = length(levels), ncol = ncol(X),
                         dimnames = list(as.character(levels), colnames(X)))
  for (cls in levels) {
    sub <- X[y == cls, , drop = FALSE]
    means[as.character(cls), ] <- colMeans(sub, na.rm = TRUE)
    sds[as.character(cls), ] <- apply(sub, 2L, stats::sd, na.rm = TRUE)
  }
  sds[!is.finite(sds) | sds < 1e-6] <- 1e-6
  list(priors = priors, means = means, sds = sds, feature_names = colnames(X))
}

.predict_gaussian_nb <- function(model, X_new) {
  X_new <- .matrix_with_feature_names(X_new)
  colnames(X_new) <- model$feature_names
  logdens <- vapply(c("0", "1"), function(cls) {
    centered <- sweep(X_new, 2L, model$means[cls, ], FUN = "-")
    sd_mat <- matrix(rep(model$sds[cls, ], each = nrow(X_new)),
                     nrow = nrow(X_new))
    dens <- stats::dnorm(centered, mean = 0, sd = sd_mat, log = TRUE)
    log(model$priors[as.integer(cls) + 1L]) + rowSums(dens)
  }, numeric(nrow(X_new)))
  maxlog <- apply(logdens, 1L, max)
  expdens <- exp(logdens - maxlog)
  .binary_safe_prob(expdens[, "1"] / rowSums(expdens))
}

.grid_gaussian_nb <- function(params) {
  data.frame(.default = TRUE)
}

.binary_registry <- list(
  lasso_logit = list(
    key = "lasso_logit", label = "Lasso Logistic",
    family = "penalized_logistic", package = "glmnet",
    fit = .fit_lasso_logit, predict = .predict_glmnet_bin,
    grid = .grid_lasso_logit
  ),
  ridge_logit = list(
    key = "ridge_logit", label = "Ridge Logistic",
    family = "penalized_logistic", package = "glmnet",
    fit = .fit_ridge_logit, predict = .predict_glmnet_bin,
    grid = .grid_ridge_logit
  ),
  enet_logit = list(
    key = "enet_logit", label = "Elastic Net Logistic",
    family = "penalized_logistic", package = "glmnet",
    fit = .fit_enet_logit, predict = .predict_glmnet_bin,
    grid = .grid_enet_logit
  ),
  glm_logit = list(
    key = "glm_logit", label = "Logistic Regression",
    family = "classic_logistic", package = "stats",
    fit = .fit_glm_logit, predict = .predict_glm_logit,
    grid = .grid_glm_logit
  ),
  stepwise_logit = list(
    key = "stepwise_logit", label = "Stepwise Logistic",
    family = "classic_logistic", package = "stats",
    fit = .fit_stepwise_logit, predict = .predict_glm_logit,
    grid = .grid_stepwise_logit
  ),
  gbm_bin = list(
    key = "gbm_bin", label = "GBM Bernoulli",
    family = "tree_boosting", package = "gbm",
    fit = .fit_gbm_bin, predict = .predict_gbm_bin,
    grid = .grid_gbm_bin
  ),
  rf_bin = list(
    key = "rf_bin", label = "Random Forest",
    family = "tree_ensemble", package = "randomForestSRC",
    fit = .fit_rf_bin, predict = .predict_rf_bin,
    grid = .grid_rf_bin
  ),
  pca_logit = list(
    key = "pca_logit", label = "PCA Logistic",
    family = "dim_reduced_logistic", package = "stats",
    fit = .fit_pca_logit, predict = .predict_pca_logit,
    grid = .grid_pca_logit
  ),
  gaussian_nb = list(
    key = "gaussian_nb", label = "Gaussian Naive Bayes",
    family = "bayesian", package = "stats",
    fit = .fit_gaussian_nb, predict = .predict_gaussian_nb,
    grid = .grid_gaussian_nb
  )
)

#' Return the binary-classification algorithm registry.
#' @return A named list of algorithm specs.
#' @export
get_binary_registry <- function() {
  .binary_registry
}

#' List supported binary-classification algorithms.
#' @return Character vector of algorithm keys.
#' @export
list_binary_algorithms <- function() {
  names(.binary_registry)
}
