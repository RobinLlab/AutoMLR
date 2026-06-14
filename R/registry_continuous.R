.continuous_df <- function(X, y = NULL) {
  X <- .matrix_with_feature_names(X)
  df <- as.data.frame(X, check.names = FALSE)
  if (!is.null(y)) df$.outcome <- as.numeric(y)
  df
}

.continuous_formula <- function(X) {
  stats::as.formula(sprintf(".outcome ~ %s",
                            paste(.feature_names(X), collapse = " + ")))
}

.fit_lm_reg <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  stats::lm(.continuous_formula(X), data = .continuous_df(X, y))
}

.predict_lm_reg <- function(model, X_new) {
  as.numeric(stats::predict(model, newdata = .continuous_df(X_new)))
}

.grid_lm_reg <- function(params) data.frame(.default = TRUE)

.fit_stepwise_lm <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  fit <- stats::lm(.continuous_formula(X), data = .continuous_df(X, y))
  stats::step(fit, direction = hparam$direction %||% "both", trace = 0)
}

.grid_stepwise_lm <- function(params) {
  data.frame(direction = "both", stringsAsFactors = FALSE)
}

.fit_glmnet_gaussian <- function(X, y, hparam, alpha) {
  requireNamespace("glmnet", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  y <- as.numeric(y)
  nfolds <- min(10L, max(3L, nrow(X) - 1L))
  fit <- glmnet::cv.glmnet(
    x = X, y = y, family = "gaussian", alpha = alpha,
    nfolds = nfolds, standardize = TRUE, type.measure = "mse"
  )
  list(fit = fit, lambda = hparam$lambda %||% "lambda.min")
}

.predict_glmnet_gaussian <- function(model, X_new) {
  as.numeric(stats::predict(model$fit, newx = as.matrix(X_new),
                            s = model$lambda))
}

.grid_glmnet_gaussian <- function(alpha) {
  data.frame(alpha = alpha, lambda = c("lambda.min", "lambda.1se"),
             stringsAsFactors = FALSE)
}

.fit_lasso_reg <- function(X, y, hparam) {
  .fit_glmnet_gaussian(X, y, hparam, alpha = 1)
}
.fit_ridge_reg <- function(X, y, hparam) {
  .fit_glmnet_gaussian(X, y, hparam, alpha = 0)
}
.fit_enet_reg <- function(X, y, hparam) {
  .fit_glmnet_gaussian(X, y, hparam, alpha = as.numeric(hparam$alpha %||% 0.5))
}
.grid_lasso_reg <- function(params) .grid_glmnet_gaussian(alpha = 1)
.grid_ridge_reg <- function(params) .grid_glmnet_gaussian(alpha = 0)
.grid_enet_reg <- function(params) {
  expand.grid(alpha = c(0.25, 0.5, 0.75),
              lambda = "lambda.min",
              stringsAsFactors = FALSE)
}

.fit_gbm_reg <- function(X, y, hparam) {
  requireNamespace("gbm", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  gbm::gbm(
    .continuous_formula(X),
    distribution = "gaussian",
    data = .continuous_df(X, y),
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

.predict_gbm_reg <- function(model, X_new) {
  n.trees <- model$n.trees %||% length(model$trees)
  as.numeric(stats::predict(model, newdata = .continuous_df(X_new),
                            n.trees = n.trees))
}

.grid_gbm_reg <- function(params) {
  expand.grid(n.trees = c(50L, 100L),
              interaction.depth = c(1L, 2L),
              shrinkage = 0.05,
              n.minobsinnode = 5L,
              bag.fraction = 0.8)
}

.fit_rf_reg <- function(X, y, hparam) {
  requireNamespace("randomForestSRC", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- as.data.frame(X, check.names = FALSE)
  df$.outcome <- as.numeric(y)
  randomForestSRC::rfsrc(
    .outcome ~ .,
    data = df,
    ntree = as.integer(hparam$ntree %||% 100L),
    nodesize = as.integer(hparam$nodesize %||% 5L),
    forest = TRUE,
    seed = as.integer(hparam$seed %||% 1L)
  )
}

.predict_rf_reg <- function(model, X_new) {
  pred <- stats::predict(model, newdata = .continuous_df(X_new))
  as.numeric(pred$predicted)
}

.grid_rf_reg <- function(params) {
  data.frame(ntree = c(100L, 200L), nodesize = 5L,
             seed = params$seed %||% 1L)
}

.fit_pca_lm <- function(X, y, hparam) {
  X <- .matrix_with_feature_names(X)
  ncomp <- min(as.integer(hparam$ncomp %||% 2L), ncol(X), max(1L, nrow(X) - 2L))
  pr <- stats::prcomp(X, center = TRUE, scale. = FALSE)
  scores <- as.data.frame(pr$x[, seq_len(ncomp), drop = FALSE])
  scores$.outcome <- as.numeric(y)
  fit <- stats::lm(.outcome ~ ., data = scores)
  list(pca = pr, fit = fit, ncomp = ncomp, feature_names = colnames(X))
}

.predict_pca_lm <- function(model, X_new) {
  X_new <- .matrix_with_feature_names(X_new)
  colnames(X_new) <- model$feature_names
  scores <- as.data.frame(stats::predict(model$pca, newdata = X_new)[,
    seq_len(model$ncomp), drop = FALSE])
  as.numeric(stats::predict(model$fit, newdata = scores))
}

.grid_pca_lm <- function(params) data.frame(ncomp = c(2L, 3L))

.fit_mean_reg <- function(X, y, hparam) list(mean = mean(as.numeric(y)))
.predict_mean_reg <- function(model, X_new) rep(model$mean, nrow(as.matrix(X_new)))
.grid_mean_reg <- function(params) data.frame(.default = TRUE)

.continuous_registry <- list(
  lasso_reg = list(key = "lasso_reg", label = "Lasso Regression",
                   family = "penalized_linear", package = "glmnet",
                   fit = .fit_lasso_reg, predict = .predict_glmnet_gaussian,
                   grid = .grid_lasso_reg),
  ridge_reg = list(key = "ridge_reg", label = "Ridge Regression",
                   family = "penalized_linear", package = "glmnet",
                   fit = .fit_ridge_reg, predict = .predict_glmnet_gaussian,
                   grid = .grid_ridge_reg),
  enet_reg = list(key = "enet_reg", label = "Elastic Net Regression",
                  family = "penalized_linear", package = "glmnet",
                  fit = .fit_enet_reg, predict = .predict_glmnet_gaussian,
                  grid = .grid_enet_reg),
  lm_reg = list(key = "lm_reg", label = "Linear Regression",
                family = "linear", package = "stats",
                fit = .fit_lm_reg, predict = .predict_lm_reg,
                grid = .grid_lm_reg),
  stepwise_lm = list(key = "stepwise_lm", label = "Stepwise Linear Regression",
                     family = "linear", package = "stats",
                     fit = .fit_stepwise_lm, predict = .predict_lm_reg,
                     grid = .grid_stepwise_lm),
  gbm_reg = list(key = "gbm_reg", label = "GBM Gaussian",
                 family = "tree_boosting", package = "gbm",
                 fit = .fit_gbm_reg, predict = .predict_gbm_reg,
                 grid = .grid_gbm_reg),
  rf_reg = list(key = "rf_reg", label = "Random Forest Regression",
                family = "tree_ensemble", package = "randomForestSRC",
                fit = .fit_rf_reg, predict = .predict_rf_reg,
                grid = .grid_rf_reg),
  pca_lm = list(key = "pca_lm", label = "PCA Linear Regression",
                family = "dim_reduced_linear", package = "stats",
                fit = .fit_pca_lm, predict = .predict_pca_lm,
                grid = .grid_pca_lm),
  mean_reg = list(key = "mean_reg", label = "Mean Baseline",
                  family = "baseline", package = "stats",
                  fit = .fit_mean_reg, predict = .predict_mean_reg,
                  grid = .grid_mean_reg)
)

#' Return the continuous-outcome algorithm registry.
#' @return A named list of algorithm specs.
#' @export
get_continuous_registry <- function() .continuous_registry

#' List supported continuous-outcome algorithms.
#' @return Character vector of algorithm keys.
#' @export
list_continuous_algorithms <- function() names(.continuous_registry)
