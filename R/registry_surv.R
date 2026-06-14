#' Survival algorithm registry.
#'
#' Each entry is a list with:
#' \describe{
#'   \item{key}{Short identifier used everywhere.}
#'   \item{label}{Human-readable name.}
#'   \item{family}{Grouping (penalised_cox / classic_cox / boosted_cox /
#'     dim_reduced / tree / kernel).}
#'   \item{package}{R package required.}
#'   \item{fit}{Function `fit(X, y, params, ...)` -> model.}
#'   \item{predict}{Function `predict(model, newX)` -> linear predictor
#'     (higher = higher risk).}
#'   \item{grid}{Function `grid(params)` -> data.frame of hyperparameters.
#'   }
#' }
#' @noRd
.not_impl <- function(key, slot) {
  function(...) {
    stop(sprintf("[AutoMLR] %s::%s is not available.", key, slot),
         call. = FALSE)
  }
}

.feature_names <- function(X) {
  nms <- colnames(X)
  if (is.null(nms) || any(!nzchar(nms))) {
    nms <- paste0("x", seq_len(ncol(X)))
  }
  make.names(nms, unique = TRUE)
}

.matrix_with_feature_names <- function(X) {
  X <- as.matrix(X)
  colnames(X) <- .feature_names(X)
  storage.mode(X) <- "double"
  X
}

.surv_time <- function(y) as.numeric(y[, "time"])
.surv_status <- function(y) as.integer(y[, "status"])

.surv_df <- function(X, y = NULL) {
  X <- .matrix_with_feature_names(X)
  df <- as.data.frame(X, check.names = FALSE)
  if (!is.null(y)) {
    df$.time <- .surv_time(y)
    df$.status <- .surv_status(y)
  }
  df
}

.cox_formula <- function(X) {
  env <- new.env(parent = parent.frame())
  env$Surv <- survival::Surv
  stats::as.formula(sprintf("Surv(.time, .status) ~ %s",
                            paste(.feature_names(X), collapse = " + ")),
                    env = env)
}

# ---- Penalised Cox via glmnet ---------------------------------------------
# Uses glmnet::cv.glmnet, letting the inner CV pick lambda. The grid returns a
# 1-row grid so the generic resampling harness treats these uniformly with
# other tunable algorithms.
.fit_glmnet_cox <- function(X, y, hparam, alpha) {
  requireNamespace("glmnet", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  nfolds <- min(10L, max(3L, nrow(X) - 1L))
  fit <- glmnet::cv.glmnet(
    x = X, y = y, family = "cox", alpha = alpha,
    nfolds = nfolds,
    standardize = TRUE,
    cox.ties = "breslow"
  )
  list(fit = fit, lambda = hparam$lambda %||% "lambda.min")
}
.predict_glmnet_cox <- function(model, X_new) {
  if (inherits(model, "cv.glmnet")) {
    return(as.numeric(stats::predict(model, newx = as.matrix(X_new),
                                     s = "lambda.min", type = "link")))
  }
  as.numeric(stats::predict(model$fit, newx = as.matrix(X_new),
                            s = model$lambda, type = "link"))
}
.grid_glmnet_cox <- function(alpha) {
  data.frame(alpha = alpha, lambda = c("lambda.min", "lambda.1se"),
             stringsAsFactors = FALSE)
}

.fit_lasso_cox <- function(X, y, hparam) .fit_glmnet_cox(X, y, hparam, alpha = 1)
.fit_ridge_cox <- function(X, y, hparam) .fit_glmnet_cox(X, y, hparam, alpha = 0)
.fit_enet_cox <- function(X, y, hparam) {
  .fit_glmnet_cox(X, y, hparam, alpha = as.numeric(hparam$alpha %||% 0.5))
}

.grid_lasso_cox <- function(params) {
  .grid_glmnet_cox(alpha = 1)
}
.grid_ridge_cox <- function(params) {
  .grid_glmnet_cox(alpha = 0)
}
.grid_enet_cox <- function(params) {
  expand.grid(alpha = c(0.25, 0.5, 0.75),
              lambda = "lambda.min",
              stringsAsFactors = FALSE)
}

# ---- Stepwise Cox ----------------------------------------------------------
.fit_stepwise_cox <- function(X, y, hparam) {
  requireNamespace("survival", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- .surv_df(X, y)
  Surv <- survival::Surv
  form <- .cox_formula(X)
  environment(form) <- environment()
  full <- survival::coxph(form, data = df, ties = "efron", x = TRUE, y = TRUE)
  full$call$formula <- form
  full$call$data <- quote(df)
  stats::step(full, direction = hparam$direction %||% "both", trace = 0)
}
.predict_stepwise_cox <- function(model, X_new) {
  as.numeric(stats::predict(model, newdata = .surv_df(X_new), type = "lp"))
}
.grid_stepwise_cox <- function(params) {
  data.frame(direction = "both", stringsAsFactors = FALSE)
}

# ---- CoxBoost --------------------------------------------------------------
.fit_coxboost <- function(X, y, hparam) {
  requireNamespace("CoxBoost", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  stepno <- as.integer(hparam$stepno %||% 50L)
  fit_fn <- getExportedValue("CoxBoost", "CoxBoost")
  fit_fn(time = .surv_time(y), status = .surv_status(y), x = X,
         stepno = stepno, trace = FALSE)
}
.predict_coxboost <- function(model, X_new) {
  X_new <- .matrix_with_feature_names(X_new)
  as.numeric(stats::predict(model, newdata = X_new, type = "lp"))
}
.grid_coxboost <- function(params) {
  data.frame(stepno = c(25L, 75L))
}

# ---- plsRcox ---------------------------------------------------------------
.fit_plsrcox <- function(X, y, hparam) {
  requireNamespace("plsRcox", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  nt <- min(as.integer(hparam$nt %||% 2L), ncol(X), max(1L, nrow(X) - 2L))
  plsRcox::plsRcox(Xplan = X, time = .surv_time(y), event = .surv_status(y),
                   nt = nt, verbose = FALSE)
}
.predict_plsrcox <- function(model, X_new) {
  X_new <- as.data.frame(.matrix_with_feature_names(X_new), check.names = FALSE)
  as.numeric(stats::predict(model, newdata = X_new, type = "lp", verbose = FALSE))
}
.grid_plsrcox <- function(params) {
  data.frame(nt = c(1L, 2L))
}

# ---- SuperPC ---------------------------------------------------------------
.fit_superpc <- function(X, y, hparam) {
  requireNamespace("superpc", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  data <- list(
    x = t(X),
    y = .surv_time(y),
    censoring.status = .surv_status(y),
    featurenames = colnames(X)
  )
  fit <- superpc::superpc.train(data, type = "survival")
  list(
    fit = fit,
    data = data,
    threshold = as.numeric(hparam$threshold %||% {
      stats::quantile(abs(fit$feature.scores),
                      probs = as.numeric(hparam$threshold_quantile %||% 0),
                      na.rm = TRUE)
    }),
    n.components = as.integer(hparam$n.components %||% 1L),
    feature_names = colnames(X)
  )
}
.predict_superpc <- function(model, X_new) {
  X_new <- .matrix_with_feature_names(X_new)
  colnames(X_new) <- model$feature_names
  pred <- superpc::superpc.predict(
    model$fit,
    data = model$data,
    newdata = list(x = t(X_new)),
    threshold = model$threshold,
    n.components = model$n.components
  )
  as.numeric(pred$v.pred.1df %||% pred$v.pred[, 1L])
}
.grid_superpc <- function(params) {
  data.frame(threshold_quantile = c(0, 0.25), n.components = 1L)
}

# ---- GBM-Cox ---------------------------------------------------------------
.fit_gbm_cox <- function(X, y, hparam) {
  requireNamespace("gbm", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- .surv_df(X, y)
  n.trees <- as.integer(hparam$n.trees %||% 50L)
  gbm::gbm(
    .cox_formula(X),
    distribution = "coxph",
    data = df,
    n.trees = n.trees,
    interaction.depth = as.integer(hparam$interaction.depth %||% 1L),
    shrinkage = as.numeric(hparam$shrinkage %||% 0.05),
    n.minobsinnode = as.integer(hparam$n.minobsinnode %||% 5L),
    bag.fraction = as.numeric(hparam$bag.fraction %||% 0.8),
    train.fraction = 1,
    keep.data = FALSE,
    verbose = FALSE
  )
}
.predict_gbm_cox <- function(model, X_new) {
  n.trees <- model$n.trees %||% length(model$trees)
  as.numeric(stats::predict(model, newdata = .surv_df(X_new),
                            n.trees = n.trees, type = "link"))
}
.grid_gbm_cox <- function(params) {
  expand.grid(n.trees = c(50L, 100L),
              interaction.depth = 1L,
              shrinkage = 0.05,
              n.minobsinnode = 5L,
              bag.fraction = 0.8)
}

# ---- Survival SVM ----------------------------------------------------------
.fit_surv_svm <- function(X, y, hparam) {
  requireNamespace("survivalsvm", quietly = TRUE)
  requireNamespace("quadprog", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- .surv_df(X, y)
  survivalsvm::survivalsvm(
    .cox_formula(X),
    data = df,
    type = hparam$type %||% "regression",
    gamma.mu = as.numeric(hparam$gamma.mu %||% 0.1),
    opt.meth = "quadprog",
    kernel = hparam$kernel %||% "lin_kernel"
  )
}
.predict_surv_svm <- function(model, X_new) {
  pred <- stats::predict(model, newdata = .surv_df(X_new))
  out <- pred$predicted %||% pred$predicted.response %||% pred$prediction
  -as.numeric(out)
}
.grid_surv_svm <- function(params) {
  data.frame(type = "regression", gamma.mu = 0.1, kernel = "lin_kernel",
             stringsAsFactors = FALSE)
}

# ---- Random Survival Forest ------------------------------------------------
.fit_rsf <- function(X, y, hparam) {
  requireNamespace("randomForestSRC", quietly = TRUE)
  X <- .matrix_with_feature_names(X)
  df <- .surv_df(X, y)
  randomForestSRC::rfsrc(
    .cox_formula(X),
    data = df,
    ntree = as.integer(hparam$ntree %||% 100L),
    nodesize = as.integer(hparam$nodesize %||% 5L),
    forest = TRUE,
    seed = 1L
  )
}
.predict_rsf <- function(model, X_new) {
  pred <- stats::predict(model, newdata = .surv_df(X_new))
  as.numeric(pred$predicted %||% rowSums(pred$chf))
}
.grid_rsf <- function(params) {
  data.frame(ntree = 100L, nodesize = 5L)
}

.surv_registry <- list(
  lasso_cox = list(
    key = "lasso_cox", label = "Lasso Cox",
    family = "penalised_cox", package = "glmnet",
    fit = .fit_lasso_cox,
    predict = .predict_glmnet_cox,
    grid = .grid_lasso_cox
  ),
  ridge_cox = list(
    key = "ridge_cox", label = "Ridge Cox",
    family = "penalised_cox", package = "glmnet",
    fit = .fit_ridge_cox,
    predict = .predict_glmnet_cox,
    grid = .grid_ridge_cox
  ),
  enet_cox = list(
    key = "enet_cox", label = "Elastic Net Cox",
    family = "penalised_cox", package = "glmnet",
    fit = .fit_enet_cox,
    predict = .predict_glmnet_cox,
    grid = .grid_enet_cox
  ),
  stepwise_cox = list(
    key = "stepwise_cox", label = "Stepwise Cox",
    family = "classic_cox", package = "survival",
    fit = .fit_stepwise_cox,
    predict = .predict_stepwise_cox,
    grid = .grid_stepwise_cox
  ),
  coxboost = list(
    key = "coxboost", label = "CoxBoost",
    family = "boosted_cox", package = "CoxBoost",
    fit = .fit_coxboost,
    predict = .predict_coxboost,
    grid = .grid_coxboost
  ),
  plsrcox = list(
    key = "plsrcox", label = "plsRcox",
    family = "dim_reduced", package = "plsRcox",
    fit = .fit_plsrcox,
    predict = .predict_plsrcox,
    grid = .grid_plsrcox
  ),
  superpc = list(
    key = "superpc", label = "SuperPC",
    family = "dim_reduced", package = "superpc",
    fit = .fit_superpc,
    predict = .predict_superpc,
    grid = .grid_superpc
  ),
  gbm_cox = list(
    key = "gbm_cox", label = "GBM-Cox",
    family = "tree", package = "gbm",
    fit = .fit_gbm_cox,
    predict = .predict_gbm_cox,
    grid = .grid_gbm_cox
  ),
  surv_svm = list(
    key = "surv_svm", label = "Survival SVM",
    family = "kernel", package = "survivalsvm",
    fit = .fit_surv_svm,
    predict = .predict_surv_svm,
    grid = .grid_surv_svm
  ),
  rsf = list(
    key = "rsf", label = "Random Survival Forest",
    family = "tree", package = "randomForestSRC",
    fit = .fit_rsf,
    predict = .predict_rsf,
    grid = .grid_rsf
  )
)

#' Return the full survival-algorithm registry.
#' @return A named list of algorithm specs.
#' @export
get_surv_registry <- function() {
  .surv_registry
}

#' List the supported survival algorithms (keys).
#' @return Character vector of algorithm keys.
#' @export
list_surv_algorithms <- function() {
  names(.surv_registry)
}
