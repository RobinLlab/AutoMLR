test_that("continuous workflow exposes 18 default variants and combinations", {
  p <- continuousmlr_parameters(verbose = FALSE)
  expect_type(p, "list")
  expect_identical(p$seed, 123L)
  expect_false(p$auto_min_r2)
  expect_equal(p$auto_quantile, 0.5)
  expect_setequal(
    list_continuous_algorithms(),
    c("lasso_reg", "ridge_reg", "enet_reg", "lm_reg", "stepwise_lm",
      "gbm_reg", "rf_reg", "pca_lm", "mean_reg")
  )

  variants <- list_continuous_model_variants(p)
  counts <- count_continuous_combinations(p, min_size = 1, max_size = 2)
  expect_equal(nrow(variants), 18L)
  expect_equal(counts$n_candidates, 18L)
  expect_true(counts$n_combinations > 150L)
})

test_that("continuous cohort preparation, fitting, prediction, and export run", {
  d <- mtcars
  d$sample_id <- rownames(mtcars)
  d$cohort <- rep(c("A", "B"), length.out = nrow(d))

  prep <- prepare_continuous_cohort_input(
    d, cohort = "cohort", outcome = "mpg", id = "sample_id"
  )
  expect_s3_class(prep, "automlr_continuous_input")
  expect_equal(length(prep$cohorts), 2L)
  expect_true(all(c("disp", "hp", "wt") %in% prep$shared_features))
  xy <- automlr_input_to_continuous_xy(prep)
  expect_equal(nrow(xy$X), nrow(d))
  expect_equal(length(xy$y), nrow(d))
  expect_equal(length(xy$stability_groups), nrow(d))

  params <- continuousmlr_parameters(
    algorithms = c("lm_reg", "mean_reg"),
    resampling = "kfold", k_folds = 3L,
    verbose = FALSE
  )
  fit <- suppressWarnings(fit_continuous_ensemble(
    prep, params = params, min_models = 1, max_models = 2,
    verbose = FALSE
  ))

  expect_s3_class(fit, "automlr_continuous_ensemble")
  expect_equal(sum(fit$weights), 1)
  pred <- predict(fit, fit$training$X[1:5, , drop = FALSE])
  expect_length(pred, 5L)
  expect_true(all(is.finite(pred)))
  expect_true(is.finite(fit$combination_evaluation$summary$rmse[1L]))

  export_dir <- file.path(tempdir(), "automlr-continuous-export-test")
  exported <- export_continuous_results(
    fit, output_dir = export_dir, formats = "png",
    publication = TRUE, top_n = 5
  )
  expect_true(file.exists(exported$report))
  expect_true(file.exists(file.path(export_dir, "tables", "single_models.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "combinations.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "predictions.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "cohort_performance.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "feature_importance.csv")))
  expect_true(file.exists(file.path(export_dir, "figures", "publication",
                                   "fig3_observed_vs_predicted.png")))
})

test_that("ordinal workflow exposes variants and computes ordinal metrics", {
  p <- ordinalmlr_parameters(verbose = FALSE)
  expect_type(p, "list")
  expect_false(p$auto_min_qwk)
  expect_equal(p$auto_quantile, 0.5)
  expect_equal(nrow(list_ordinal_model_variants(p)), 18L)
  counts <- count_ordinal_combinations(p, min_size = 1, max_size = 2)
  expect_equal(counts$n_candidates, 18L)
  expect_true(counts$n_combinations > 150L)

  expect_equal(ordinal_accuracy(c(1, 2, 3), c(1, 2, 2)), 2 / 3)
  expect_equal(ordinal_mae(c(1, 2, 3), c(1, 2, 2)), 1 / 3)
  expect_true(ordinal_qwk(c(1, 2, 3), c(1, 2, 3), n_levels = 3) > 0.99)
})

test_that("continuous and ordinal automatic thresholds use requested quantiles", {
  cont <- data.frame(candidate_key = c("m1", "m2", "m3"),
                     r2 = c(-0.2, 0.12, 0.44))
  expect_equal(recommend_continuous_r2_threshold(cont, auto_quantile = 0.50),
               0.12)
  expect_equal(recommend_continuous_r2_threshold(cont, auto_quantile = 0),
               0)

  ord <- data.frame(candidate_key = c("m1", "m2", "m3"),
                    qwk = c(-0.1, 0.22, 0.58))
  expect_equal(recommend_ordinal_qwk_threshold(ord, auto_quantile = 0.50),
               0.22)
  expect_equal(recommend_ordinal_qwk_threshold(ord, auto_quantile = 0),
               0)
})

test_that("ordinal cohort preparation, fitting, prediction, and export run", {
  d <- iris
  d$cohort <- rep(c("A", "B", "C"), length.out = nrow(d))
  d$sample_id <- paste0("iris_", seq_len(nrow(d)))

  prep <- prepare_ordinal_cohort_input(
    d, cohort = "cohort", outcome = "Species", id = "sample_id",
    ordered_levels = c("setosa", "versicolor", "virginica")
  )
  expect_s3_class(prep, "automlr_ordinal_input")
  expect_equal(prep$levels, c("setosa", "versicolor", "virginica"))
  xy <- automlr_input_to_ordinal_xy(prep)
  expect_equal(nrow(xy$X), nrow(d))
  expect_equal(length(xy$y), nrow(d))
  expect_equal(length(xy$stability_groups), nrow(d))

  params <- ordinalmlr_parameters(
    algorithms = c("lm_reg", "mean_reg"),
    resampling = "kfold", k_folds = 3L,
    verbose = FALSE
  )
  fit <- suppressWarnings(fit_ordinal_ensemble(
    prep, params = params, min_models = 1, max_models = 2,
    verbose = FALSE
  ))

  expect_s3_class(fit, "automlr_ordinal_ensemble")
  expect_equal(sum(fit$weights), 1)
  score <- predict(fit, fit$training$X[1:6, , drop = FALSE], type = "score")
  code <- predict(fit, fit$training$X[1:6, , drop = FALSE], type = "code")
  cls <- predict(fit, fit$training$X[1:6, , drop = FALSE], type = "class")
  expect_length(score, 6L)
  expect_true(all(code %in% 1:3))
  expect_true(all(cls %in% c("setosa", "versicolor", "virginica")))
  expect_true(is.finite(fit$combination_evaluation$summary$qwk[1L]))

  export_dir <- file.path(tempdir(), "automlr-ordinal-export-test")
  exported <- export_ordinal_results(
    fit, output_dir = export_dir, formats = "png",
    publication = TRUE, top_n = 5
  )
  expect_true(file.exists(exported$report))
  expect_true(file.exists(file.path(export_dir, "tables", "single_models.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "combinations.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "predictions.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "cohort_performance.csv")))
  expect_true(file.exists(file.path(export_dir, "tables", "confusion_matrix.csv")))
  expect_true(file.exists(file.path(export_dir, "figures", "publication",
                                   "fig3_confusion_matrix.png")))
})
