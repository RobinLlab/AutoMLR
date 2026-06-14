test_that("automlr_parameters() returns a valid config", {
  p <- automlr_parameters()
  expect_type(p, "list")
  expect_identical(p$seed, 123L)
  expect_true(p$min_cindex_accept >= 0.5 && p$min_cindex_accept < 1)
  expect_false(p$auto_min_cindex)
  expect_equal(p$auto_quantile, 0.5)
  expect_identical(p$surv_svm_resampling, "kfold")
  expect_identical(p$surv_svm_k_folds, 5L)
  expect_identical(p$time_unit, "auto")
  expect_length(p$algorithms, 10L)
})

test_that("automlr_parameters() validates inputs", {
  expect_error(automlr_parameters(univariate_cox_p_cutoff = 0))
  expect_error(automlr_parameters(variance_quantile_cutoff = 1.5))
  expect_error(automlr_parameters(min_cindex_accept = 0.3))
  expect_error(automlr_parameters(auto_quantile = 1.5))
  expect_error(automlr_parameters(surv_svm_resampling = "bootstrap"))
  expect_error(automlr_parameters(surv_svm_k_folds = 1))
  expect_error(automlr_parameters(eval_times = c(-1, 100)))
  expect_error(automlr_parameters(time_unit = "fortnights"))
})

test_that("registry exposes all 10 survival algorithms", {
  expected <- c("lasso_cox", "ridge_cox", "enet_cox", "stepwise_cox", "coxboost",
                "plsrcox", "superpc", "gbm_cox", "surv_svm", "rsf")
  implemented <- expected
  expect_setequal(list_surv_algorithms(), expected)

  reg <- get_surv_registry()
  expect_length(reg, 10L)
  for (k in expected) {
    expect_true(!is.null(reg[[k]]$fit))
    expect_true(!is.null(reg[[k]]$predict))
    expect_true(!is.null(reg[[k]]$grid))
  }
  for (k in implemented) {
    grid <- reg[[k]]$grid(automlr_parameters())
    expect_s3_class(grid, "data.frame")
    expect_true(nrow(grid) >= 1L)
  }
  for (k in setdiff(expected, implemented)) {
    expect_error(reg[[k]]$fit(), "not implemented yet")
    expect_error(reg[[k]]$predict(), "not implemented yet")
    expect_error(reg[[k]]$grid(), "not implemented yet")
  }
})

test_that("optional dependency report covers heavyweight backends", {
  report <- check_automlr_dependencies()
  expect_s3_class(report, "automlr_dependency_report")
  expect_true(all(c("algorithms", "optional_features") %in% names(report)))
  expect_true(all(c("workflow", "algorithm", "required_packages",
                    "available", "missing_packages") %in%
                    names(report$algorithms)))
  expect_true("surv_svm" %in% report$algorithms$algorithm)
  svm <- report$algorithms[report$algorithms$algorithm == "surv_svm", ]
  expect_true(grepl("survivalsvm", svm$required_packages))
  expect_true(grepl("quadprog", svm$required_packages))
  expect_true("parallel_backend" %in% report$optional_features$feature)
})

test_that("prepare_cohort_input() computes feature intersection on lung", {
  skip_if_not_installed("survival")
  data("cancer", package = "survival", envir = environment())
  lung <- get("lung", envir = environment())
  lung <- na.omit(lung)
  lung$status <- as.integer(lung$status == 2)
  set.seed(42)
  lung$cohort <- sample(c("A", "B"), nrow(lung), replace = TRUE)

  prep <- prepare_cohort_input(lung, cohort = "cohort",
                               time = "time", status = "status")
  expect_s3_class(prep, "automlr_input")
  expect_length(prep$cohorts, 2L)
  expect_true(length(prep$shared_features) >= 5L)
  expect_true(all(c("cohort", "n_samples", "n_events") %in% names(prep$summary)))
  xy <- automlr_input_to_surv_xy(prep)
  expect_true(all(c("X", "y", "stability_groups", "cohort", "data") %in% names(xy)))
  expect_equal(nrow(xy$X), nrow(lung))
  expect_equal(length(xy$stability_groups), nrow(lung))
  expect_true(inherits(xy$y, "Surv"))
})

test_that("prepare_cohort_input() errors on bad status / time", {
  bad <- data.frame(cohort = c("A", "A"), time = c(-1, 5), status = c(0, 1), x = c(1, 2))
  expect_error(prepare_cohort_input(bad, "cohort", "time", "status"),
               "strictly positive")

  bad2 <- data.frame(cohort = c("A", "A"), time = c(1, 5), status = c(0, 2), x = c(1, 2))
  expect_error(prepare_cohort_input(bad2, "cohort", "time", "status"),
               "0/1")
})
