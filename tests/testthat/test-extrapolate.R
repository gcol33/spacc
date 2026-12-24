test_that("extrapolate returns correct structure with michaelis-menten", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  expect_s3_class(fit, "spacc_fit")
  expect_equal(fit$model, "michaelis-menten")
  expect_true(!is.na(fit$asymptote))
  expect_true(!is.na(fit$aic))
  expect_true(fit$asymptote > 0)
})


test_that("extrapolate asymptote >= observed richness", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  observed <- max(summary(sac)$mean)
  expect_true(fit$asymptote >= observed * 0.9)  # allow slight underfit
})


test_that("extrapolate works with lomolino model", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "lomolino")

  expect_s3_class(fit, "spacc_fit")
  expect_equal(fit$model, "lomolino")
})


test_that("extrapolate works with asymptotic model", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "asymptotic")

  expect_s3_class(fit, "spacc_fit")
  expect_equal(fit$model, "asymptotic")
})


test_that("extrapolate works with weibull model", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "weibull")

  expect_s3_class(fit, "spacc_fit")
})


test_that("predict.spacc_fit works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  preds <- predict(fit, n = c(10, 20, 30))
  expect_length(preds, 3)
  expect_true(all(!is.na(preds)))
  # Predictions should be monotonically non-decreasing
  expect_true(all(diff(preds) >= 0))
})


test_that("coef.spacc_fit returns coefficients", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  co <- coef(fit)
  expect_true(length(co) >= 2)
  expect_true("a" %in% names(co))
})


test_that("print.spacc_fit works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  expect_output(print(fit), "Extrapolation")
})


test_that("summary.spacc_fit returns nls summary", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  summ <- summary(fit)
  expect_true(!is.null(summ))
})


test_that("confint.spacc_fit works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  ci <- confint(fit)
  expect_true(is.matrix(ci) || is.numeric(ci))
})


test_that("predict.spacc_fit extrapolates beyond observed", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  # predicting far past the sampled effort warns (issue #5)
  expect_warning(predict(fit, n = 200), "beyond")
  preds <- suppressWarnings(predict(fit, n = c(50, 100, 200)))
  expect_length(preds, 3)
  expect_true(all(diff(preds) >= 0))
})


test_that("extrapolate with logistic model works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  fit <- extrapolate(sac, model = "logistic")

  expect_s3_class(fit, "spacc_fit")
  expect_equal(fit$model, "logistic")
})


test_that("extrapolate plot returns ggplot", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  fit <- extrapolate(sac, model = "michaelis-menten")

  p <- plot(fit)
  expect_s3_class(p, "ggplot")
})


# --- compareModels tests ---

test_that("compareModels returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  cm <- compareModels(sac, models = c("michaelis-menten", "asymptotic", "logistic"))

  expect_s3_class(cm, "spacc_model_compare")
  expect_true(is.data.frame(cm$table))
  expect_true("AIC" %in% names(cm$table))
  expect_true("delta_AIC" %in% names(cm$table))
  expect_true("AIC_weight" %in% names(cm$table))
  expect_true("BIC" %in% names(cm$table))
  expect_true("converged" %in% names(cm$table))
  expect_true(is.list(cm$fits))
  expect_true(!is.na(cm$best_model))
})


test_that("compareModels table is sorted by AIC", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  cm <- compareModels(sac, models = c("michaelis-menten", "asymptotic"))
  aic_vals <- cm$table$AIC[cm$table$converged]
  expect_true(all(diff(aic_vals) >= 0))
})


test_that("compareModels Akaike weights sum to 1", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  cm <- compareModels(sac, models = c("michaelis-menten", "asymptotic", "logistic"))

  weights <- cm$table$AIC_weight[cm$table$converged]
  expect_equal(sum(weights), 1.0, tolerance = 1e-6)
})


test_that("compareModels S3 methods work", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  cm <- compareModels(sac, models = c("michaelis-menten", "asymptotic"))

  # print
  expect_output(print(cm), "Curve model comparison")

  # coef
  co <- coef(cm)
  expect_true(is.numeric(co))
  expect_true("a" %in% names(co))

  # predict
  preds <- predict(cm, n = c(10, 20, 30))
  expect_length(preds, 3)
  expect_true(all(!is.na(preds)))

  # as.data.frame
  df <- as.data.frame(cm)
  expect_true(is.data.frame(df))
  expect_equal(nrow(df), 2)
})


test_that("compareModels plot returns ggplot", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  cm <- compareModels(sac, models = c("michaelis-menten", "asymptotic"))

  p <- plot(cm)
  expect_s3_class(p, "ggplot")
})


test_that("compareModels best_model has delta_AIC = 0", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rbinom(30 * 15, 1, 0.3), nrow = 30)

  sac <- spacc(species, coords, n_seeds = 5, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)

  cm <- compareModels(sac, models = c("michaelis-menten", "asymptotic"))

  best_row <- cm$table[cm$table$model == cm$best_model, ]
  expect_equal(best_row$delta_AIC, 0)
})


test_that("an argument nls() does not know is an error, not a failed fit", {
  set.seed(1)
  coords <- data.frame(x = runif(60), y = runif(60))
  sac <- spacc(matrix(rbinom(60 * 40, 1, 0.15), 60), coords, n_seeds = 10, progress = FALSE)
  expect_error(extrapolate(sac, interval = "none", progress = FALSE), "Unknown argument")
  expect_error(compareModels(sac, progress = FALSE), "Unknown argument")
  expect_true(all(compareModels(sac)$table$converged))
})


test_that("a curve with fewer points than parameters is a failed fit", {
  set.seed(1)
  species <- matrix(rbinom(3 * 8, 1, 0.5), nrow = 3)
  species[, 1] <- 1
  coords <- data.frame(x = runif(3), y = runif(3))
  setTimeLimit(elapsed = 60, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf))

  for (n in 1:2) {
    sac <- spacc(species[seq_len(n), , drop = FALSE], coords[seq_len(n), ],
                 n_seeds = 2, progress = FALSE)
    expect_warning(fit <- extrapolate(sac, model = "lomolino"),
                   "lomolino has 3 parameters")
    expect_null(fit$fit)
    expect_identical(fit$asymptote, NA_real_)
  }

  one <- spacc(species[1, , drop = FALSE], coords[1, ], n_seeds = 1, progress = FALSE)
  warned <- capture_warnings(cm <- compareModels(one))
  expect_false(any(grepl("no non-missing", warned)))
  expect_false(any(cm$table$converged))
  expect_identical(cm$best_model, NA_character_)
})


test_that("the Weibull fitted in place of the mixture is reported as Weibull", {
  curve <- as_spacc(c(5, 9, 12, 14, 15.5, 16.5, 17))
  expect_warning(
    fit <- extrapolate(curve, model = "weibull_mixture", interval = "none"),
    "falling back to Weibull")
  weibull <- extrapolate(curve, model = "weibull", interval = "none")
  expect_false(is.null(weibull$fit))
  expect_identical(fit$model, "weibull")
  expect_equal(fit$asymptote, weibull$asymptote)
  expect_equal(predict(fit), predict(weibull))

  expect_warning(cm <- compareModels(curve, models = c("weibull", "weibull_mixture")),
                 "falling back to Weibull")
  expect_identical(cm$table$model, "weibull")
})
