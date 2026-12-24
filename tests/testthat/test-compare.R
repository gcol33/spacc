test_that("compare returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  sp1 <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)
  sp2 <- matrix(rbinom(20 * 10, 1, 0.2), nrow = 20)

  sac1 <- spacc(sp1, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)
  sac2 <- spacc(sp2, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)

  comp <- compare(sac1, sac2, n_perm = 99)

  expect_s3_class(comp, "spacc_comp")
  expect_true(!is.na(comp$auc_diff))
  expect_true(!is.na(comp$p_value))
  expect_true(comp$p_value >= 0 && comp$p_value <= 1)
  expect_equal(comp$method, "permutation")
})


test_that("compare works with bootstrap method", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  sp1 <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)
  sp2 <- matrix(rbinom(20 * 10, 1, 0.2), nrow = 20)

  sac1 <- spacc(sp1, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)
  sac2 <- spacc(sp2, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)

  comp <- compare(sac1, sac2, method = "bootstrap", n_perm = 99)

  expect_s3_class(comp, "spacc_comp")
  expect_equal(comp$method, "bootstrap")
})


test_that("compare works with auc method", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  sp1 <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)
  sp2 <- matrix(rbinom(20 * 10, 1, 0.2), nrow = 20)

  sac1 <- spacc(sp1, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)
  sac2 <- spacc(sp2, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)

  comp <- compare(sac1, sac2, method = "auc")

  expect_s3_class(comp, "spacc_comp")
  expect_true(is.na(comp$p_value))
  expect_true(!is.na(comp$auc_diff))
})


test_that("compare errors on mismatched sites", {
  skip_on_cran()

  set.seed(42)
  coords1 <- data.frame(x = runif(20), y = runif(20))
  coords2 <- data.frame(x = runif(15), y = runif(15))
  sp1 <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)
  sp2 <- matrix(rbinom(15 * 10, 1, 0.4), nrow = 15)

  sac1 <- spacc(sp1, coords1, n_seeds = 3, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)
  sac2 <- spacc(sp2, coords2, n_seeds = 3, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)

  expect_error(compare(sac1, sac2), "same number of sites")
})


test_that("print.spacc_comp works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  sp1 <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)
  sp2 <- matrix(rbinom(20 * 10, 1, 0.2), nrow = 20)

  sac1 <- spacc(sp1, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)
  sac2 <- spacc(sp2, coords, n_seeds = 5, method = "knn",
                parallel = FALSE, progress = FALSE, seed = 1)

  comp <- compare(sac1, sac2, n_perm = 99)

  expect_output(print(comp), "comparison")
})


# ---- Bootstrap test of equal mean area (Efron & Tibshirani 1993, Alg. 16.2) --

curves_object <- function(curves) {
  structure(list(curves = curves, n_sites = ncol(curves), n_seeds = nrow(curves),
                 n_species = max(curves), method = "random"),
            class = "spacc")
}

test_that("the bootstrap p-value follows Algorithm 16.2", {
  # Two sets of curves whose per-seed areas are 10..15 and 12..19.
  areas_a <- c(10, 11, 12, 13, 14, 15)
  areas_b <- c(12, 13, 14, 15, 16, 17, 18, 19)
  as_curves <- function(areas) cbind(areas - 5, 5)
  a <- curves_object(as_curves(areas_a))
  b <- curves_object(as_curves(areas_b))

  set.seed(100)
  comp <- compare(a, b, method = "bootstrap", n_perm = 1999)

  # The same algorithm written out: shift both samples to the pooled mean,
  # resample each, and count studentised differences beyond the observed one.
  welch <- function(u, v) (mean(u) - mean(v)) / sqrt(var(u) / length(u) + var(v) / length(v))
  pooled <- mean(c(areas_a, areas_b))
  null_a <- areas_a - mean(areas_a) + pooled
  null_b <- areas_b - mean(areas_b) + pooled
  set.seed(100)
  t_star <- replicate(1999, {
    ia <- sample.int(6, replace = TRUE)
    ib <- sample.int(8, replace = TRUE)
    welch(null_a[ia], null_b[ib])
  })
  expected <- (1 + sum(abs(t_star) >= abs(welch(areas_a, areas_b)))) / 2000

  expect_equal(comp$auc_diff, mean(areas_a) - mean(areas_b))
  expect_equal(comp$p_value, expected)
  # Observed statistic -3 / sqrt(3.5 / 6 + 6 / 8) = -2.60 on about 12 degrees
  # of freedom: Welch's t-test gives p = 0.023, and the bootstrap p-value
  # lies close to it.
  expect_equal(comp$p_value, t.test(areas_a, areas_b)$p.value, tolerance = 0.5)
  expect_gt(comp$p_value, 0.001)
  expect_lt(comp$p_value, 0.05)
  expect_length(comp$auc_diff_ci, 2)
  expect_lt(comp$auc_diff_ci[2], 0)
})

test_that("the bootstrap p-value is continuous, 1 for identical curves and 1 / (n + 1) at the extreme", {
  set.seed(7)
  curves <- t(apply(matrix(rpois(12 * 8, 2), 12, 8), 1, cumsum))
  a <- curves_object(curves)
  expect_identical(compare(a, a, method = "bootstrap", n_perm = 199)$p_value, 1)

  far <- curves_object(curves + 1000)
  expect_equal(compare(a, far, method = "bootstrap", n_perm = 199)$p_value, 1 / 200)

  # Under the null the p-values spread over (0, 1] instead of taking two values.
  p <- vapply(1:60, function(i) {
    x <- curves_object(matrix(rnorm(10 * 4, 50, 5), 10, 4))
    y <- curves_object(matrix(rnorm(10 * 4, 50, 5), 10, 4))
    compare(x, y, method = "bootstrap", n_perm = 199)$p_value
  }, numeric(1))
  expect_gt(length(unique(p)), 20)
  expect_gt(mean(p > 0.05), 0.8)
})

test_that("the bootstrap test reproduces the mouse-data example of Efron & Tibshirani", {
  # Table 2.1 (p. 11): difference 30.63, standard error 28.93
  treatment <- c(94, 197, 16, 38, 99, 141, 23)
  control <- c(52, 104, 146, 10, 51, 30, 40, 27, 46)
  expect_equal(spacc:::.welch_statistic(treatment, control), 30.63 / 28.93,
               tolerance = 1e-3)

  # Algorithm 16.2 with B = 1000 gave ASL = #{t* >= t_obs} / B = 0.152 (p. 223);
  # the binomial standard error of that estimate is 0.011
  set.seed(1)
  boot <- spacc:::.bootstrap_mean_test(treatment, control, 20000)
  expect_equal(mean(boot$t >= boot$observed), 0.152, tolerance = 0.035 / 0.152)
})

test_that("the bootstrap test needs two seeds per object", {
  one <- curves_object(matrix(1:4, 1, 4))
  two <- curves_object(rbind(1:4, 2:5))
  expect_error(compare(one, two, method = "bootstrap"), "at least two seeds")
})

test_that("the permutation p-value counts the observed statistic", {
  a <- curves_object(matrix(1:4, 12, 4, byrow = TRUE))
  far <- curves_object(matrix(101:104, 12, 4, byrow = TRUE))
  set.seed(1)
  expect_equal(compare(a, far, n_perm = 99)$p_value, 1 / 100)
  expect_identical(compare(a, a, n_perm = 99)$p_value, 1)
})


test_that("compare names the grouped argument", {
  set.seed(1)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rbinom(20 * 10, 1, 0.5), nrow = 20)
  single <- spacc(species, coords, n_seeds = 3, seed = 1, progress = FALSE)
  grouped <- c(first = single, second = single)

  expect_error(compare(grouped, single),
               "compare\\(\\) needs an ungrouped spacc object: `x` holds 2 groups \\(first, second\\)")
  expect_error(compare(single, grouped), "`y` holds 2 groups")
  expect_error(dar(grouped), "dar\\(\\) needs an ungrouped spacc object$")
})
