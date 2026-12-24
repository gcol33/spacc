test_that("rarefy returns correct structure", {
  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- rarefy(species, n_boot = 10)

  expect_s3_class(result, "spacc_rare")
  expect_true(length(result$n) > 0)
  expect_equal(length(result$expected), length(result$n))
  expect_equal(length(result$sd), length(result$n))
  expect_equal(length(result$lower), length(result$n))
  expect_equal(length(result$upper), length(result$n))
  expect_equal(result$n_boot, 10)
})


test_that("rarefy expected richness is monotonically non-decreasing", {
  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- rarefy(species, n_boot = 10)

  diffs <- diff(result$expected)
  expect_true(all(diffs >= -1e-10))
})


test_that("rarefy at total individuals returns observed richness", {
  set.seed(42)
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result <- rarefy(species, n_individuals = sum(species), n_boot = 10)

  observed <- sum(colSums(species) > 0)
  expect_equal(result$expected[length(result$expected)], observed)
})


test_that("rarefy with custom n_individuals", {
  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- rarefy(species, n_individuals = c(10, 50, 100), n_boot = 10)

  expect_equal(result$n, c(10, 50, 100))
  expect_length(result$expected, 3)
})


test_that("rarefy q=1 Shannon diversity", {
  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- rarefy(species, q = 1, n_boot = 10)

  expect_s3_class(result, "spacc_rare")
  expect_equal(result$q, 1)
  # Shannon diversity should be >= 1 for non-trivial data
  expect_true(all(result$expected >= 1))
  # Should be monotonically non-decreasing
  expect_true(all(diff(result$expected) >= -0.01))
})


test_that("rarefy q=2 Simpson diversity", {
  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- rarefy(species, q = 2, n_boot = 10)

  expect_s3_class(result, "spacc_rare")
  expect_equal(result$q, 2)
  # Simpson diversity should be >= 1
  expect_true(all(result$expected >= 1))
})


test_that("rarefy q=0 backward compatible", {
  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- rarefy(species, n_boot = 10)
  result_q0 <- rarefy(species, q = 0, n_boot = 10)

  # Default should behave same as q=0
  # (bootstrap introduces randomness, but expected should match)
  expect_equal(result$expected, result_q0$expected)
})


test_that("Hill ordering: D0 >= D1 >= D2 at full sample", {
  set.seed(42)
  species <- matrix(rpois(30 * 15, 3), nrow = 30)
  n_total <- sum(colSums(species)[colSums(species) > 0])

  r0 <- rarefy(species, n_individuals = n_total, q = 0, n_boot = 5)
  r1 <- rarefy(species, n_individuals = n_total, q = 1, n_boot = 5)
  r2 <- rarefy(species, n_individuals = n_total, q = 2, n_boot = 5)

  expect_true(r0$expected >= r1$expected - 0.1)
  expect_true(r1$expected >= r2$expected - 0.1)
})


test_that("print.spacc_rare works", {
  set.seed(42)
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result <- rarefy(species, n_boot = 10)

  expect_output(print(result), "Individual-based rarefaction")
})


test_that("as.data.frame.spacc_rare works", {
  set.seed(42)
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result <- rarefy(species, n_boot = 10)
  df <- as.data.frame(result)

  expect_s3_class(df, "data.frame")
  expect_equal(names(df), c("n", "expected", "sd", "lower", "upper"))
  expect_equal(nrow(df), length(result$n))
})


# Bootstrap interval ----------------------------------------------------------

test_that("bootstrap assemblage adds the undetected species", {
  # n = 8, f1 = 2, f2 = 1: f0 = 7/8 * 4/2 = 1.75, two undetected species
  # sharing the coverage deficit f1/n * n f0 / (n f0 + f1) = 0.25 * 14/16
  p <- spacc:::.bootstrap_assemblage(c(4, 2, 1, 1))
  expect_length(p, 6)
  expect_equal(sum(p), 1)
  expect_equal(p[5:6], rep(0.25 * 14 / 16 / 2, 2))
  expect_true(all(p[1:4] < c(4, 2, 1, 1) / 8))

  # no singletons: nothing undetected, the observed proportions
  expect_equal(spacc:::.bootstrap_assemblage(c(5, 3, 2)), c(5, 3, 2) / 10)
})


test_that("rarefy interval contains the estimate at every size", {
  set.seed(7)
  x <- matrix(rnbinom(40 * 120, mu = rep(rlnorm(120, -3, 1.6), each = 40), size = 0.5), 40)
  n_total <- sum(x)

  set.seed(1)
  r <- rarefy(x, n_individuals = c(10, 100, n_total), n_boot = 200)
  expect_true(all(r$lower <= r$expected & r$expected <= r$upper))
  expect_equal(r$lower, r$expected - 1.96 * r$sd)
  expect_equal(r$upper, r$expected + 1.96 * r$sd)
  # at the full sample size the estimate is the observed richness, and the
  # assemblage it was drawn from is still uncertain
  expect_equal(r$expected[3], sum(colSums(x) > 0))
  expect_gt(r$sd[3], 0)

  skip_on_cran()
  skip_if_not_installed("iNEXT")
  set.seed(1)
  ref <- iNEXT::iNEXT(colSums(x), q = 0, datatype = "abundance",
                      size = c(10, 100, n_total), nboot = 200)$iNextEst$size_based
  ref_se <- (ref$qD.UCL - ref$qD.LCL) / (2 * 1.96)
  expect_equal(r$expected, ref$qD, tolerance = 1e-6)
  expect_equal(r$sd, ref_se, tolerance = 0.25)
})


test_that("rarefy names the problem for a matrix without individuals", {
  expect_error(rarefy(matrix(0, nrow = 4, ncol = 3)), "holds no individuals")
})
