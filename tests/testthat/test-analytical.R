test_that("coleman returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)

  result <- coleman(species)

  expect_s3_class(result, "data.frame")
  expect_equal(names(result), c("sites", "expected", "sd"))
  expect_equal(nrow(result), 20)
  expect_equal(result$sites, 1:20)
})


test_that("coleman expected richness is monotonically non-decreasing", {
  set.seed(42)
  species <- matrix(rbinom(30 * 15, 1, 0.4), nrow = 30)

  result <- coleman(species)

  diffs <- diff(result$expected)
  expect_true(all(diffs >= -1e-10))
})


test_that("coleman at N sites equals observed richness", {
  set.seed(42)
  species <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)

  result <- coleman(species)
  observed <- sum(colSums(species) > 0)

  expect_equal(result$expected[20], observed, tolerance = 1e-10)
})


test_that("mao_tau returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(15 * 8, 1, 0.4), nrow = 15)

  result <- mao_tau(species)

  expect_s3_class(result, "data.frame")
  expect_equal(names(result), c("sites", "expected", "sd", "lower", "upper"))
  expect_equal(nrow(result), 15)
})


test_that("mao_tau is monotonically non-decreasing", {
  set.seed(42)
  species <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)

  result <- mao_tau(species)

  diffs <- diff(result$expected)
  expect_true(all(diffs >= -1e-10))
})


test_that("mao_tau at N sites equals observed richness", {
  set.seed(42)
  species <- matrix(rbinom(15 * 8, 1, 0.4), nrow = 15)

  result <- mao_tau(species)
  observed <- sum(colSums(species) > 0)

  expect_equal(result$expected[15], observed, tolerance = 1e-10)
})


test_that("collector returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(15 * 8, 1, 0.4), nrow = 15)

  result <- collector(species)

  expect_s3_class(result, "data.frame")
  expect_equal(names(result), c("sites", "species"))
  expect_equal(nrow(result), 15)
})


test_that("collector is monotonically non-decreasing", {
  set.seed(42)
  species <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)

  result <- collector(species)

  diffs <- diff(result$species)
  expect_true(all(diffs >= 0))
})


test_that("collector final richness equals observed", {
  set.seed(42)
  species <- matrix(rbinom(15 * 8, 1, 0.4), nrow = 15)

  result <- collector(species)
  observed <- sum(colSums(species) > 0)

  expect_equal(result$species[15], observed)
})


test_that("spatialRarefaction returns correct structure", {
  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.4), nrow = 15)

  result <- spatialRarefaction(species, coords, n_perm = 10)

  expect_s3_class(result, "data.frame")
  expect_equal(names(result), c("sites", "mean", "sd", "lower", "upper"))
  expect_equal(nrow(result), 15)
})


test_that("spatialRarefaction mean is non-decreasing", {
  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rbinom(20 * 10, 1, 0.4), nrow = 20)

  result <- spatialRarefaction(species, coords, n_perm = 20)

  # Mean curve should be approximately non-decreasing (stochastic, allow small dips)
  diffs <- diff(result$mean)
  expect_true(sum(diffs < -0.5) == 0)
})


# Mao Tau variance ------------------------------------------------------------

test_that("mao_tau uses the unconditional variance of Colwell et al. (2004)", {
  inc <- c(rep(1, 9), rep(2, 5), rep(3, 4), rep(4, 2), 5, 6, 8, 10, 12)
  n <- 12
  pa <- matrix(0L, n, length(inc))
  for (k in seq_along(inc)) pa[((k + seq_len(inc[k]) - 2) %% n) + 1, k] <- 1L

  result <- mao_tau(pa)

  # One site: tau = sum(f_i / n), sigma^2 = sum((f_i / n)^2) - tau^2 / S_chao2,
  # S_chao2 = 25 + (11/12) 9^2 / (2 * 5)
  tau1 <- sum(inc) / n
  S_total <- 25 + 11 / 12 * 81 / 10
  expect_equal(result$expected[1], tau1)
  expect_equal(result$sd[1], sqrt(sum((inc / n)^2) - tau1^2 / S_total))
  expect_equal(result$lower, result$expected - 1.96 * result$sd)
  expect_equal(result$upper, result$expected + 1.96 * result$sd)

  # the bounds enclose the expectation and stay positive from the first site
  expect_true(all(result$lower <= result$expected & result$expected <= result$upper))
  expect_gt(result$lower[1], 0)
  # the sites are a sample of a larger assemblage: uncertainty remains at n
  expect_gt(result$sd[n], 0)

  skip_if_not_installed("vegan")
  ref <- vegan::specaccum(pa, method = "exact", conditioned = FALSE, gamma = "chao")
  expect_equal(result$expected, as.numeric(ref$richness))
  expect_equal(result$sd, as.numeric(ref$sd))
})


test_that("mao_tau of a matrix without occurrences is a curve of 0", {
  result <- mao_tau(matrix(0, nrow = 4, ncol = 3))
  expect_equal(result$sites, 1:4)
  for (column in c("expected", "sd", "lower", "upper")) {
    expect_equal(result[[column]], rep(0, 4))
  }
})
