test_that("permutation p-value counts the observed value in both tails", {
  null <- 1:19

  # no null value at or below 0: 2 * (0 + 1) / 20
  expect_equal(spacc:::.permutation_p(0, null), 0.1)
  expect_equal(spacc:::.permutation_p(20, null), 0.1)

  # 3 null values at or below 3, 17 at or above: 2 * (3 + 1) / 20
  expect_equal(spacc:::.permutation_p(3, null), 0.4)
  expect_equal(spacc:::.permutation_p(17, null), 0.4)

  # the median of the null distribution: 2 * (10 + 1) / 20 capped at 1
  expect_equal(spacc:::.permutation_p(10, null), 1)
})


test_that("permutation p-value is 1 when every null value equals the observed", {
  expect_equal(spacc:::.permutation_p(5, rep(5, 19)), 1)

  # 15 of 19 null values tie with the observed, 4 lie above:
  # at or below = 15, at or above = 19, p = min(1, 2 * 16 / 20)
  expect_equal(spacc:::.permutation_p(5, c(rep(5, 15), 6:9)), 1)

  # 2 ties and 17 above: at or below = 2, p = 2 * 3 / 20
  expect_equal(spacc:::.permutation_p(5, c(5, 5, 6:22)), 0.3)
})


test_that("permutation p-value has exact size over the ranks of the observed value", {
  # Under the null the observed value takes each of the n + 1 ranks with
  # probability 1 / (n + 1); P(p <= alpha) must not exceed alpha.
  n <- 19
  values <- seq_len(n + 1)
  p_all <- vapply(values, function(r) {
    spacc:::.permutation_p(values[r], values[-r])
  }, numeric(1))
  for (alpha in c(0.1, 0.2, 0.3, 0.5)) {
    expect_lte(mean(p_all <= alpha + 1e-12), alpha + 1e-12)
  }
  # the most extreme ranks are reached with probability 2 / 20 = 0.1
  expect_equal(mean(p_all <= 0.1 + 1e-12), 0.1)
})


test_that("permutation p-value is vegan's oecosimu p-value plus 1 / (n + 1)", {
  skip_if_not_installed("vegan")
  set.seed(7)
  comm <- matrix(rbinom(15 * 10, 1, 0.4), nrow = 15)
  comm[, 1] <- 1L
  stat <- function(x) c(a = sum(x[1:5, ]), b = sum(x[1:3, 1:4]))
  ref <- vegan::oecosimu(comm, stat, method = "r00", nsimul = 99)$oecosimu
  ours <- vapply(seq_along(ref$statistic), function(i) {
    spacc:::.permutation_p(ref$statistic[i], ref$simulated[i, ])
  }, numeric(1))
  expect_equal(ours, pmin(1, ref$pval + 1 / 100), tolerance = 1e-12)
})


test_that("ses gives p = 1 at steps where observed and null curves coincide", {
  set.seed(42)
  coords <- data.frame(x = runif(12), y = runif(12))
  species <- matrix(rbinom(12 * 8, 1, 0.5), nrow = 12)
  species[1, ] <- 1L

  sac <- spacc(species, coords, n_seeds = 5, parallel = FALSE, progress = FALSE,
               seed = 1)
  result <- ses(sac, species, coords, null_model = "frequency", n_perm = 19,
                parallel = FALSE, progress = FALSE, seed = 1)

  # the frequency null keeps every species, so all curves end at 8 species
  expect_equal(unname(result$observed[12]), 8)
  expect_equal(unname(result$null_sd[12]), 0)
  expect_equal(result$p_value[12], 1)
  expect_true(all(result$p_value >= 2 / 20 & result$p_value <= 1))
})
