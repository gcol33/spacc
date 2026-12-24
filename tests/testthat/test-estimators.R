test_that("chao1 returns correct structure", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  result <- chao1(species)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "chao1")
  expect_true(is.numeric(result$estimate))
  expect_true(is.numeric(result$se))
  expect_true(is.numeric(result$lower))
  expect_true(is.numeric(result$upper))
  expect_true(is.numeric(result$S_obs))
})


test_that("chao1 estimate >= S_obs", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  result <- chao1(species)
  expect_true(result$estimate >= result$S_obs)
})


test_that("chao1 handles f2 = 0 edge case", {
  # Create data where all species have abundance >= 2
  species <- matrix(0, nrow = 10, ncol = 5)
  species[1:3, 1] <- 1  # f1 = 1 (singleton)
  species[1:5, 2] <- 3
  species[1:8, 3] <- 4
  species[1:10, 4] <- 5
  species[1:10, 5] <- 6
  # Pool: sp1 = 3, sp2 = 15, sp3 = 32, sp4 = 50, sp5 = 60 -> f2 = 0

  result <- chao1(species)
  expect_s3_class(result, "spacc_estimate")
  expect_true(result$estimate >= result$S_obs)
})


test_that("chao2 returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- chao2(species)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "chao2")
  expect_true(result$estimate >= result$S_obs)
})


test_that("chao2 uses incidence data", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- chao2(species)
  expect_true("Q1" %in% names(result$details))
  expect_true("Q2" %in% names(result$details))
})


test_that("ace returns correct structure", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  result <- ace(species)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "ace")
  expect_true(result$estimate >= result$S_obs)
})


test_that("ace handles no rare species", {
  # All species have high abundance
  species <- matrix(rpois(50 * 10, 20), nrow = 50)

  result <- ace(species, threshold = 10)
  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimate, result$S_obs)
})


test_that("jackknife order 1 returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- jackknife(species, order = 1)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "jackknife1")
  expect_true(result$estimate >= result$S_obs)
})


test_that("jackknife order 2 returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- jackknife(species, order = 2)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "jackknife2")
  expect_true(result$estimate >= result$S_obs)
})


test_that("jackknife rejects invalid order", {
  species <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  expect_error(jackknife(species, order = 3), "order must be 1 or 2")
})


test_that("bootstrap_richness returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- bootstrap_richness(species)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "bootstrap")
  expect_true(result$estimate >= result$S_obs)
})


test_that("single-site data works", {
  species <- matrix(c(5, 3, 0, 1, 2), nrow = 1)

  result <- chao1(species)
  expect_s3_class(result, "spacc_estimate")
  expect_true(result$estimate >= result$S_obs)
})


test_that("print.spacc_estimate works", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)
  result <- chao1(species)

  expect_output(print(result), "Richness Estimator")
  expect_output(print(result), "Observed species")
})


test_that("summary.spacc_estimate returns data.frame", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)
  result <- chao1(species)

  summ <- summary(result)
  expect_s3_class(summ, "data.frame")
  expect_true("estimate" %in% names(summ))
})


test_that("as.data.frame.spacc_estimate works", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)
  result <- chao1(species)

  df <- as.data.frame(result)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 1)
})


test_that("plot.spacc_estimate works", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)
  result <- chao1(species)

  p <- plot(result)
  expect_s3_class(p, "ggplot")
})


# iChao1 / iChao2 tests -------------------------------------------------------

test_that("iChao1 returns correct structure", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  result <- iChao1(species)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "iChao1")
  expect_true(is.numeric(result$estimate))
  expect_true(is.numeric(result$se))
  expect_true(is.numeric(result$lower))
  expect_true(is.numeric(result$upper))
})


test_that("iChao1 estimate >= S_obs", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  result <- iChao1(species)
  expect_true(result$estimate >= result$S_obs)
})


test_that("iChao1 estimate >= chao1 estimate", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  r_ichao1 <- iChao1(species)
  r_chao1 <- chao1(species)
  expect_true(r_ichao1$estimate >= r_chao1$estimate - 1e-10)
})


test_that("iChao1 collapses to chao1 when f4 = 0", {
  # Create data where no species has total abundance 4
  species <- matrix(0, nrow = 10, ncol = 6)
  species[1, 1] <- 1   # f1 = 1
  species[1:2, 2] <- 1  # f2: abundance = 2
  species[1:3, 3] <- 1  # f3: abundance = 3
  species[1:5, 4] <- 2  # abundance = 10
  species[1:6, 5] <- 3  # abundance = 18
  species[1:8, 6] <- 5  # abundance = 40

  result <- iChao1(species)
  ref <- chao1(species)
  expect_equal(result$estimate, ref$estimate)
})


test_that("iChao1 details fields present", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  result <- iChao1(species)
  expect_true(all(c("f1", "f2", "f3", "f4") %in% names(result$details)))
})


test_that("iChao2 returns correct structure", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- iChao2(species)

  expect_s3_class(result, "spacc_estimate")
  expect_equal(result$estimator, "iChao2")
  expect_true(is.numeric(result$estimate))
})


test_that("iChao2 estimate >= S_obs", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- iChao2(species)
  expect_true(result$estimate >= result$S_obs)
})


test_that("iChao2 estimate >= chao2 estimate", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  r_ichao2 <- iChao2(species)
  r_chao2 <- chao2(species)
  expect_true(r_ichao2$estimate >= r_chao2$estimate - 1e-10)
})


test_that("iChao2 collapses to chao2 when Q4 = 0", {
  # Matrix where no species appears at exactly 4 sites
  species <- matrix(0, nrow = 10, ncol = 6)
  species[1, 1] <- 1     # Q1 = 1 (1 site)
  species[1:2, 2] <- 1   # Q2: 2 sites
  species[1:3, 3] <- 1   # Q3: 3 sites
  species[1:5, 4] <- 1   # 5 sites
  species[1:6, 5] <- 1   # 6 sites
  species[1:8, 6] <- 1   # 8 sites

  result <- iChao2(species)
  ref <- chao2(species)
  expect_equal(result$estimate, ref$estimate)
})


test_that("iChao2 details fields present", {
  set.seed(42)
  species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

  result <- iChao2(species)
  expect_true(all(c("Q1", "Q2", "Q3", "Q4", "n_sites") %in% names(result$details)))
})


test_that("iChao1 and iChao2 CI lower bound >= S_obs", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  r1 <- iChao1(species)
  r2 <- iChao2(species)

  expect_true(r1$lower >= r1$S_obs - 1e-10)
  expect_true(r2$lower >= r2$S_obs - 1e-10)
})


test_that("CI lower bound >= S_obs", {
  set.seed(42)
  species <- matrix(rpois(50 * 30, 2), nrow = 50)

  r1 <- chao1(species)
  r2 <- chao2(species)
  r3 <- ace(species)
  r4 <- jackknife(species)
  r5 <- bootstrap_richness(species)

  expect_true(r1$lower >= r1$S_obs - 1e-10)
  expect_true(r2$lower >= r2$S_obs - 1e-10)
  expect_true(r3$lower >= r3$S_obs - 1e-10)
  expect_true(r4$lower >= r4$S_obs - 1e-10)
  expect_true(r5$lower >= r5$S_obs - 1e-10)
})


# Standard errors and intervals against published formulas -------------------

# One abundance sample and one incidence sample with known frequency counts.
# The SpadeR values quoted below are from SpadeR 0.1.1, ChaoSpecies().
ref_abundance <- function() {
  matrix(c(rep(1, 12), rep(2, 7), rep(3, 5), rep(4, 3), rep(5, 2),
           6, 7, 8, 9, 12, 15, 21, 30, 44), nrow = 1)
}
ref_incidence <- function() {
  inc <- c(rep(1, 9), rep(2, 5), rep(3, 4), rep(4, 2), 5, 6, 8, 10, 12)
  pa <- matrix(0L, 12, length(inc))
  for (k in seq_along(inc)) pa[((k + seq_len(inc[k]) - 2) %% 12) + 1, k] <- 1L
  pa
}
# Delta-method standard error from a numerical gradient in the frequency counts
fd_se <- function(estimate_fun, counts, n_other) {
  h <- 1e-5
  gradient <- vapply(seq_along(counts), function(j) {
    step <- replace(numeric(length(counts)), j, h)
    (estimate_fun(counts + step) - estimate_fun(counts - step)) / (2 * h)
  }, numeric(1))
  spacc:::.frequency_se(c(gradient, 1), c(counts, n_other), estimate_fun(counts))
}


test_that("chao1 uses the Chao (1987) variance", {
  # f1 = 12, f2 = 7: S = 38 + 144/14, var = f2 (r^2/2 + r^3 + r^4/4), r = f1/f2
  result <- chao1(ref_abundance())
  r <- 12 / 7
  expect_equal(result$estimate, 38 + 144 / 14)
  expect_equal(result$se, sqrt(7 * (r^2 / 2 + r^3 + r^4 / 4)))

  # iNEXT and SpadeR report 7.756 with the factor (n - 1) / n on the
  # undetected term, n = 230 individuals
  skip_if_not_installed("iNEXT")
  ref <- iNEXT::ChaoRichness(as.numeric(ref_abundance()))
  expect_equal(result$se, ref$Est_s.e., tolerance = 0.01)
})


test_that("ace standard error is the delta-method one of Chao & Lee", {
  x <- ref_abundance()
  # SpadeR: 46.314 (5.502), 48.635 (6.380), 52.593 (8.164) for k = 5, 10, 20
  expect_equal(ace(x, threshold = 5)$estimate, 46.314, tolerance = 1e-4)
  expect_equal(ace(x, threshold = 5)$se, 5.502, tolerance = 1e-3)
  expect_equal(ace(x, threshold = 10)$estimate, 48.635, tolerance = 1e-4)
  expect_equal(ace(x, threshold = 10)$se, 6.380, tolerance = 1e-3)
  expect_equal(ace(x, threshold = 20)$estimate, 52.593, tolerance = 1e-4)
  expect_equal(ace(x, threshold = 20)$se, 8.164, tolerance = 1e-3)

  # the analytic derivatives against a numerical gradient
  totals <- as.numeric(x)
  counts <- tabulate(totals[totals <= 10], 10)
  n_abundant <- sum(totals > 10)
  ace_from_counts <- function(f) {
    i <- seq_along(f)
    n_rare <- sum(i * f)
    C <- 1 - f[1] / n_rare
    G <- sum(f) / C * sum(i * (i - 1) * f) / (n_rare * (n_rare - 1))
    n_abundant + sum(f) / C + f[1] / C * max(G - 1, 0)
  }
  expect_equal(ace(x)$se, fd_se(ace_from_counts, counts, n_abundant), tolerance = 1e-6)
})


test_that("jackknife standard errors follow Burnham & Overton", {
  pa <- ref_incidence()
  n <- 12; Q1 <- 9; Q2 <- 5
  j1 <- jackknife(pa, order = 1)
  j2 <- jackknife(pa, order = 2)

  # var = sum(a_i^2 Q_i) - S_jack, a_i the coefficient of Q_i in the estimate
  a1 <- 1 + (n - 1) / n
  expect_equal(j1$estimate, 25 + Q1 * (n - 1) / n)
  expect_equal(j1$se, sqrt(a1^2 * Q1 + (25 - Q1) - j1$estimate))
  b1 <- 1 + (2 * n - 3) / n
  b2 <- 1 - (n - 2)^2 / (n * (n - 1))
  expect_equal(j2$se, sqrt(b1^2 * Q1 + b2^2 * Q2 + (25 - Q1 - Q2) - j2$estimate))

  # SpadeR: 33.250 (3.976) and 36.962 (6.511)
  expect_equal(c(j1$estimate, j1$se), c(33.250, 3.976), tolerance = 1e-3)
  expect_equal(c(j2$estimate, j2$se), c(36.962, 6.511), tolerance = 1e-3)

  # a standard error of the size of the correction, not of the estimate
  expect_lt(j1$se, j1$estimate - j1$S_obs)
  expect_true(j1$lower <= j1$estimate && j1$estimate <= j1$upper)
})


test_that("bootstrap_richness interval is centred on the estimate", {
  pa <- ref_incidence()
  result <- bootstrap_richness(pa)

  # Smith & van Belle (1984) variance, written out pair by pair
  n <- nrow(pa)
  missed <- (1 - colSums(pa) / n)^n
  variance <- sum(missed * (1 - missed))
  for (i in seq_len(ncol(pa))) {
    for (j in seq_len(ncol(pa))) {
      if (i != j) {
        both_absent <- sum(pa[, i] == 0 & pa[, j] == 0) / n
        variance <- variance + both_absent^n - missed[i] * missed[j]
      }
    }
  }
  expect_equal(result$estimate, 25 + sum(missed))
  expect_equal(result$se, sqrt(variance))
  expect_equal(result$upper, result$estimate + 1.96 * result$se)
  expect_true(result$lower <= result$estimate && result$estimate <= result$upper)

  skip_if_not_installed("vegan")
  ref <- vegan::specpool(pa)
  expect_equal(result$estimate, ref$boot)
  expect_equal(result$se, ref$boot.se)
})


test_that("iChao2 carries the sample-size factors of Chiu et al. (2014)", {
  pa <- ref_incidence()
  t <- 12
  Q <- c(9, 5, 4, 2)
  ichao2 <- function(Q) {
    25 - sum(c(9, 5, 4, 2)) + sum(Q) + (t - 1) / t * Q[1]^2 / (2 * Q[2]) +
      (t - 3) / (4 * t) * Q[3] / Q[4] *
      max(Q[1] - (t - 3) / (2 * (t - 1)) * Q[2] * Q[3] / Q[4], 0)
  }
  result <- iChao2(pa)
  expect_equal(result$estimate, ichao2(Q))
  # SpadeR: 34.266
  expect_equal(result$estimate, 34.266, tolerance = 1e-4)
  expect_equal(result$se, fd_se(ichao2, Q, 25 - sum(Q)), tolerance = 1e-6)
  expect_gte(result$estimate, chao2(pa)$estimate)
})


test_that("iChao1 standard error is the delta-method one and collapses to Chao1", {
  x <- ref_abundance()
  f <- c(12, 7, 5, 3)
  ichao1 <- function(f) {
    38 - sum(c(12, 7, 5, 3)) + sum(f) + f[1]^2 / (2 * f[2]) +
      f[3] / (4 * f[4]) * max(f[1] - f[2] * f[3] / (2 * f[4]), 0)
  }
  result <- iChao1(x)
  expect_equal(result$estimate, ichao1(f))
  expect_equal(result$se, fd_se(ichao1, f, 38 - sum(f)), tolerance = 1e-6)

  # no quadrupletons: Chao1 with its standard error
  no_f4 <- matrix(c(1, 1, 1, 2, 2, 3, 6, 9), nrow = 1)
  expect_equal(iChao1(no_f4)$estimate, chao1(no_f4)$estimate)
  expect_equal(iChao1(no_f4)$se, chao1(no_f4)$se)
})


test_that("jackknife of a single site is the observed richness", {
  one_site <- matrix(c(1, 0, 3, 1), nrow = 1)
  for (order in 1:2) {
    result <- jackknife(one_site, order = order)
    expect_equal(result$estimate, 3)
    expect_equal(result$se, 0)
    expect_equal(c(result$lower, result$upper), c(3, 3))
  }
})
