test_that("Coverage calculation is correct", {
  # Simple case: 10 species, each with abundance 10
  # No singletons, no doubletons -> coverage should be 1
  abundances <- rep(10, 10)
  expect_equal(spacc:::calc_coverage(abundances), 1)

  # All singletons: coverage should be low
  abundances_single <- rep(1, 10)
  cov <- spacc:::calc_coverage(abundances_single)
  expect_true(cov < 1)
  expect_true(cov > 0)
})


test_that("Coverage increases with accumulation", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rpois(30 * 15, 2), nrow = 30)

  result <- spaccCoverage(species, coords, n_seeds = 3,
                          parallel = FALSE, progress = FALSE)

  # Coverage should generally increase (allow small decreases due to singletons)
  for (seed in 1:3) {
    curve <- result$coverage[seed, ]
    final_cov <- curve[length(curve)]
    initial_cov <- curve[1]
    expect_true(final_cov >= initial_cov)
  }
})


test_that("spaccCoverage returns correct structure", {
  skip_on_cran()

  set.seed(123)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- spaccCoverage(species, coords, n_seeds = 5,
                          parallel = FALSE, progress = FALSE)

  expect_s3_class(result, "spacc_coverage")
  expect_equal(result$n_sites, 20)
  expect_equal(result$n_seeds, 5)

  expect_equal(dim(result$richness), c(5, 20))
  expect_equal(dim(result$individuals), c(5, 20))
  expect_equal(dim(result$coverage), c(5, 20))

  # Coverage should be between 0 and 1
  expect_true(all(result$coverage >= 0 & result$coverage <= 1))
})


test_that("interpolateCoverage works correctly", {
  skip_on_cran()

  set.seed(456)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rpois(30 * 15, 3), nrow = 30)

  cov_result <- spaccCoverage(species, coords, n_seeds = 5,
                               parallel = FALSE, progress = FALSE)

  interp <- interpolateCoverage(cov_result, target = c(0.8, 0.9, 0.95))

  expect_equal(ncol(interp), 3)
  expect_equal(nrow(interp), 5)

  # Interpolated values should increase with target coverage
  for (seed in 1:5) {
    if (!any(is.na(interp[seed, ]))) {
      expect_true(interp[seed, 1] <= interp[seed, 2])
      expect_true(interp[seed, 2] <= interp[seed, 3])
    }
  }
})


test_that("spaccCoverage with spacc_dist coords", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  d <- distances(coords)
  result <- spaccCoverage(species, d, n_seeds = 3,
                          parallel = FALSE, progress = FALSE, seed = 1)

  expect_s3_class(result, "spacc_coverage")
  expect_equal(result$n_seeds, 3)
})


test_that("spaccCoverage print works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result <- spaccCoverage(species, coords, n_seeds = 3,
                          parallel = FALSE, progress = FALSE, seed = 1)

  expect_output(print(result), "spacc coverage")
})


test_that("spaccCoverage summary returns data.frame", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result <- spaccCoverage(species, coords, n_seeds = 3,
                          parallel = FALSE, progress = FALSE, seed = 1)

  summ <- summary(result)
  expect_s3_class(summ, "data.frame")
  expect_true("mean_coverage" %in% names(summ))
  expect_equal(nrow(summ), 15)
})


test_that("extrapolateCoverage returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  result <- extrapolateCoverage(cov, target_coverage = c(0.95, 0.99))

  expect_s3_class(result, "spacc_coverage_ext")
  expect_equal(result$q, 0)
  expect_equal(result$target_coverage, c(0.95, 0.99))
  expect_equal(dim(result$richness), c(3, 2))
})


test_that("extrapolateCoverage print works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  result <- extrapolateCoverage(cov, target_coverage = c(0.95, 0.99))

  expect_output(print(result), "Coverage-based extrapolation")
})


test_that("interpolateCoverage returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  result <- interpolateCoverage(cov, target = c(0.90, 0.95))

  expect_s3_class(result, "data.frame")
  expect_equal(ncol(result), 2)
  expect_equal(nrow(result), 3)
  expect_equal(names(result), c("C90", "C95"))
})


test_that("extrapolateCoverage returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  ext <- extrapolateCoverage(cov, target_coverage = c(0.95, 0.99))

  expect_s3_class(ext, "spacc_coverage_ext")
  expect_equal(ext$target_coverage, c(0.95, 0.99))
  expect_equal(nrow(ext$richness), 3)
  expect_equal(ncol(ext$richness), 2)
})


test_that("extrapolateCoverage with q=1 works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccHillCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  ext <- extrapolateCoverage(cov, target_coverage = c(0.99), q = 1)

  expect_s3_class(ext, "spacc_coverage_ext")
  expect_equal(ext$q, 1)
})


test_that("extrapolateCoverage with q=2 works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccHillCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  ext <- extrapolateCoverage(cov, target_coverage = c(0.99), q = 2)

  expect_s3_class(ext, "spacc_coverage_ext")
  expect_equal(ext$q, 2)
})


test_that("extrapolateCoverage print works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  ext <- extrapolateCoverage(cov, target_coverage = c(0.95, 0.99))

  expect_output(print(ext), "Coverage-based extrapolation")
})


test_that("extrapolateCoverage summary returns data.frame", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  ext <- extrapolateCoverage(cov, target_coverage = c(0.95, 0.99))

  summ <- summary(ext)
  expect_s3_class(summ, "data.frame")
  expect_true("mean_richness" %in% names(summ))
})


test_that("extrapolateCoverage plot returns ggplot", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  ext <- extrapolateCoverage(cov, target_coverage = c(0.95, 0.99))

  p <- plot(ext)
  expect_s3_class(p, "ggplot")
})


test_that("plot.spacc_coverage with different xaxis works", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  p1 <- plot(cov, xaxis = "coverage")
  expect_s3_class(p1, "ggplot")

  p2 <- plot(cov, xaxis = "individuals")
  expect_s3_class(p2, "ggplot")
})


test_that("plot.spacc_coverage map errors without map data", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  expect_error(plot(cov, type = "map"), "map")
})


test_that("as_sf.spacc_coverage errors without map data", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  cov <- spaccCoverage(species, coords, n_seeds = 3,
                        parallel = FALSE, progress = FALSE, seed = 1)

  expect_error(as_sf(cov), "map")
})


# ============================================================================
# Chiu (2023) sample-based coverage estimator
# ============================================================================

test_that("calc_chiu_coverage returns correct values", {
  # Q1=2, Q2=1, G1=8, n+=100, T=10
  # a0_hat = (9/10) * 8 * 2 / (2*1) = 7.2
  # C = 100 / 107.2 ~ 0.9328
  abundances <- c(5, 3, 20, 30, 42)
  incidences <- as.integer(c(1, 1, 2, 5, 8))
  C <- spacc:::calc_chiu_coverage(abundances, incidences, 10L, Inf)
  expect_equal(C, 100 / 107.2, tolerance = 0.001)
})


test_that("calc_chiu_coverage handles edge cases", {
  # No uniques -> coverage = 1
  C <- spacc:::calc_chiu_coverage(c(10, 20), as.integer(c(3, 5)), 5L, Inf)
  expect_equal(C, 1.0)

  # Single site -> coverage = 0
  C <- spacc:::calc_chiu_coverage(c(5, 3), as.integer(c(1, 1)), 1L, Inf)
  expect_equal(C, 0.0)
})


test_that("spaccCoverage with coverage='chiu' returns correct structure", {
  skip_on_cran()

  set.seed(123)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- spaccCoverage(species, coords, n_seeds = 5,
                          coverage = "chiu",
                          parallel = FALSE, progress = FALSE)

  expect_s3_class(result, "spacc_coverage")
  expect_equal(result$coverage_type, "chiu")
  expect_equal(result$n_sites, 20)
  expect_equal(result$n_seeds, 5)
  expect_equal(dim(result$richness), c(5, 20))
  expect_equal(dim(result$coverage), c(5, 20))

  # Coverage should be between 0 and 1

  expect_true(all(result$coverage >= 0 & result$coverage <= 1))
})


test_that("spaccCoverage chiu coverage increases with accumulation", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rpois(30 * 15, 2), nrow = 30)

  result <- spaccCoverage(species, coords, n_seeds = 3,
                          coverage = "chiu",
                          parallel = FALSE, progress = FALSE)

  # Final coverage should be >= initial coverage
  for (s in 1:3) {
    curve <- result$coverage[s, ]
    expect_true(curve[length(curve)] >= curve[1])
  }
})


test_that("spaccCoverage default coverage is 'chao'", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result <- spaccCoverage(species, coords, n_seeds = 3,
                          parallel = FALSE, progress = FALSE)

  expect_equal(result$coverage_type, "chao")
})


test_that("spaccCoverage print shows coverage type", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rpois(15 * 8, 3), nrow = 15)

  result_chiu <- spaccCoverage(species, coords, n_seeds = 3,
                                coverage = "chiu",
                                parallel = FALSE, progress = FALSE)

  expect_output(print(result_chiu), "Chiu 2023")

  result_chao <- spaccCoverage(species, coords, n_seeds = 3,
                                coverage = "chao",
                                parallel = FALSE, progress = FALSE)

  expect_output(print(result_chao), "Chao-Jost 2012")
})


test_that("interpolateCoverage works with chiu coverage", {
  skip_on_cran()

  set.seed(456)
  coords <- data.frame(x = runif(30), y = runif(30))
  species <- matrix(rpois(30 * 15, 3), nrow = 30)

  cov_result <- spaccCoverage(species, coords, n_seeds = 5,
                               coverage = "chiu",
                               parallel = FALSE, progress = FALSE)

  interp <- interpolateCoverage(cov_result, target = c(0.8, 0.9, 0.95))

  expect_equal(ncol(interp), 3)
  expect_equal(nrow(interp), 5)
})


test_that("spaccCoverage chiu works with parallel", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rpois(20 * 10, 3), nrow = 20)

  result <- spaccCoverage(species, coords, n_seeds = 5,
                          coverage = "chiu",
                          parallel = TRUE, n_cores = 2,
                          progress = FALSE, seed = 1)

  expect_s3_class(result, "spacc_coverage")
  expect_true(all(result$coverage >= 0 & result$coverage <= 1))
})


# Chiu (2023) coverage for sites drawn without replacement
test_that("calc_chiu_coverage with n_units uses the MoRE undetected richness", {
  abundances <- c(5, 3, 20, 30, 42)
  incidences <- as.integer(c(1, 1, 2, 5, 8))
  # 10 of 20 units: f0 = 0.9 * 0.5 * 2^2 / (1 + 0.5 * 1) = 1.2, a0 = f0 * G1 / Q1
  f0 <- 0.9 * 0.5 * 4 / 1.5
  expect_equal(spacc:::calc_chiu_coverage(abundances, incidences, 10L, 20),
               100 / (100 + f0 * 8 / 2))
  expect_equal(spacc:::cpp_more_undetected(2L, 1L, 10L, 0.5), f0)
  expect_equal(spacc:::calc_chiu_coverage(abundances, incidences, 10L, 10), 1)
})

test_that("spaccCoverage(n_units = ) reaches full coverage at a census", {
  set.seed(3)
  coords <- data.frame(x = runif(25), y = runif(25))
  species <- matrix(rpois(25 * 15, 0.4), nrow = 25)
  species[, 15] <- c(3L, rep(0L, 24))
  args <- list(species, coords, n_seeds = 4, coverage = "chiu",
               parallel = FALSE, progress = FALSE, seed = 1)

  wr <- do.call(spaccCoverage, args)
  inf <- do.call(spaccCoverage, c(args, n_units = Inf))
  census <- do.call(spaccCoverage, c(args, n_units = 25))
  grid <- do.call(spaccCoverage, c(args, n_units = 40))

  expect_equal(inf$coverage, wr$coverage)
  expect_null(inf$n_units)
  expect_equal(census$coverage[, 25], rep(1, 4))
  expect_equal(grid$n_units, 40)
  expect_lt(max(wr$coverage[, 25]), 1)
  expect_output(print(grid), "Chiu 2023, 40 units")
})

test_that("spaccCoverage(n_units = ) validates its input", {
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rpois(10 * 5, 2), nrow = 10)
  expect_error(spaccCoverage(species, coords, n_seeds = 2, n_units = 20, progress = FALSE),
               "coverage = \"chiu\"")
  expect_error(spaccCoverage(species, coords, n_seeds = 2, coverage = "chiu",
                             n_units = 5, progress = FALSE),
               "at least the number of sampled units")
})


# Targets below the first site, labels, f2 = 0 --------------------------------

test_that("coverage without doubletons follows Chao & Jost as in iNEXT", {
  # n = 11, f1 = 8, f2 = 0: C = 1 - f1/n (n-1)(f1-1) / ((n-1)(f1-1) + 2)
  x <- c(3, 1, 1, 1, 1, 1, 1, 1, 1)
  expect_equal(spacc:::calc_coverage(x), 1 - 8 / 11 * 70 / 72)
  # with doubletons: n = 8, f1 = 2, f2 = 1
  expect_equal(spacc:::calc_coverage(c(4, 2, 1, 1)), 1 - 2 / 8 * 14 / 16)
  # the curve and the rarefaction of the same sample agree at the sample size
  expect_equal(spacc:::calc_coverage(x),
               spacc:::calc_hill_at_size(x, sum(x), 0)$coverage)

  skip_if_not_installed("iNEXT")
  expect_equal(spacc:::calc_coverage(x), iNEXT::DataInfo(x)$SC, tolerance = 1e-3)
})


test_that("interpolateCoverage rarefies the first site below its coverage", {
  # First site: two species with two individuals each. A subsample of one
  # individual has coverage 1/3 and 1 species; of two, coverage 2/3 and 5/3.
  x <- rbind(c(2, 2, 0, 0), c(2, 2, 3, 1))
  coords <- data.frame(x = c(0, 1), y = 0)
  cov <- spaccCoverage(x, coords, n_seeds = 2, parallel = FALSE, progress = FALSE, seed = 1)
  from_first <- which(cov$richness[, 1] == 2)[1]
  expect_equal(cov$coverage[from_first, 1], 1)

  interp <- interpolateCoverage(cov, target = c(1 / 3, 2 / 3))
  expect_equal(as.numeric(interp[from_first, ]), c(1, 5 / 3), tolerance = 1e-6)
})


test_that("interpolateCoverage below the first site matches iNEXT::estimateD", {
  skip_if_not_installed("iNEXT")

  set.seed(1)
  x <- matrix(rpois(30 * 20, 0.6), 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  cov <- spaccCoverage(x, coords, n_seeds = 3, parallel = FALSE, progress = FALSE, seed = 2)
  target <- 0.2
  expect_true(all(cov$coverage[, 1] > target))

  interp <- interpolateCoverage(cov, target = target)[, 1]
  # the old behaviour returned the richness of the whole first site
  expect_true(all(interp < cov$richness[, 1]))
  for (s in 1:3) {
    first <- cov$first_site[s, ]
    ref <- suppressWarnings(iNEXT::estimateD(first[first > 0], q = 0, datatype = "abundance",
                                             base = "coverage", level = target, nboot = 0))
    expect_equal(interp[s], ref$qD, tolerance = 1e-4)
  }

  # continuous at the coverage of the first site
  just_below <- vapply(1:3, function(s) {
    spacc:::.curve_at_coverage(cov$richness[s, ], cov$coverage[s, ], cov$first_site[s, ],
                               cov$coverage[s, 1] - 1e-9, 0)
  }, numeric(1))
  expect_equal(just_below, as.numeric(cov$richness[, 1]), tolerance = 1e-6)
})


test_that("spaccHillCoverage standardises below the first site by rarefaction", {
  set.seed(1)
  x <- matrix(rpois(30 * 20, 0.6), 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  hc <- spaccHillCoverage(x, coords, q = c(0, 1), n_seeds = 3, target_coverage = 0.2,
                          parallel = FALSE, progress = FALSE, seed = 2)
  for (s in 1:3) {
    expect_equal(unname(hc$standardized[[1]][s, 1]),
                 spacc:::calc_hill_at_coverage(as.numeric(hc$first_site[s, ]), 0.2, 0)$hill[1, 1])
    expect_lt(hc$standardized[[2]][s, 1], hc$hills[[2]][s, 1])
  }
  ext <- extrapolateCoverage(hc, target_coverage = 0.2, q = 1)
  expect_equal(unname(ext$richness[, 1]), unname(hc$standardized[[2]][, 1]))
})


test_that("extrapolateCoverage prints distinct labels for distinct targets", {
  set.seed(1)
  x <- matrix(rpois(30 * 20, 0.6), 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  cov <- spaccCoverage(x, coords, n_seeds = 3, parallel = FALSE, progress = FALSE, seed = 2)
  ext <- extrapolateCoverage(cov, target_coverage = c(0.99, 0.999, 0.9999))
  out <- capture.output(print(ext))
  expect_true(any(grepl("C=99%:", out, fixed = TRUE)))
  expect_true(any(grepl("C=99.9%:", out, fixed = TRUE)))
  expect_true(any(grepl("C=99.99%:", out, fixed = TRUE)))
  expect_equal(colnames(ext$richness), c("C99", "C99.9", "C99.99"))
})
