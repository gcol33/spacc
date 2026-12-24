test_that("ses returns correct structure for spacc", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  expect_s3_class(result, "spacc_ses")
  expect_true(is.numeric(result$ses))
  expect_true(is.numeric(result$p_value))
  expect_true(is.numeric(result$null_mean))
  expect_true(is.numeric(result$null_sd))
  expect_equal(result$null_model, "frequency")
  expect_equal(result$input_class, "spacc")
})


test_that("p-values in [0, 1]", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  expect_true(all(result$p_value >= 0))
  expect_true(all(result$p_value <= 1))
})


test_that("null models preserve row marginals (richness)", {
  set.seed(42)
  m <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  row_sums_orig <- rowSums(m)

  null_m <- spacc:::randomize_matrix(m, "richness")
  expect_equal(rowSums(null_m), row_sums_orig)
})


test_that("null models preserve column marginals (frequency)", {
  set.seed(42)
  m <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  col_sums_orig <- colSums(m)

  null_m <- spacc:::randomize_matrix(m, "frequency")
  expect_equal(colSums(null_m), col_sums_orig)
})


test_that("independent swap preserves both marginals", {
  set.seed(42)
  m <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  row_sums_orig <- rowSums(m)
  col_sums_orig <- colSums(m)

  null_m <- spacc:::randomize_matrix(m, "both")
  expect_equal(rowSums(null_m), row_sums_orig)
  expect_equal(colSums(null_m), col_sums_orig)
})


test_that("curveball preserves both marginals", {
  set.seed(42)
  m <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  row_sums_orig <- rowSums(m)
  col_sums_orig <- colSums(m)

  null_m <- spacc:::randomize_matrix(m, "curveball")
  expect_equal(rowSums(null_m), row_sums_orig)
  expect_equal(colSums(null_m), col_sums_orig)
})


test_that("torus shift produces valid binary matrix", {
  set.seed(42)
  m <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  coords <- data.frame(x = runif(20), y = runif(20))

  null_m <- spacc:::randomize_matrix(m, "torus", coords = coords)
  # Result should be a valid binary matrix of same dimensions
  expect_equal(dim(null_m), dim(m))
  expect_true(all(null_m %in% c(0L, 1L)))
  # Each row in null is a row from original (permuted assignment)
  # Row richness values come from original rows
  expect_true(all(rowSums(null_m) %in% rowSums(m)))
})


test_that("spatial_swap preserves both marginals", {
  set.seed(42)
  m <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)
  coords <- data.frame(x = runif(20), y = runif(20))
  row_sums_orig <- rowSums(m)
  col_sums_orig <- colSums(m)

  null_m <- spacc:::randomize_matrix(m, "spatial_swap", coords = coords)
  expect_equal(rowSums(null_m), row_sums_orig)
  expect_equal(colSums(null_m), col_sums_orig)
})


test_that("ses with torus null model works", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, null_model = "torus", n_perm = 9, progress = FALSE)

  expect_s3_class(result, "spacc_ses")
  expect_equal(result$null_model, "torus")
})


test_that("ses with spatial_swap null model works", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, null_model = "spatial_swap", n_perm = 9, progress = FALSE)

  expect_s3_class(result, "spacc_ses")
  expect_equal(result$null_model, "spatial_swap")
})


test_that("spatial null models require coords", {
  set.seed(42)
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  # Create a spacc object without coords
  result <- structure(
    list(curves = matrix(1:10, nrow = 1), n_seeds = 1, n_sites = 10,
         n_species = 8, method = "knn", distance = "euclidean",
         coords = NULL),
    class = "spacc"
  )

  expect_error(ses(result, species, null_model = "torus", n_perm = 9),
               "requires coords")
})


test_that("ses works with spacc_alpha", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rpois(10 * 8, 3), nrow = 10)

  alpha <- alphaDiversity(species, q = c(0, 1), coords = coords)
  result <- ses(alpha, species, n_perm = 9, progress = FALSE)

  expect_s3_class(result, "spacc_ses")
  expect_equal(result$input_class, "spacc_alpha")
})


test_that("ses rejects unsupported class", {
  x <- list()
  class(x) <- "spacc_fake"
  species <- matrix(1, 5, 5)

  expect_error(ses(x, species), "does not support class")
})


test_that("print.spacc_ses works", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  expect_output(print(result), "Standardized Effect Size")
  expect_output(print(result), "Null model")
})


test_that("summary.spacc_ses returns data.frame", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  summ <- summary(result)
  expect_s3_class(summ, "data.frame")
  expect_true("ses" %in% names(summ))
  expect_true("p_value" %in% names(summ))
})


test_that("as.data.frame.spacc_ses works", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  df <- as.data.frame(result)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), length(result$ses))
})


test_that("plot.spacc_ses curve works", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  p <- plot(result)
  expect_s3_class(p, "ggplot")
})


test_that("plot.spacc_ses histogram works", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  p <- plot(result, type = "histogram")
  expect_s3_class(p, "ggplot")
})


test_that("ses seed argument gives reproducible results", {
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  set.seed(42)
  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)

  r1 <- ses(sac, species, n_perm = 9, seed = 123, progress = FALSE)
  r2 <- ses(sac, species, n_perm = 9, seed = 123, progress = FALSE)

  expect_equal(r1$ses, r2$ses)
})


test_that("ses stores coords", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  expect_false(is.null(result$coords))
  expect_equal(nrow(result$coords), 10)
})


test_that("plot.spacc_ses map works for per-site input", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rpois(10 * 8, 3), nrow = 10)

  alpha <- alphaDiversity(species, q = c(0, 1), coords = coords)
  result <- ses(alpha, species, n_perm = 9, progress = FALSE)

  p <- plot(result, type = "map")
  expect_s3_class(p, "ggplot")

  p2 <- plot(result, type = "map", metric_map = "p_value")
  expect_s3_class(p2, "ggplot")
})


test_that("plot.spacc_ses map errors without coords", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  set.seed(42)
  species <- matrix(rpois(10 * 8, 3), nrow = 10)

  alpha <- alphaDiversity(species, q = c(0, 1))
  # alpha without coords => plain data.frame, not spacc_alpha
  # Manually create a spacc_ses without coords for testing
  result <- structure(
    list(ses = rnorm(10), p_value = runif(10), coords = NULL,
         metric = "test", null_model = "frequency", n_valid = 9,
         input_class = "spacc_alpha"),
    class = "spacc_ses"
  )

  expect_error(plot(result, type = "map"), "No coordinates")
})


test_that("as_sf.spacc_ses works for per-site input", {
  skip_if_not_installed("sf")

  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rpois(10 * 8, 3), nrow = 10)

  alpha <- alphaDiversity(species, q = c(0, 1), coords = coords)
  result <- ses(alpha, species, n_perm = 9, progress = FALSE)

  sf_obj <- as_sf(result)
  expect_s3_class(sf_obj, "sf")
  expect_true("ses" %in% names(sf_obj))
  expect_true("p_value" %in% names(sf_obj))
})


test_that("as_sf.spacc_ses errors for curve-based input", {
  set.seed(42)
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 8, 1, 0.4), nrow = 10)

  sac <- spacc(species, coords, n_seeds = 5, progress = FALSE)
  result <- ses(sac, species, n_perm = 9, progress = FALSE)

  expect_error(as_sf(result), "per-site")
})


test_that("ses runs on spaccBeta objects with the distance they used", {
  set.seed(1)
  coords <- data.frame(x = runif(25), y = runif(25))
  species <- matrix(rbinom(25 * 12, 1, 0.4), 25)
  b <- spaccBeta(species, coords, n_seeds = 4, method = "nn_walk", seed = 1,
                 parallel = FALSE, progress = FALSE)
  expect_identical(b$distance_type, "euclidean")
  result <- ses(b, species, n_perm = 9, parallel = FALSE, progress = FALSE,
                seed = 1)
  expect_identical(result$n_valid, 9L)
})


test_that("ses null curves keep the ordering settings of the observed curve", {
  set.seed(1)
  coords <- data.frame(x = runif(25), y = runif(25))
  species <- matrix(rbinom(25 * 12, 1, 0.4), 25)
  years <- rep(1:5, each = 5)

  st <- spacc(species, coords, n_seeds = 4, method = "nn_walk", time = years,
              w_time = 100, seed = 1, parallel = FALSE, progress = FALSE)
  null <- spacc:::rerun_analysis(st, species, coords, FALSE, 1L)
  expect_equal(null$time, years)
  within_year <- apply(null$orders[, 1:5], 1, function(o) length(unique(years[o])) == 1)
  expect_true(all(within_year))

  g <- spacc(species, coords, n_seeds = 4, method = "gaussian", sigma = 0.01,
             seed = 1, parallel = FALSE, progress = FALSE)
  expect_equal(spacc:::rerun_analysis(g, species, coords, FALSE, 1L)$sigma, 0.01)

  cone <- spacc(species, coords, n_seeds = 4, method = "cone", cone_width = 0.2,
                seed = 1, parallel = FALSE, progress = FALSE)
  expect_equal(spacc:::rerun_analysis(cone, species, coords, FALSE, 1L)$cone_width, 0.2)
})


test_that("the torus null shifts sites that lie on one line", {
  set.seed(1)
  n <- 20
  pa <- diag(n)
  for (coords in list(data.frame(x = seq_len(n), y = 5),
                      data.frame(x = 5, y = seq_len(n)))) {
    shifted <- replicate(50, spacc:::torus_shift(pa, coords), simplify = FALSE)
    expect_false(anyNA(unlist(shifted)))
    moved <- vapply(shifted, function(m) !identical(m, pa), logical(1))
    expect_gt(sum(moved), 25)
    # neighbours stay neighbours except at the wrap
    steps <- vapply(shifted, function(m) {
      site <- max.col(m, ties.method = "first")
      sum(diff(site) %in% 0:2)
    }, numeric(1))
    expect_true(all(steps >= n - 2))
  }

  species <- matrix(rbinom(n * 10, 1, 0.4), nrow = n)
  line <- data.frame(x = seq_len(n), y = 5)
  sac <- spacc(species, line, n_seeds = 3, parallel = FALSE, progress = FALSE)
  result <- ses(sac, species, null_model = "torus", n_perm = 9, parallel = FALSE,
                progress = FALSE, seed = 1)
  expect_identical(result$n_valid, 9L)
})


test_that("spatial null models check the positions they read", {
  set.seed(1)
  coords <- data.frame(x = runif(12), y = runif(12))
  species <- matrix(rbinom(12 * 8, 1, 0.4), nrow = 12)
  run <- function(sac, coords = NULL, null_model = "torus") {
    ses(sac, species, coords = coords, null_model = null_model, n_perm = 9,
        parallel = FALSE, progress = FALSE, seed = 1)
  }
  holed <- coords
  holed$x[2] <- NA
  sac <- spacc(species, holed, n_seeds = 3, method = "random", progress = FALSE)
  for (null_model in c("torus", "spatial_swap")) {
    expect_error(run(sac, null_model = null_model), "infinite coordinates for 1 site")
  }

  stacked <- coords
  stacked[] <- 0.5
  sac <- spacc(species, stacked, n_seeds = 3, method = "random", progress = FALSE)
  expect_error(run(sac), "same position")

  sac <- spacc(species, coords, n_seeds = 3, parallel = FALSE, progress = FALSE)
  expect_error(run(sac, coords[1:5, ]), "same number of rows")
  expect_equal(run(sac, distances(coords))$null_mean, run(sac)$null_mean)
  hill <- spaccHill(species, distances(coords), n_seeds = 3, parallel = FALSE,
                    progress = FALSE)
  expect_identical(run(hill, distances(coords))$n_valid, 9L)
  skip_if_not_installed("sf")
  points <- sf::st_as_sf(coords, coords = c("x", "y"))
  expect_equal(run(sac, points)$null_mean, run(sac)$null_mean)
})
