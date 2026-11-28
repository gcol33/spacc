test_that("time parameter produces valid spacc object", {
  set.seed(1)
  species <- matrix(rbinom(30 * 10, 1, 0.4), nrow = 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  time <- rep(c(2020, 2021, 2022), each = 10)

  result <- spacc(species, coords, n_seeds = 5, method = "nn_walk",
                  time = time, seed = 42, progress = FALSE)

  expect_s3_class(result, "spacc")
  expect_equal(nrow(result$curves), 5)
  expect_equal(ncol(result$curves), 30)
  expect_equal(result$time, time)
  expect_equal(result$w_space, 1)
  expect_equal(result$w_time, 1)
})


test_that("spatiotemporal differs from spatial-only", {
  set.seed(1)
  species <- matrix(rbinom(30 * 10, 1, 0.4), nrow = 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  time <- rep(c(2020, 2021, 2022), each = 10)

  spatial <- spacc(species, coords, n_seeds = 5, method = "nn_walk",
                   seed = 42, progress = FALSE)
  spatiotemporal <- spacc(species, coords, n_seeds = 5, method = "nn_walk",
                          time = time, seed = 42, progress = FALSE)

  # Curves should differ (different distance matrices produce different orderings)
  expect_false(identical(spatial$curves, spatiotemporal$curves))
})


test_that("time parameter works with nn_walk and gaussian methods", {
  set.seed(1)
  species <- matrix(rbinom(20 * 8, 1, 0.4), nrow = 20)
  coords <- data.frame(x = runif(20), y = runif(20))
  time <- rep(1:4, each = 5)

  result_walk <- spacc(species, coords, n_seeds = 3, method = "nn_walk",
                       time = time, seed = 42, progress = FALSE)
  expect_s3_class(result_walk, "spacc")

  result_gauss <- spacc(species, coords, n_seeds = 3, method = "gaussian",
                        time = time, seed = 42, progress = FALSE)
  expect_s3_class(result_gauss, "spacc")
})


test_that("time is an error for methods that read no distance", {
  species <- matrix(1, nrow = 10, ncol = 5)
  coords <- data.frame(x = 1:10, y = 1:10)
  time <- 1:10

  expect_error(
    spacc(species, coords, method = "random", time = time, progress = FALSE),
    "no effect"
  )
  expect_error(
    spacc(species, coords, method = "collector", time = time, progress = FALSE),
    "no effect"
  )
})


test_that("every distance method orders sites by the space-time distance", {
  set.seed(3)
  n <- 40
  species <- matrix(rbinom(n * 12, 1, 0.4), nrow = n)
  coords <- data.frame(x = runif(n), y = runif(n))
  time <- runif(n, 0, 3)
  composite <- 2 * as.matrix(dist(coords)) + 0.5 * abs(outer(time, time, "-"))
  attributes(composite) <- list(dim = dim(composite))
  composite <- structure(composite, coords = coords, method = "euclidean",
                         crs = NA, class = c("spacc_dist", "matrix", "array"))

  for (m in c("knn", "kncn", "nn_walk", "gaussian", "cone")) {
    st <- spacc(species, coords, n_seeds = 6, method = m, time = time,
                w_space = 2, w_time = 0.5, seed = 9, progress = FALSE)
    ref <- spacc(species, composite, n_seeds = 6, method = m, seed = 9,
                 progress = FALSE)
    expect_identical(st$orders, ref$orders, info = m)
    expect_identical(st$curves, ref$curves, info = m)
  }
})


test_that("a dominant time weight keeps each order inside the seed's survey", {
  set.seed(5)
  n <- 30
  species <- matrix(rbinom(n * 10, 1, 0.4), nrow = n)
  coords <- data.frame(x = runif(n), y = runif(n))
  time <- rep(c(2020, 2021, 2022), each = 10)

  for (m in c("knn", "kncn", "nn_walk")) {
    st <- spacc(species, coords, n_seeds = 8, method = m, time = time,
                w_time = 1000, seed = 2, progress = FALSE)
    first_block <- st$orders[, 1:10, drop = FALSE]
    same_year <- apply(first_block, 1, function(o) length(unique(time[o])) == 1)
    expect_true(all(same_year), info = m)
  }
})


test_that("time adds to the distances of a spacc_dist input", {
  set.seed(8)
  n <- 25
  species <- matrix(rbinom(n * 10, 1, 0.4), nrow = n)
  coords <- data.frame(x = runif(n), y = runif(n))
  time <- runif(n)
  d <- distances(coords)
  d_scaled <- d
  d_scaled[] <- 3 * unclass(d)

  composite <- 3 * unclass(d) + abs(outer(time, time, "-"))
  attributes(composite) <- list(dim = dim(composite))
  composite <- structure(composite, coords = coords, method = "euclidean",
                         crs = NA, class = c("spacc_dist", "matrix", "array"))

  st <- spacc(species, d_scaled, n_seeds = 5, method = "nn_walk", time = time,
              seed = 4, progress = FALSE)
  ref <- spacc(species, composite, n_seeds = 5, method = "nn_walk", seed = 4,
               progress = FALSE)
  expect_identical(st$orders, ref$orders)
})


test_that("focal points cannot be combined with time", {
  species <- matrix(1, nrow = 10, ncol = 5)
  coords <- data.frame(x = 1:10, y = 1:10)
  expect_error(
    spacc(species, coords, method = "knn", time = 1:10,
          focal_points = data.frame(x = 2, y = 2), progress = FALSE),
    "no time coordinate"
  )
})


test_that("time parameter validates input", {
  species <- matrix(1, nrow = 10, ncol = 5)
  coords <- data.frame(x = 1:10, y = 1:10)

  expect_error(
    spacc(species, coords, time = 1:5, progress = FALSE),
    "length equal to nrow"
  )
  expect_error(
    spacc(species, coords, time = letters[1:10], progress = FALSE),
    "numeric"
  )
})


test_that("custom weights change results", {
  set.seed(1)
  species <- matrix(rbinom(30 * 10, 1, 0.4), nrow = 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  time <- rep(c(2020, 2021, 2022), each = 10)

  w1 <- spacc(species, coords, n_seeds = 5, method = "nn_walk",
              time = time, w_space = 1, w_time = 0.01, seed = 42, progress = FALSE)
  w2 <- spacc(species, coords, n_seeds = 5, method = "nn_walk",
              time = time, w_space = 0.01, w_time = 1, seed = 42, progress = FALSE)

  # Different weights should produce different curves
  expect_false(identical(w1$curves, w2$curves))
})


test_that("time works with groups", {
  set.seed(1)
  species <- matrix(rbinom(30 * 10, 1, 0.4), nrow = 30)
  coords <- data.frame(x = runif(30), y = runif(30))
  time <- rep(c(2020, 2021, 2022), each = 10)
  groups <- rep(c("A", "B"), each = 5)

  result <- spacc(species, coords, n_seeds = 5, method = "nn_walk",
                  time = time, groups = groups, seed = 42, progress = FALSE)

  expect_s3_class(result, "spacc")
  expect_true(spacc:::is_grouped(result))
  expect_equal(length(result$group_names), 2)
  expect_equal(result$time, time)
})
