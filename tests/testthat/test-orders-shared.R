test_that("spaccBeta visits sites in the orders of spacc", {
  set.seed(21)
  n <- 40
  species <- matrix(rbinom(n * 15, 1, 0.3), nrow = n)
  coords <- data.frame(x = runif(n), y = runif(n))
  d <- distances(coords)

  for (input in list(coords, d)) {
    for (m in c("knn", "nn_walk")) {
      a <- spacc(species, input, n_seeds = 6, method = m, seed = 3,
                 parallel = FALSE, progress = FALSE)
      b <- spaccBeta(species, input, n_seeds = 6, method = m, seed = 3,
                     parallel = FALSE, progress = FALSE)
      expect_identical(b$orders, a$orders, info = paste(class(input)[1], m))
    }
  }
})


test_that("spaccBeta queries the spatial tree above the threshold like spacc", {
  set.seed(22)
  n <- 520
  species <- matrix(rbinom(n * 10, 1, 0.2), nrow = n)
  coords <- data.frame(x = runif(n), y = runif(n))

  a <- spacc(species, coords, n_seeds = 3, method = "nn_walk", seed = 5,
             parallel = FALSE, progress = FALSE)
  b <- spaccBeta(species, coords, n_seeds = 3, method = "nn_walk", seed = 5,
                 parallel = FALSE, progress = FALSE)
  expect_identical(a$backend, "kdtree")
  expect_identical(b$orders, a$orders)

  # the cumulative distance still steps along the visited sites
  dm <- as.matrix(dist(coords))
  o <- b$orders[1, ]
  expect_equal(b$distance[1, ], cumsum(dm[cbind(o[-n], o[-1])]))
})


test_that("support subsets a spacc_dist matrix and the time vector with the sites", {
  skip_if_not_installed("sf")
  skip_if_not_installed("areaOfEffect")
  set.seed(23)
  n <- 40
  coords <- data.frame(x = runif(n, 10, 12), y = runif(n, 47, 49))
  species <- matrix(rbinom(n * 10, 1, 0.4), nrow = n)
  box <- sf::st_sfc(sf::st_polygon(list(rbind(
    c(10, 47), c(11, 47), c(11, 49), c(10, 49), c(10, 47)))), crs = 4326)
  support <- sf::st_sf(geometry = box)
  time <- runif(n, 0, 5)

  plain <- suppressWarnings(spacc(species, coords, n_seeds = 4, method = "nn_walk",
                                  distance = "haversine", support = support,
                                  seed = 1, parallel = FALSE, progress = FALSE))
  kept <- plain$support$original_indices
  expect_lt(length(kept), n)

  d <- distances(coords, method = "haversine")
  from_matrix <- suppressWarnings(spacc(species, d, n_seeds = 4, method = "nn_walk",
                                        distance = "haversine", support = support,
                                        seed = 1, parallel = FALSE, progress = FALSE))
  expect_identical(from_matrix$orders, plain$orders)

  with_time <- suppressWarnings(spacc(species, coords, n_seeds = 4, method = "nn_walk",
                                      distance = "haversine", support = support,
                                      time = time, seed = 1, parallel = FALSE,
                                      progress = FALSE))
  expect_equal(with_time$time, time[kept])
  expect_equal(dim(with_time$curves), c(4L, length(kept)))

  # the first step of each walk goes to the site nearest the seed in space-time
  dk <- unclass(d)[kept, kept] + abs(outer(time[kept], time[kept], "-"))
  diag(dk) <- Inf
  for (s in seq_len(4)) {
    o <- with_time$orders[s, ]
    expect_equal(o[2], unname(which.min(dk[o[1], ])))
  }
})
