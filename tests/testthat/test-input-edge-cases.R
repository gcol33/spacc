test_that("grid subsampling keeps the site of a cell that holds one site", {
  # one site per cell, so every site is kept whatever the draw
  coords <- data.frame(x = 1:10 + 0.5, y = 0.5)
  for (seed in 1:20) {
    kept <- subsample(coords, method = "grid", cell_size = 1, seed = seed)
    expect_identical(sort(kept), 1:10)
  }

  # mixed cells: one index per cell, each inside its own cell
  set.seed(3)
  coords <- data.frame(x = runif(40) * 5, y = runif(40) * 5)
  cell <- paste(floor(coords$x), floor(coords$y))
  for (seed in 1:20) {
    kept <- subsample(coords, method = "grid", cell_size = 1, seed = seed)
    expect_identical(anyDuplicated(kept), 0L)
    expect_setequal(cell[kept], unique(cell))
  }
})


test_that("Simpson evenness is the inverse Simpson concentration over richness", {
  even <- matrix(5, nrow = 2, ncol = 4)
  expect_equal(evenness(even, type = "simpson")$per_site, c(1, 1))
  expect_equal(evenness(even, type = "simpson")$regional, 1)

  set.seed(42)
  species <- matrix(rpois(20 * 10, 3), nrow = 20)
  simpson <- evenness(species, type = "simpson")
  p <- species / rowSums(species)
  expect_equal(simpson$per_site, (1 / rowSums(p^2)) / rowSums(species > 0))
  expect_equal(simpson$per_site, unname(evenness(species, q = 2)$per_site[, 1]))

  # an uneven site scores below an even one
  uneven <- rbind(c(97, 1, 1, 1), c(25, 25, 25, 25))
  scores <- evenness(uneven, type = "simpson")$per_site
  expect_lt(scores[1], scores[2])
})


test_that("radius curves need one position per site", {
  set.seed(1)
  species <- matrix(rbinom(12 * 8, 1, 0.3), nrow = 12)
  coords <- data.frame(x = runif(12), y = runif(12))

  expect_error(spaccWavefront(species, coords[1:5, ], n_seeds = 3, progress = FALSE),
               "same number of rows")
  expect_error(distanceDecay(species, coords[1:5, ], n_seeds = 3, progress = FALSE),
               "same number of rows")
  expect_error(spaccWavefront(species, distances(coords[1:5, ]), n_seeds = 3,
                              progress = FALSE),
               "same number of rows")
})


test_that("a site without a position is an error for orders that read positions", {
  set.seed(1)
  species <- matrix(rbinom(12 * 8, 1, 0.3), nrow = 12)
  coords <- data.frame(x = runif(12), y = runif(12))
  holed <- coords
  holed$x[2] <- NA
  far <- coords
  far$y[5] <- Inf

  for (method in c("knn", "kncn", "nn_walk", "gaussian", "cone")) {
    expect_error(spacc(species, holed, n_seeds = 3, method = method, progress = FALSE),
                 "missing or infinite coordinates for 1 site")
    expect_error(spacc(species, far, n_seeds = 3, method = method, progress = FALSE),
                 "missing or infinite coordinates for 1 site")
  }
  expect_error(spaccWavefront(species, holed, n_seeds = 3, progress = FALSE),
               "missing or infinite coordinates")
  expect_error(spaccMetrics(species, holed, progress = FALSE),
               "missing or infinite coordinates")
  expect_error(distanceDecay(species, holed, n_seeds = 3, progress = FALSE),
               "missing or infinite coordinates")
  visits <- data.frame(site = rep(1:12, 2), lower = rep(c("a", "b"), 12),
                       upper = rep(c("A", "B", "C"), 8))
  expect_error(spaccNetwork(visits, holed, n_seeds = 3, progress = FALSE),
               "missing or infinite coordinates")
  for (method in c("knn", "kncn", "nn_walk", "gaussian", "cone")) {
    expect_error(spacc(species, distances(holed), n_seeds = 3, method = method,
                       progress = FALSE),
                 "distance matrix has missing values")
  }

  # orders that read no positions accept a site without one
  expect_s3_class(spacc(species, holed, n_seeds = 3, method = "random", progress = FALSE),
                  "spacc")
  expect_s3_class(spacc(species, holed, method = "collector", progress = FALSE), "spacc")
  expect_s3_class(spacc(species, holed, order = 12:1, progress = FALSE), "spacc")
})


test_that("walks stay permutations when sites are out of reach in a distance matrix", {
  set.seed(2)
  n <- 10
  species <- matrix(rbinom(n * 6, 1, 0.4), nrow = n)
  coords <- data.frame(x = runif(n), y = runif(n))
  # two components with no path between them
  split <- function(x, y) {
    d <- as.matrix(stats::dist(cbind(x, y)))
    d[1:5, 6:10] <- Inf
    d[6:10, 1:5] <- Inf
    d
  }
  d <- distances(coords, fun = split)

  for (method in c("nn_walk", "kncn", "knn", "gaussian", "cone")) {
    sac <- spacc(species, d, n_seeds = n, method = method, progress = FALSE, seed = 1)
    expect_true(all(apply(sac$orders, 1, function(o) identical(sort(o), seq_len(n)))),
                info = method)
    expect_true(all(sac$curves[, n] == sum(colSums(species) > 0)), info = method)
  }

  # a walk exhausts its own component before it enters the other one
  walk <- spacc(species, d, n_seeds = n, method = "nn_walk", progress = FALSE, seed = 1)
  for (s in seq_len(n)) {
    start <- walk$orders[s, 1]
    own <- if (start <= 5) 1:5 else 6:10
    expect_setequal(walk$orders[s, 1:5], own)
  }
})


test_that("zeta diversity accepts a single order", {
  set.seed(1)
  species <- matrix(rbinom(12 * 8, 1, 0.5), nrow = 12)
  coords <- data.frame(x = runif(12), y = runif(12))

  one <- zetaDiversity(species, coords, orders = 1, progress = FALSE)
  expect_equal(one$zeta, mean(rowSums(species)))
  expect_identical(one$ratio, NA_real_)

  two <- zetaDiversity(species, coords, orders = 2, n_samples = 10, seed = 1,
                       progress = FALSE)
  expect_length(two$zeta, 1)
  expect_identical(two$ratio, NA_real_)
  expect_output(print(two), "Zeta Diversity")
})


test_that("chao1 reports missing values as the other estimators do", {
  x <- matrix(rpois(60, 2), 10, 6)
  x[3, 2] <- NA
  expect_error(chao1(x), "Species matrix has 1 missing value")
})


test_that("predict.spacc defaults stay inside the curve for few sites", {
  set.seed(1)
  species <- matrix(rbinom(3 * 8, 1, 0.5), nrow = 3)
  coords <- data.frame(x = runif(3), y = runif(3))
  sac <- spacc(species, coords, n_seeds = 3, progress = FALSE)

  expect_no_warning(pred <- predict(sac))
  expect_equal(pred$n, c(1, 3))
  expect_false(anyNA(pred$mean))
})


test_that("c.spacc names the objects passed without a name", {
  set.seed(1)
  species <- matrix(rbinom(12 * 8, 1, 0.3), nrow = 12)
  coords <- data.frame(x = runif(12), y = runif(12))
  a <- spacc(species, coords, n_seeds = 3, progress = FALSE)
  b <- spacc(species, coords, n_seeds = 3, method = "random", progress = FALSE)

  expect_identical(c(first = a, b)$group_names, c("first", "group_2"))
  expect_identical(c(a, b)$group_names, c("group_1", "group_2"))
  expect_identical(c(first = a, second = b)$group_names, c("first", "second"))

  # group names are unique, and a supplied name keeps its spelling
  expect_identical(c(group_2 = a, b)$group_names, c("group_2", "group_2.1"))
  expect_identical(c(a, group_1 = b)$group_names, c("group_1.1", "group_1"))
  twice <- c(s = a, s = b)
  expect_identical(twice$group_names, c("s", "s.1"))
  expect_identical(unname(twice$curves), list(a$curves, b$curves))

  # grouped objects under one name keep the curves of both
  g1 <- spacc(species, coords, n_seeds = 3, groups = rep(c("u", "v"), 4), progress = FALSE)
  g2 <- spacc(1 - species, coords, n_seeds = 3, groups = rep(c("u", "v"), 4), progress = FALSE)
  both <- c(g = g1, g = g2)
  expect_length(both$curves, 4)
  expect_identical(unname(both$curves), unname(c(g1$curves, g2$curves)))
})


test_that("spatialRarefaction runs when the weights underflow and for one site", {
  set.seed(1)
  species <- matrix(rbinom(12 * 8, 1, 0.3), nrow = 12)
  coords <- data.frame(x = runif(12), y = runif(12))

  # one site far beyond the bandwidth: its weight underflows to 0
  remote <- coords
  remote$x[1] <- 1e6
  far <- spatialRarefaction(species, remote, n_perm = 10, bandwidth = 0.1)
  expect_equal(nrow(far), 12)
  expect_false(anyNA(far$mean))
  expect_equal(far$mean[12], sum(colSums(species) > 0))

  # all sites at one position: the default bandwidth is 0
  stacked <- coords
  stacked[] <- 0.5
  same <- spatialRarefaction(species, stacked, n_perm = 10)
  expect_false(anyNA(same$mean))
  expect_equal(same$mean[12], sum(colSums(species) > 0))

  single <- spatialRarefaction(species[1, , drop = FALSE], coords[1, ], n_perm = 5)
  expect_equal(single$mean, sum(species[1, ] > 0))
})
