# Shared argument checks of the front doors: n_seeds, sigma, longitude and
# latitude under haversine distance, and count data for coverage estimators.

check_data <- function(n = 12, n_sp = 8, seed = 11) {
  set.seed(seed)
  list(coords = data.frame(x = runif(n), y = runif(n)),
       species = matrix(rpois(n * n_sp, 2), n, n_sp,
                        dimnames = list(NULL, paste0("sp", seq_len(n_sp)))))
}

test_that("n_seeds must be one positive whole number in every front door", {
  d <- check_data()
  skip_if_not_installed("ape")
  tree <- ape::rtree(ncol(d$species), tip.label = colnames(d$species))
  traits <- data.frame(t1 = seq_len(ncol(d$species)), t2 = rev(seq_len(ncol(d$species)))^2,
                       row.names = colnames(d$species))
  interactions <- data.frame(site = rep(1:12, each = 2),
                             lower = paste0("p", c(1, 2)), upper = paste0("a", c(1, 2, 2, 3)))
  doors <- list(
    spacc = function(n) spacc(d$species, d$coords, n_seeds = n, progress = FALSE),
    spaccWavefront = function(n) spaccWavefront(d$species, d$coords, n_seeds = n, progress = FALSE),
    distanceDecay = function(n) distanceDecay(d$species, d$coords, n_seeds = n, progress = FALSE),
    spaccBeta = function(n) spaccBeta(d$species, d$coords, n_seeds = n, progress = FALSE),
    spaccCoverage = function(n) spaccCoverage(d$species, d$coords, n_seeds = n, progress = FALSE),
    spaccDiversity = function(n) spaccDiversity(d$species, d$coords, function(a) sum(a > 0),
                                                n_seeds = n, progress = FALSE),
    spaccHill = function(n) spaccHill(d$species, d$coords, n_seeds = n, progress = FALSE),
    spaccHillBeta = function(n) spaccHillBeta(d$species, d$coords, n_seeds = n, progress = FALSE),
    spaccHillCoverage = function(n) spaccHillCoverage(d$species, d$coords, n_seeds = n,
                                                      progress = FALSE),
    spaccNetwork = function(n) spaccNetwork(interactions, d$coords, n_seeds = n, progress = FALSE),
    spaccPhylo = function(n) spaccPhylo(d$species, d$coords, tree, n_seeds = n, progress = FALSE),
    spaccFunc = function(n) spaccFunc(d$species, d$coords, traits, n_seeds = n, progress = FALSE),
    spaccRedundancy = function(n) spaccRedundancy(d$species, d$coords, tree = tree, n_seeds = n,
                                                  progress = FALSE),
    spaccEndemism = function(n) spaccEndemism(d$species, d$coords, n_seeds = n, progress = FALSE),
    dar = function(n) dar(d$species, d$coords, n_seeds = n, progress = FALSE)
  )
  for (door in names(doors)) {
    for (bad in list(2.5, 0, -1, NA_real_, Inf, c(2, 3), "3")) {
      expect_error(doors[[door]](bad), "`n_seeds` must be a single positive whole number",
                   info = paste(door, deparse(bad)))
    }
    expect_no_error(doors[[door]](3))
  }
})

test_that("a whole-number n_seeds is stored as the number of curves", {
  d <- check_data()
  for (method in c("knn", "kncn", "nn_walk", "random", "gaussian", "cone")) {
    sac <- spacc(d$species, d$coords, n_seeds = 4, method = method, progress = FALSE)
    expect_identical(sac$n_seeds, nrow(sac$curves), info = method)
    expect_identical(sac$n_seeds, 4L, info = method)
  }
  wf <- spaccWavefront(d$species, d$coords, n_seeds = 4, progress = FALSE)
  expect_identical(wf$n_seeds, nrow(wf$curves))
})

test_that("sigma must be one non-negative number", {
  d <- check_data()
  run <- function(sigma) spacc(d$species, d$coords, n_seeds = 12, method = "gaussian",
                               sigma = sigma, seed = 3, progress = FALSE)
  for (bad in list(-0.3, NA_real_, Inf, c(1, 2), "a")) {
    expect_error(run(bad), "`sigma` must be a single non-negative number", info = deparse(bad))
  }
  expect_identical(run(0.3)$sigma, 0.3)
  # sigma is not read by the other methods
  expect_no_error(spacc(d$species, d$coords, n_seeds = 2, method = "knn", sigma = -1,
                        progress = FALSE))
})

test_that("sigma = 0 is the nearest-neighbour walk", {
  d <- check_data()
  gaussian <- spacc(d$species, d$coords, n_seeds = 12, method = "gaussian", sigma = 0,
                    seed = 3, progress = FALSE)
  walk <- spacc(d$species, d$coords, n_seeds = 12, method = "nn_walk", seed = 3,
                progress = FALSE)
  expect_identical(gaussian$orders, walk$orders)
})

test_that("haversine distance rejects coordinates that are no longitude and latitude", {
  d <- check_data()
  lonlat <- data.frame(x = d$coords$x * 40 - 20, y = d$coords$y * 60 - 30)
  beyond_pole <- transform(lonlat, y = replace(y, 2, 200))
  projected <- data.frame(x = d$coords$x * 5e5, y = d$coords$y * 80)
  for (method in c("knn", "kncn", "nn_walk", "gaussian", "cone")) {
    expect_error(spacc(d$species, beyond_pole, n_seeds = 3, method = method,
                       distance = "haversine", progress = FALSE),
                 "latitude in degrees, and 1 value lies outside", info = method)
    expect_error(spacc(d$species, projected, n_seeds = 3, method = method,
                       distance = "haversine", progress = FALSE),
                 "longitude in degrees", info = method)
    expect_no_error(spacc(d$species, lonlat, n_seeds = 3, method = method,
                          distance = "haversine", progress = FALSE))
  }
  expect_error(distances(beyond_pole, method = "haversine"), "latitude in degrees")
  expect_error(distances(projected, method = "haversine"), "longitude in degrees")
  expect_error(spaccWavefront(d$species, beyond_pole, n_seeds = 3, distance = "haversine",
                              progress = FALSE), "latitude in degrees")
  expect_error(spaccHill(d$species, beyond_pole, n_seeds = 3, distance = "haversine",
                         progress = FALSE), "latitude in degrees")
  expect_error(spatialEigenvectors(beyond_pole, distance = "haversine"), "latitude in degrees")
  expect_error(spacc(d$species, lonlat, n_seeds = 3, distance = "haversine",
                     focal_points = data.frame(x = 0, y = 120), progress = FALSE),
               "`focal_points` as latitude")

  expect_error(betaDecay(d$species, beyond_pole, distance = "haversine", progress = FALSE),
               "latitude in degrees")
  expect_error(zetaDiversity(d$species, projected, orders = 1:3, distance = "haversine",
                             progress = FALSE), "longitude in degrees")
  expect_no_error(zetaDiversity(d$species, projected, orders = 1:3, method = "random",
                                distance = "haversine", progress = FALSE))

  # The same numbers are valid planar coordinates, and no order that reads no
  # positions looks at them
  expect_no_error(spacc(d$species, projected, n_seeds = 3, progress = FALSE))
  expect_no_error(spacc(d$species, beyond_pole, n_seeds = 3, method = "random",
                        distance = "haversine", progress = FALSE))
})

test_that("a focal domain in projected units is rejected under haversine distance", {
  skip_if_not_installed("sf")
  d <- check_data()
  square <- function(size) sf::st_sfc(sf::st_polygon(list(
    size * cbind(c(1, 2, 2, 1, 1), c(1, 1, 2, 2, 1)))))
  run <- function(domain) spacc(d$species, d$coords, n_seeds = 3, distance = "haversine",
                                focal_domain = domain, progress = FALSE)
  expect_error(run(square(1e5)), "`focal_domain` as latitude")
  expect_no_error(run(square(10)))
})

test_that("longitudes may run from 0 to 360", {
  d <- check_data()
  west <- data.frame(x = d$coords$x * 40 - 20, y = d$coords$y * 60 - 30)
  wrapped <- transform(west, x = x %% 360)
  expect_equal(unclass(distances(wrapped, method = "haversine"))[, ],
               unclass(distances(west, method = "haversine"))[, ],
               ignore_attr = TRUE)
  expect_identical(
    spacc(d$species, wrapped, n_seeds = 12, method = "nn_walk", distance = "haversine",
          seed = 1, progress = FALSE)$orders,
    spacc(d$species, west, n_seeds = 12, method = "nn_walk", distance = "haversine",
          seed = 1, progress = FALSE)$orders)
})

test_that("Hill numbers use non-integer abundances as given", {
  d <- check_data()
  cover <- d$species * 0.07
  pooled_hill <- vapply(c(0, 1, 2), function(q) calc_hill_number(colSums(cover), q), numeric(1))

  hill <- spaccHill(cover, d$coords, n_seeds = 3, progress = FALSE)
  counts <- spaccHill(d$species, d$coords, n_seeds = 3, order = hill$orders, progress = FALSE)
  rerun <- spaccHill(cover, d$coords, order = hill$orders, progress = FALSE)
  expect_equal(unname(vapply(hill$curves, function(m) m[1, 12], numeric(1))), pooled_hill)
  # relative abundances are those of the counts
  expect_equal(rerun$curves, counts$curves)
  first <- hill$orders[1, 1]
  expect_equal(hill$curves[[2]][1, 1], calc_hill_number(cover[first, ], 1))

  beta <- spaccHillBeta(cover, d$coords, order = hill$orders, progress = FALSE)
  beta_counts <- spaccHillBeta(d$species, d$coords, order = hill$orders, progress = FALSE)
  expect_equal(beta$gamma, beta_counts$gamma)
  expect_equal(beta$alpha, beta_counts$alpha)

  # abundances below 1 are not absences
  sparse <- (d$species > 0) * 0.5
  expect_equal(spaccHill(sparse, d$coords, q = 0, method = "collector",
                         progress = FALSE)$curves[[1]][1, 12],
               sum(colSums(d$species) > 0))
})

test_that("coverage estimators need counts of individuals", {
  d <- check_data()
  cover <- d$species * 0.5
  expect_error(spaccCoverage(cover, d$coords, n_seeds = 3, progress = FALSE),
               "needs integer abundances")
  expect_error(spaccHillCoverage(cover, d$coords, n_seeds = 3, progress = FALSE),
               "needs integer abundances")
  expect_error(spaccHillBeta(cover, d$coords, n_seeds = 3, standardize = "coverage",
                             progress = FALSE), "needs integer abundances")
  # whole numbers stored as doubles are counts
  cov <- spaccCoverage(d$species + 0, d$coords, n_seeds = 3, progress = FALSE)
  expect_equal(cov$pooled, colSums(d$species))
})

test_that("subsetting a spacc object keeps the focal points of the curves kept", {
  d <- check_data()
  sac <- spacc(d$species, d$coords, n_seeds = 5, method = "knn", seed = 2, progress = FALSE)
  sub <- sac[c(4, 2)]
  expect_equal(sub$focal_points, sac$focal_points[c(4, 2), ], ignore_attr = TRUE)
  expect_identical(nrow(sub$focal_points), sub$n_seeds)
  again <- spacc(d$species, d$coords, method = "knn", focal_points = sub$focal_points,
                 progress = FALSE)
  expect_identical(again$orders, sub$orders)
  expect_identical(again$curves, sub$curves)

  grouped <- spacc(d$species, d$coords, n_seeds = 5, method = "knn", seed = 2,
                   groups = rep(c("a", "b"), 4), progress = FALSE)
  expect_equal(grouped[2:3]$focal_points, grouped$focal_points[2:3, ], ignore_attr = TRUE)

  # methods without focal points are unaffected
  walk <- spacc(d$species, d$coords, n_seeds = 5, method = "nn_walk", progress = FALSE)
  expect_null(walk[1:2]$focal_points)
})

test_that("a distance matrix of fewer than two sites prints without a range", {
  d <- check_data()
  expect_no_warning(expect_output(print(distances(d$coords[1, ])),
                                  "Distance range: none"))
  expect_no_warning(expect_output(print(distances(d$coords[1:3, ])),
                                  "Distance range: [0-9.]+ - [0-9.]+"))
})
