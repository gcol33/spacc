# Orders under a supplied distance matrix, on the sphere, through the spatial
# tree and across thread counts; missing values in the species matrix.

cpu_and_elapsed <- function(expr) {
  t <- system.time(expr)
  c(cpu = unname(t[["user.self"]] + t[["sys.self"]]), elapsed = unname(t[["elapsed"]]))
}

line_coords <- data.frame(x = c(0, 1, 2, 3), y = c(0, 0, 0, 0))

# A matrix that no placement of four points on a line reproduces: from site 1
# the sites rank 1, 3, 4, 2.
odd_matrix <- matrix(c(0, 5, 1, 2,
                       5, 0, 1, 4,
                       1, 1, 0, 1,
                       2, 4, 1, 0), 4, 4, byrow = TRUE)

as_spacc_dist <- function(m, coords = NULL) {
  structure(m, coords = coords, method = "euclidean",
            class = c("spacc_dist", "matrix", "array"))
}


# ---- Spatial tree ----------------------------------------------------------

test_that("tree and exact backends return identical orders, ties included", {
  grid <- expand.grid(x = 1:25, y = 1:25)
  set.seed(3)
  scattered <- data.frame(x = runif(600), y = runif(600))
  lonlat <- data.frame(x = runif(600, -10, 30), y = runif(600, 35, 70))
  cases <- list(list(grid, "euclidean"), list(scattered, "euclidean"),
                list(lonlat, "haversine"))
  for (case in cases) {
    for (method in c("kncn", "nn_walk")) {
      orders <- lapply(c("exact", "kdtree"), function(backend) {
        set.seed(11)
        spacc:::.accumulation_orders(method, case[[1]], 6, distance = case[[2]],
                                     backend = backend)$orders
      })
      expect_identical(orders[[1]], orders[[2]])
    }
  }
})

test_that("the tree does not fall behind the exact scan for kncn", {
  skip_on_cran()
  set.seed(5)
  n <- 4000
  coords <- data.frame(x = runif(n), y = runif(n))
  run <- function(backend) {
    set.seed(1)
    cpu_and_elapsed(spacc:::.accumulation_orders("kncn", coords, 8, backend = backend))
  }
  exact <- run("exact")
  tree <- run("kdtree")
  expect_lt(tree[["cpu"]], 2 * exact[["cpu"]] + 0.5)
})


# ---- Threads ---------------------------------------------------------------

test_that("n_cores caps the number of threads", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 8, "needs at least 8 logical cores")
  skip_if(nzchar(Sys.getenv("RCPP_PARALLEL_NUM_THREADS")), "thread pool limited by the environment")
  set.seed(8)
  n <- 3000
  coords <- data.frame(x = runif(n), y = runif(n))
  seeds0 <- sample.int(n, 64) - 1L
  run <- function(n_cores) {
    cpu_and_elapsed(spacc:::cpp_kncn_order(coords$x, coords$y, seeds0, "euclidean", n_cores))
  }
  two <- run(2L)
  # CPU time per second of wall time is the mean number of busy threads; it
  # can fall below n_cores on a loaded machine but not exceed it.
  expect_lt(two[["cpu"]] / two[["elapsed"]], 2.5)
  expect_identical(
    spacc:::cpp_kncn_order(coords$x, coords$y, seeds0, "euclidean", 1L),
    spacc:::cpp_kncn_order(coords$x, coords$y, seeds0, "euclidean", 7L)
  )
})


# ---- A supplied distance matrix is the distance of every method ------------

test_that("knn ranks sites by the supplied matrix from a focal site", {
  orders <- spacc:::.accumulation_orders("knn", line_coords, 4,
                                         dist_mat = as_spacc_dist(odd_matrix),
                                         all_sites = TRUE)
  expect_identical(orders$orders[1, ], c(1L, 3L, 4L, 2L))
  expect_identical(orders$orders[2, ], c(2L, 3L, 4L, 1L))
  expect_identical(orders$backend, "fixed_focus")
  expect_equal(orders$focal_points$x, line_coords$x)

  d <- as_spacc_dist(odd_matrix, line_coords)
  species <- diag(4)
  sac <- spacc(species, d, n_seeds = 12, method = "knn", progress = FALSE,
               parallel = FALSE, seed = 2)
  for (i in seq_len(nrow(sac$orders))) {
    o <- sac$orders[i, ]
    expect_false(is.unsorted(odd_matrix[o[1], o]))
    expect_equal(unlist(sac$focal_points[i, ], use.names = FALSE),
                 unlist(line_coords[o[1], ], use.names = FALSE))
  }
})

test_that("knn with a distance matrix refuses continuous focal points", {
  d <- distances(line_coords)
  expect_error(
    spacc(diag(4), d, method = "knn", progress = FALSE,
          focal_points = data.frame(x = 0.5, y = 0)),
    "distance matrix does not hold"
  )
})

test_that("geodesic distances from an sf layer drive the default method", {
  skip_if_not_installed("sf")
  # At 70 N a degree of longitude is about 38 km and a degree of latitude
  # about 112 km. From site 1 the ground distances are about 95 km to site 4
  # (2.5 degrees east), 112 km to site 3 (1 degree north) and 114 km to
  # site 2 (3 degrees east); in degrees taken as planar units the ranking is
  # site 3 (1), site 4 (2.5), site 2 (3).
  pts <- sf::st_as_sf(data.frame(lon = c(20, 23, 20, 22.5), lat = c(70, 70, 71, 70)),
                      coords = c("lon", "lat"), crs = 4326)
  d <- distances(pts, method = "geodesic")
  ground <- order(as.matrix(d)[1, ])
  expect_identical(ground, c(1L, 4L, 3L, 2L))
  orders <- spacc:::.accumulation_orders("knn", attr(d, "coords"), 4, dist_mat = as.matrix(d),
                                         all_sites = TRUE)$orders
  expect_identical(orders[1, ], ground)
  degrees <- spacc:::.accumulation_orders("knn", attr(d, "coords"), 4, all_sites = TRUE)$orders
  expect_identical(degrees[1, ], c(1L, 3L, 4L, 2L))
})

test_that("kncn from a Euclidean matrix equals kncn from coordinates", {
  set.seed(21)
  coords <- data.frame(x = runif(120), y = runif(120))
  d <- distances(coords)
  from_coords <- {
    set.seed(4)
    spacc:::.accumulation_orders("kncn", coords, 10)$orders
  }
  from_matrix <- {
    set.seed(4)
    spacc:::.accumulation_orders("kncn", coords, 10, dist_mat = as.matrix(d))$orders
  }
  expect_identical(from_matrix, from_coords)
})

test_that("a plain matrix is a cache and leaves knn, kncn and cone on the coordinates", {
  set.seed(31)
  coords <- data.frame(x = runif(40), y = runif(40))
  cache <- spacc:::cpp_distance_matrix(coords$x, coords$y, "euclidean")
  for (method in c("knn", "kncn", "cone")) {
    without <- {
      set.seed(6)
      spacc:::.accumulation_orders(method, coords, 5)
    }
    with_cache <- {
      set.seed(6)
      spacc:::.accumulation_orders(method, coords, 5, dist_mat = cache)
    }
    expect_identical(with_cache$orders, without$orders)
  }
  # spaccBeta() builds such a cache for its distance axis; continuous focal
  # points stay available there.
  species <- matrix(rbinom(40 * 8, 1, 0.4), 40, 8)
  beta <- spaccBeta(species, coords, method = "knn", progress = FALSE,
                    focal_points = data.frame(x = c(0.2, 0.8), y = c(0.5, 0.5)))
  expect_equal(beta$n_seeds, 2)
})

test_that("kncn follows a non-Euclidean matrix", {
  # After sites 1 and 2 the sums of squared distances are 9 + 1 = 10 for
  # site 3 and 4 + 16 = 20 for site 4.
  m <- matrix(c(0, 1, 3, 2,
                1, 0, 1, 4,
                3, 1, 0, 1,
                2, 4, 1, 0), 4, 4, byrow = TRUE)
  expect_identical(drop(spacc:::cpp_kncn_matrix_order(m, 0L, 1L)), 0:3)
  # Moving site 4 to distance 0.5 from sites 1 and 2 makes it the first step;
  # then site 2 (1 + 0.25) precedes site 3 (9 + 1).
  m2 <- m
  m2[4, 1:2] <- m2[1:2, 4] <- 0.5
  expect_identical(drop(spacc:::cpp_kncn_matrix_order(m2, 0L, 1L)), c(0L, 3L, 1L, 2L))
})

test_that("cone takes distances from the matrix and directions from coordinates", {
  coords <- data.frame(x = c(0, 1, 3, 0), y = c(0, 0, 0, 1))
  m <- matrix(c(0, 5, 2, 1,
                5, 0, 1, 1,
                2, 1, 0, 1,
                1, 1, 1, 0), 4, 4, byrow = TRUE)
  # Wedge pointing east from site 1 holds sites 2 and 3; the matrix puts
  # site 3 nearer than site 2.
  expect_identical(
    drop(spacc:::cpp_cone_matrix_order(m, coords$x, coords$y, 0L, 0, pi / 4, "euclidean", 1L)),
    c(0L, 2L, 1L, 3L)
  )
  expect_identical(
    drop(spacc:::cpp_cone_order(coords$x, coords$y, 0L, 0, pi / 4, "euclidean", 1L)),
    c(0L, 1L, 2L, 3L)
  )

  # Through the front door: each order is two runs of increasing matrix
  # distance from the seed (inside the wedge, then outside).
  set.seed(9)
  xy <- data.frame(x = runif(60), y = runif(60))
  manhattan <- distances(xy, fun = function(x, y) as.matrix(dist(cbind(x, y), "manhattan")))
  sac <- spacc(matrix(1L, 60, 3), manhattan, method = "cone", n_seeds = 15,
               progress = FALSE, seed = 3)
  descents <- apply(sac$orders, 1, function(o) sum(diff(manhattan[o[1], o]) < 0))
  expect_true(all(descents <= 1))
})

test_that("cone stops when the distance matrix has no coordinates", {
  bare <- as_spacc_dist(odd_matrix)
  expect_error(spacc(diag(4), bare, method = "cone", progress = FALSE),
               "carries none")
  sac <- spacc(diag(4), bare, method = "nn_walk", n_seeds = 3, progress = FALSE, seed = 1)
  expect_equal(dim(sac$orders), c(3L, 4L))
})


# ---- Cone on the sphere ----------------------------------------------------

test_that("cone reads great-circle bearings under haversine distance", {
  # Seed at 60 N. Site 2 lies on the great circle leaving the seed due east
  # (latitude atan(tan(60 deg) * cos(60 deg)) at 60 degrees of longitude);
  # site 3 lies on the seed's parallel, 40 degrees east, with initial bearing
  # 72.5 degrees. A wedge of half-width 10 degrees pointing east holds site 2
  # only; in planar degrees it would hold site 3 only.
  lon <- c(0, 60, 40)
  lat <- c(60, atan(tan(pi / 3) * cos(pi / 3)) * 180 / pi, 60)
  width <- 10 * pi / 180
  expect_identical(
    drop(spacc:::cpp_cone_order(lon, lat, 0L, 0, width, "haversine", 1L)),
    c(0L, 1L, 2L)
  )
  expect_identical(
    drop(spacc:::cpp_cone_order(lon, lat, 0L, 0, width, "euclidean", 1L)),
    c(0L, 2L, 1L)
  )
  # A geodesic or haversine matrix switches the directions to bearings too.
  d <- distances(data.frame(x = lon, y = lat), method = "haversine")
  expect_identical(spacc:::.direction_geometry("euclidean", d), "haversine")
  expect_identical(spacc:::.direction_geometry("euclidean", NULL), "euclidean")
})


# ---- Missing values --------------------------------------------------------

test_that("missing values in the species matrix are an error", {
  coords <- data.frame(x = c(0, 1, 2), y = c(0, 0, 0))
  species <- matrix(c(1, 0, NA, 0, 1, NA, 1, 1, 0), 3, 3)
  expect_error(spacc(species, coords, progress = FALSE),
               "2 missing values \\(NA\\) in 1 site\\.")
  expect_error(spaccWavefront(species, coords, progress = FALSE), "missing value")
  expect_error(distanceDecay(species, coords, progress = FALSE), "missing value")
  species[is.na(species)] <- 0
  expect_s3_class(spacc(species, coords, n_seeds = 2, progress = FALSE), "spacc")
})
