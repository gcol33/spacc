# Site-visitation orders.
#
# Every accumulation method is a rule for ordering sites; the species data are
# only read afterwards, along those orders. `.accumulation_orders()` is the one
# place that turns a method name into an n_orders x n_sites matrix of 1-based
# site indices, so every front door (spacc(), spaccHill(), spaccBeta(), ...)
# accumulates along identical traversals.

.sample_convex_hull <- function(points, n) {
  centered <- sweep(points, 2L, colMeans(points), "-")
  decomposition <- svd(centered, nu = 0L, nv = 2L)
  tolerance <- max(dim(centered)) * max(decomposition$d) * .Machine$double.eps
  rank <- sum(decomposition$d > tolerance)

  if (rank < 2L) {
    axis <- decomposition$v[, 1]
    projections <- drop(centered %*% axis)
    sampled <- stats::runif(n, min(projections), max(projections))
    return(outer(sampled, axis) + matrix(colMeans(points), n, 2L, byrow = TRUE))
  }

  hull <- points[grDevices::chull(points), , drop = FALSE]
  anchor <- hull[1, ]
  triangles <- lapply(seq.int(2L, nrow(hull) - 1L), function(i) {
    rbind(anchor, hull[i, ], hull[i + 1L, ])
  })
  areas <- vapply(triangles, function(triangle) {
    abs((triangle[2, 1] - triangle[1, 1]) * (triangle[3, 2] - triangle[1, 2]) -
        (triangle[3, 1] - triangle[1, 1]) * (triangle[2, 2] - triangle[1, 2])) / 2
  }, numeric(1))
  selected <- sample.int(length(triangles), n, replace = TRUE, prob = areas)
  first_weight <- sqrt(stats::runif(n))
  second_weight <- stats::runif(n)
  focus <- matrix(NA_real_, n, 2L)
  for (i in seq_len(n)) {
    triangle <- triangles[[selected[i]]]
    focus[i, ] <- (1 - first_weight[i]) * triangle[1, ] +
      first_weight[i] * (1 - second_weight[i]) * triangle[2, ] +
      first_weight[i] * second_weight[i] * triangle[3, ]
  }
  focus
}

.project_laea <- function(points) {
  radians <- points * pi / 180
  longitude <- radians[, 1]
  latitude <- radians[, 2]
  center_vector <- c(
    mean(cos(latitude) * cos(longitude)),
    mean(cos(latitude) * sin(longitude)),
    mean(sin(latitude))
  )
  center_longitude <- atan2(center_vector[2], center_vector[1])
  center_latitude <- atan2(center_vector[3], sqrt(sum(center_vector[1:2]^2)))
  delta_longitude <- atan2(sin(longitude - center_longitude),
                           cos(longitude - center_longitude))
  denominator <- 1 + sin(center_latitude) * sin(latitude) +
    cos(center_latitude) * cos(latitude) * cos(delta_longitude)
  if (any(denominator <= .Machine$double.eps)) {
    stop("Geographic coordinates span too large a region for focal-point sampling.",
         call. = FALSE)
  }
  scale <- sqrt(2 / denominator)
  projected <- cbind(
    scale * cos(latitude) * sin(delta_longitude),
    scale * (cos(center_latitude) * sin(latitude) -
      sin(center_latitude) * cos(latitude) * cos(delta_longitude))
  )
  list(points = projected, longitude = center_longitude, latitude = center_latitude)
}

.inverse_laea <- function(points, center_longitude, center_latitude) {
  radius <- sqrt(rowSums(points^2))
  angular_distance <- 2 * asin(pmin(radius, 2) / 2)
  latitude <- rep(center_latitude, nrow(points))
  longitude <- rep(center_longitude, nrow(points))
  away_from_center <- radius > sqrt(.Machine$double.eps)
  latitude[away_from_center] <- asin(
    cos(angular_distance[away_from_center]) * sin(center_latitude) +
      points[away_from_center, 2] * sin(angular_distance[away_from_center]) *
      cos(center_latitude) / radius[away_from_center]
  )
  longitude[away_from_center] <- center_longitude + atan2(
    points[away_from_center, 1] * sin(angular_distance[away_from_center]),
    radius[away_from_center] * cos(center_latitude) *
      cos(angular_distance[away_from_center]) -
      points[away_from_center, 2] * sin(center_latitude) *
      sin(angular_distance[away_from_center])
  )
  cbind(
    ((longitude + pi) %% (2 * pi) - pi) * 180 / pi,
    latitude * 180 / pi
  )
}

.sample_focal_points <- function(coords, n, domain = NULL,
                                 distance = "euclidean") {
  if (!is.null(domain)) {
    check_suggests("sf")
    if (!inherits(domain, c("sf", "sfc"))) {
      stop("`focal_domain` must be an sf or sfc polygon.", call. = FALSE)
    }
    geometry <- sf::st_geometry(domain)
    if (!all(as.character(sf::st_geometry_type(geometry)) %in% c("POLYGON", "MULTIPOLYGON"))) {
      stop("`focal_domain` must contain polygon geometries.", call. = FALSE)
    }
    sampled <- sf::st_sample(sf::st_union(geometry), size = n, type = "random", exact = TRUE)
    sampled_coords <- sf::st_coordinates(sampled)
    return(data.frame(x = sampled_coords[, 1], y = sampled_coords[, 2]))
  }

  points <- unique(as.matrix(coords[, c("x", "y"), drop = FALSE]))
  storage.mode(points) <- "double"
  if (any(!is.finite(points))) {
    stop("Coordinates must be finite to sample focal points.", call. = FALSE)
  }
  if (nrow(points) == 1L) {
    return(data.frame(x = rep(points[1, 1], n), y = rep(points[1, 2], n)))
  }

  if (distance == "haversine") {
    projection <- .project_laea(points)
    sampled <- .sample_convex_hull(projection$points, n)
    focus <- .inverse_laea(sampled, projection$longitude, projection$latitude)
  } else {
    focus <- .sample_convex_hull(points, n)
  }
  data.frame(x = focus[, 1], y = focus[, 2])
}

.validate_focal_points <- function(focal_points, distance = "euclidean") {
  if (inherits(focal_points, "sf")) {
    coordinates <- sf::st_coordinates(focal_points)
    focal_points <- data.frame(x = coordinates[, 1], y = coordinates[, 2])
  }
  if (!is.data.frame(focal_points) || !all(c("x", "y") %in% names(focal_points))) {
    stop("`focal_points` must have x and y columns.", call. = FALSE)
  }
  focal_points <- focal_points[, c("x", "y"), drop = FALSE]
  if (!is.numeric(focal_points$x) || !is.numeric(focal_points$y) ||
      any(!is.finite(as.matrix(focal_points)))) {
    stop("`focal_points` coordinates must be finite numeric values.", call. = FALSE)
  }
  if (distance == "haversine") {
    .check_lonlat(focal_points$x, focal_points$y, "`focal_points`")
  }
  focal_points
}

.knn_orders <- function(coords, n_seeds, distance, focal_points = NULL,
                        focal_domain = NULL, domain_indices = NULL, n_cores = 1L) {
  if (!is.null(focal_points) && !is.null(focal_domain)) {
    stop("Supply either `focal_points` or `focal_domain`, not both.", call. = FALSE)
  }
  if (is.null(focal_points)) {
    domain_coords <- if (is.null(domain_indices)) coords else coords[domain_indices, , drop = FALSE]
    focal_points <- .sample_focal_points(domain_coords, n_seeds, focal_domain,
                                         distance)
    if (!is.null(focal_domain) && distance == "haversine") {
      .check_lonlat(focal_points$x, focal_points$y, "`focal_domain`")
    }
  } else {
    focal_points <- .validate_focal_points(focal_points, distance)
    n_seeds <- nrow(focal_points)
  }
  orders <- cpp_focal_order(coords$x, coords$y, focal_points$x, focal_points$y,
                            distance, n_cores) + 1L
  list(orders = orders, focal_points = focal_points, n_seeds = n_seeds)
}

# Fixed-focus orders with every observed site as its own focus (one row per site).
.observed_site_orders <- function(coords, distance = "euclidean", n_cores = 1L) {
  cpp_focal_order(coords$x, coords$y, coords$x, coords$y, distance, n_cores) + 1L
}

# Should the nearest-neighbour methods query their index instead of
# scanning? A supplied matrix (spacc_dist input, spatiotemporal composite) is
# always used as given; a plain matrix is only a cache of the coordinate
# distances and leaves the choice to `backend`. `auto` takes the index above
# 500 sites, where it was as fast as the scan or faster for both methods and
# both distances.
.use_tree <- function(backend, n_sites, dist_mat) {
  if (inherits(dist_mat, "spacc_dist")) return(FALSE)
  switch(backend,
    index = TRUE,
    exact = FALSE,
    auto = n_sites > 500L,
    stop("Unknown backend: ", backend, call. = FALSE)
  )
}

# Median of the positive distances between sites, the default Gaussian
# bandwidth: of the entries of a supplied matrix, or from the coordinates
# without building the matrix (the mean of its two middle order statistics).
.median_positive_distance <- function(coords, dist_mat, distance, n_cores = 1L) {
  if (!is.null(dist_mat)) return(stats::median(dist_mat[dist_mat > 0]))
  middle <- cpp_positive_distance_middle(coords$x, coords$y, distance, n_cores)
  if (middle[1] == 0 || anyNA(middle)) return(NA_real_)
  mean(middle[2:3])
}

# A supplied Gaussian bandwidth: one number of at least 0. The weights read
# only sigma^2, so a negative value would act as its absolute value; 0 is the
# limit in which the nearest unvisited site is always taken.
.check_sigma <- function(sigma) {
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma < 0) {
    stop("`sigma` must be a single non-negative number.", call. = FALSE)
  }
  as.numeric(sigma)
}

# Gaussian-weighted walks (0-based seeds), with distances from a supplied
# matrix or from the coordinates. The walks read their uniform draws from R's
# RNG stream in seed order; at most n_sites - 1 per walk are drawn ahead, in
# chunks of walks, and the RNG state is then set to where the walks stopped
# reading, so the stream continues exactly as after drawing one by one. An
# RNG not yet seeded is seeded as its first draw would seed it.
.gaussian_orders <- function(coords, dist_mat, distance, seeds0, sigma, n_cores,
                             max_draws = 2^24) {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) set.seed(NULL)
  n_sites <- if (is.null(dist_mat)) nrow(coords) else nrow(dist_mat)
  per_order <- max(n_sites - 1L, 0L)
  chunk <- max(1L, floor(max_draws / max(per_order, 1L)))
  starts <- seq.int(1L, length(seeds0), by = chunk)
  orders <- lapply(starts, function(first) {
    chunk_seeds <- seeds0[first:min(first + chunk - 1L, length(seeds0))]
    state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    draws <- stats::runif(length(chunk_seeds) * per_order)
    walked <- if (is.null(dist_mat)) {
      cpp_gaussian_order(coords$x, coords$y, chunk_seeds, sigma, draws, distance, n_cores)
    } else {
      cpp_gaussian_matrix_order(dist_mat, chunk_seeds, sigma, draws, n_cores)
    }
    if (walked$draws_used < length(draws)) {
      assign(".Random.seed", state, envir = globalenv())
      stats::runif(walked$draws_used)
    }
    walked$orders
  })
  do.call(rbind, orders)
}

# Seed (or focal) sites of the orders: every site once, or n_seeds draws from
# the seed pool, without replacement while the pool has enough sites, so that
# n_seeds equal to the number of sites starts once from every site.
.draw_seed_sites <- function(n_sites, n_seeds, all_sites, seed_pool) {
  if (all_sites) return(seq_len(n_sites))
  pool <- if (is.null(seed_pool)) seq_len(n_sites) else seed_pool
  pool[sample.int(length(pool), n_seeds, replace = n_seeds > length(pool))]
}

# Uniformly random site orders, one row per element of `first`: a whole
# permutation where `first` is NA, else a permutation starting at that site.
.random_orders <- function(n_sites, first) {
  orders <- vapply(first, function(f) {
    if (is.na(f)) return(sample.int(n_sites))
    rest <- seq_len(n_sites)[-f]
    c(as.integer(f), rest[sample.int(length(rest))])
  }, integer(n_sites))
  matrix(orders, nrow = length(first), ncol = n_sites, byrow = TRUE)
}

# Geometry in which the cone reads directions from the coordinates: bearings
# on the sphere when the coordinates are longitude and latitude (haversine
# distance, or a supplied matrix of haversine or geodesic distances), planar
# angles otherwise.
.direction_geometry <- function(distance, dist_mat) {
  spherical <- distance == "haversine" ||
    isTRUE(attr(dist_mat, "method") %in% c("haversine", "geodesic"))
  if (spherical) "haversine" else "euclidean"
}

#' Site-visitation orders for an accumulation method
#'
#' A `dist_mat` of class `spacc_dist` is the user's distance and the one every
#' method uses: `"knn"` then takes sites as focal points, `"kncn"` picks the
#' site with the smallest sum of squared distances to the visited sites, and
#' `"cone"` reads distances from the matrix and directions from `coords`. A
#' plain matrix is a cache of the distances between `coords` under `distance`;
#' it serves the methods that scan a matrix and leaves the others on `coords`.
#'
#' @param method One of `"knn"`, `"kncn"`, `"nn_walk"`, `"random"`,
#'   `"gaussian"`, `"cone"`, `"collector"`.
#' @param coords Data frame with `x` and `y` columns; may be `NULL` when
#'   `dist_mat` is given (not for `"cone"`), or for an order that reads no
#'   positions.
#' @param n_seeds Number of orders to draw (ignored when `all_sites = TRUE`).
#' @param distance `"euclidean"` or `"haversine"`.
#' @param dist_mat Optional site distance matrix, a `spacc_dist` object or a
#'   plain cache (see above). Methods that need one compute it when `NULL`.
#' @param focal_points,focal_domain Passed to `.knn_orders()` for `"knn"`.
#' @param all_sites Use every site once as seed (or focus) instead of sampling.
#' @param seed_pool Optional 1-based site indices from which seeds are drawn.
#' @param backend `"auto"`, `"exact"` or `"index"` for `"nn_walk"` and `"kncn"`.
#' @param sigma Gaussian bandwidth; `NULL` uses the median positive distance.
#' @param cone_width Cone half-width in radians.
#' @param n_cores Threads for the parallel order generators.
#' @param order User-supplied order(s) that replace `method` (see
#'   `.build_orders()`).
#' @param n_sites Number of sites; needed when neither `coords` nor `dist_mat`
#'   is given.
#' @return List with `orders` (1-based matrix, one row per order), `n_seeds`,
#'   `method` (`"user"` for `order`), `focal_points`, `backend` label and
#'   resolved `sigma`.
#' @noRd
.accumulation_orders <- function(method, coords, n_seeds, distance = "euclidean",
                                 dist_mat = NULL, focal_points = NULL,
                                 focal_domain = NULL, all_sites = FALSE,
                                 seed_pool = NULL, backend = "auto",
                                 sigma = NULL, cone_width = pi / 4,
                                 n_cores = 1L, order = NULL, n_sites = NULL) {
  if (is.null(n_sites)) n_sites <- if (is.null(coords)) nrow(dist_mat) else nrow(coords)
  result <- list(method = method, focal_points = NULL, backend = NA_character_,
                 sigma = NULL)

  if (!is.null(order)) {
    result$method <- "user"
    result$orders <- .build_orders(order, n_sites)
    result$n_seeds <- nrow(result$orders)
    return(result)
  }

  supplied <- inherits(dist_mat, "spacc_dist")

  if (method == "knn" && supplied) {
    if (!is.null(focal_points) || !is.null(focal_domain)) {
      stop("`focal_points` and `focal_domain` need distances from arbitrary ",
           "points, which a distance matrix does not hold; pass coordinates ",
           "instead of a `spacc_dist` object to use them.", call. = FALSE)
    }
    focus <- .draw_seed_sites(n_sites, n_seeds, all_sites, seed_pool)
    result$orders <- cpp_focal_matrix_order(dist_mat, focus - 1L, n_cores) + 1L
    result$n_seeds <- length(focus)
    if (!is.null(coords)) {
      result$focal_points <- coords[focus, c("x", "y"), drop = FALSE]
      rownames(result$focal_points) <- NULL
    }
    result$backend <- "fixed_focus"
    return(result)
  }

  if (method == "knn") {
    knn <- if (all_sites) {
      list(orders = .observed_site_orders(coords, distance, n_cores),
           focal_points = coords[, c("x", "y"), drop = FALSE],
           n_seeds = n_sites)
    } else {
      .knn_orders(coords, n_seeds, distance, focal_points, focal_domain,
                  domain_indices = seed_pool, n_cores = n_cores)
    }
    result[names(knn)] <- knn
    result$backend <- "fixed_focus"
    return(result)
  }

  if (method == "collector") {
    result$orders <- matrix(seq_len(n_sites), nrow = 1L)
    result$n_seeds <- 1L
    return(result)
  }

  seeds <- .draw_seed_sites(n_sites, n_seeds, all_sites, seed_pool)
  seeds0 <- seeds - 1L
  n_orders <- length(seeds)

  use_tree <- method %in% c("nn_walk", "kncn") &&
    .use_tree(backend, n_sites, dist_mat)
  needs_matrix <- method == "nn_walk" && !use_tree
  if (needs_matrix && is.null(dist_mat)) {
    dist_mat <- cpp_distance_matrix(coords$x, coords$y, distance)
  }

  orders <- switch(method,
    nn_walk = if (use_tree) {
      result$backend <- "index"
      cpp_nn_walk_tree_order(coords$x, coords$y, seeds0, distance, n_cores)
    } else {
      result$backend <- "exact"
      cpp_nn_walk_order(dist_mat, seeds0, n_cores)
    },
    kncn = if (supplied) {
      result$backend <- "exact"
      cpp_kncn_matrix_order(dist_mat, seeds0, n_cores)
    } else if (use_tree) {
      result$backend <- "index"
      cpp_kncn_bound_order(coords$x, coords$y, seeds0, distance, n_cores)
    } else {
      result$backend <- "exact"
      cpp_kncn_order(coords$x, coords$y, seeds0, distance, n_cores)
    },
    random = .random_orders(n_sites, if (all_sites) seeds else rep(NA, n_orders)) - 1L,
    gaussian = {
      sigma <- if (is.null(sigma)) {
        .median_positive_distance(coords, dist_mat, distance, n_cores)
      } else {
        .check_sigma(sigma)
      }
      result$sigma <- sigma
      .gaussian_orders(coords, dist_mat, distance, seeds0, sigma, n_cores)
    },
    cone = {
      if (is.null(coords)) {
        stop("`method = \"cone\"` reads the direction of each site from its ",
             "coordinates, and the distance matrix supplied carries none. ",
             "Build it with `distances()`, which keeps the coordinates.",
             call. = FALSE)
      }
      angles <- stats::runif(n_orders, 0, 2 * pi)
      if (!supplied) {
        cpp_cone_order(coords$x, coords$y, seeds0, angles, cone_width,
                       distance, n_cores)
      } else {
        cpp_cone_matrix_order(dist_mat, coords$x, coords$y, seeds0, angles,
                              cone_width, .direction_geometry(distance, dist_mat),
                              n_cores)
      }
    },
    stop("Unknown accumulation method: ", method, call. = FALSE)
  )

  result$orders <- orders + 1L
  result$n_seeds <- n_orders
  result
}

# Last value of every row: the end point of each curve.
.final_per_seed <- function(mat) {
  mat[cbind(seq_len(nrow(mat)), ncol(mat))]
}

# Check `map_k`, the number of accumulated sites a map value is read at, and
# that the method gives every site an order of its own to read it from.
.check_map_k <- function(map_k, n_sites, method, order, coords, min_k = 1L) {
  if (!is.null(order) || method == "collector") {
    stop("`map = TRUE` starts one order at every site, which `order` and ",
         "method = \"collector\" do not; use another method.", call. = FALSE)
  }
  if (is.null(coords)) {
    stop("`map = TRUE` needs `coords`, the positions the map is drawn at.", call. = FALSE)
  }
  if (is.null(map_k)) {
    stop("`map = TRUE` needs `map_k`, the number of sites accumulated from each ",
         "site before its value is read (the size of its neighbourhood).",
         call. = FALSE)
  }
  if (!is.numeric(map_k) || length(map_k) != 1L || is.na(map_k) ||
      map_k != round(map_k) || map_k < min_k || map_k > n_sites) {
    stop(sprintf("`map_k` must be a whole number between %d and %d (the number of sites).",
                 min_k, n_sites), call. = FALSE)
  }
  as.integer(map_k)
}

# Per-site map values: run the method from every site once and read each
# curve at column `col`, the step at which the site's neighbourhood of
# `map_k` sites is complete. `compute(orders)` returns a named list of curve
# matrices (one row per starting site, one element per mapped column).
.site_map_values <- function(method, coords, distance, dist_mat, n_cores, compute, col) {
  map_orders <- .accumulation_orders(method, coords, nrow(coords), distance,
                                     dist_mat, all_sites = TRUE, n_cores = n_cores)
  values <- lapply(compute(map_orders$orders), function(curves) curves[, col])
  cbind(
    data.frame(site_id = seq_len(nrow(coords)), x = coords$x, y = coords$y),
    as.data.frame(values, optional = TRUE)
  )
}
