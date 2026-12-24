# The accumulation kernels against direct computations: sparse site rows and
# running totals give the values a full pass over the species would, every
# thread count gives the same result, and coordinates give what the distance
# matrix built from them gives.

make_community <- function(n = 120, s = 25, seed = 1, geo = FALSE) {
  set.seed(seed)
  coords <- if (geo) data.frame(x = runif(n, 5, 25), y = runif(n, 40, 55)) else
    data.frame(x = runif(n, 0, 100), y = runif(n, 0, 100))
  x <- matrix(rpois(n * s, 0.4), n, s)
  x[, 1] <- 0L
  list(x = x, coords = coords, distance = if (geo) "haversine" else "euclidean")
}

cumulative_along <- function(x, order) apply(x[order, , drop = FALSE], 2, cumsum)


# ---- Thread counts --------------------------------------------------------

test_that("one thread and several give identical curves for every metric", {
  d <- make_community()
  tree <- ape::rcoal(ncol(d$x), tip.label = paste0("sp", seq_len(ncol(d$x))))
  colnames(d$x) <- tree$tip.label
  traits <- matrix(rnorm(ncol(d$x) * 2), ncol(d$x), 2, dimnames = list(colnames(d$x), NULL))
  runs <- function(n_cores) list(
    spacc(d$x, d$coords, n_seeds = 7, method = "nn_walk", n_cores = n_cores, progress = FALSE, seed = 2)$curves,
    spaccHill(d$x, d$coords, n_seeds = 7, n_cores = n_cores, progress = FALSE, seed = 2)$curves,
    spaccBeta(d$x, d$coords, n_seeds = 7, n_cores = n_cores, progress = FALSE, seed = 2)$beta_total,
    spaccCoverage(d$x, d$coords, n_seeds = 7, n_cores = n_cores, progress = FALSE, seed = 2)$coverage,
    spaccPhylo(d$x, d$coords, tree, metric = c("mpd", "mntd", "pd"), n_seeds = 7,
               n_cores = n_cores, progress = FALSE, seed = 2)$curves,
    spaccFunc(d$x, d$coords, traits, metric = c("fdis", "fric"), n_seeds = 7,
              n_cores = n_cores, progress = FALSE, seed = 2)$curves,
    spacc(d$x, d$coords, n_seeds = 7, method = "gaussian", n_cores = n_cores,
          progress = FALSE, seed = 2)$orders
  )
  expect_identical(runs(1L), runs(3L))
})


# ---- Running totals against full passes ------------------------------------

test_that("Hill numbers along an order equal Hill numbers of the cumulative abundances", {
  d <- make_community()
  q <- c(0, 0.5, 1, 2, 3)
  h <- spaccHill(d$x, d$coords, q = q, n_seeds = 3, progress = FALSE, seed = 4)
  for (s in 1:3) {
    cum <- cumulative_along(d$x, h$orders[s, ])
    for (qi in seq_along(q)) {
      direct <- apply(cum, 1, function(a) spacc:::calc_hill_number(as.numeric(a), q[qi]))
      expect_equal(h$curves[[qi]][s, ], direct, tolerance = 1e-12)
    }
  }
})

test_that("coverage and richness along an order equal the full estimates", {
  d <- make_community()
  # spacc() draws the same orders from the same seed
  orders <- spacc(d$x, d$coords, n_seeds = 3, progress = FALSE, seed = 4)$orders
  cv <- spaccCoverage(d$x, d$coords, n_seeds = 3, progress = FALSE, seed = 4)
  for (s in 1:3) {
    cum <- cumulative_along(d$x, orders[s, ])
    expect_identical(cv$coverage[s, ], apply(cum, 1, function(a) spacc:::calc_coverage(as.numeric(a))))
    expect_identical(cv$richness[s, ], as.integer(rowSums(cum > 0)))
  }
  inc <- spaccCoverage(d$x, d$coords, n_seeds = 3, coverage = "chiu", progress = FALSE, seed = 4)
  for (s in 1:3) {
    o <- orders[s, ]
    cum <- cumulative_along(d$x, o)
    incidence <- cumulative_along((d$x > 0) * 1L, o)
    direct <- vapply(seq_along(o), function(k) {
      spacc:::calc_chiu_coverage(as.numeric(cum[k, ]), as.integer(incidence[k, ]), k, Inf)
    }, numeric(1))
    expect_identical(inc$coverage[s, ], direct)
  }
})

test_that("phylogenetic metrics carried over between species additions equal recomputed ones", {
  d <- make_community(s = 15)
  tree <- ape::rcoal(15, tip.label = paste0("sp", 1:15))
  colnames(d$x) <- tree$tip.label
  ph <- spaccPhylo(d$x, d$coords, tree, metric = c("mpd", "mntd"), n_seeds = 2,
                   progress = FALSE, seed = 4)
  dist <- spacc:::.phylo_distances(tree, colnames(d$x))
  for (s in 1:2) {
    cum <- cumulative_along(d$x, ph$orders[s, ])
    expect_identical(ph$curves$mpd[s, ], apply(cum, 1, function(a) spacc:::calc_mpd(dist, a > 0)))
    expect_identical(ph$curves$mntd[s, ], apply(cum, 1, function(a) spacc:::calc_mntd(dist, a > 0)))
  }
})


# ---- Coordinates give what their distance matrix gives ---------------------

test_that("wavefront and distance decay sweep radii as a scan of every site does", {
  for (geo in c(FALSE, TRUE)) {
    d <- make_community(geo = geo)
    dist <- distances(d$coords, method = d$distance)
    wf <- spaccWavefront(d$x, d$coords, n_seeds = 4, distance = d$distance,
                         progress = FALSE, seed = 6)
    wf2 <- spaccWavefront(d$x, dist, n_seeds = 4, distance = d$distance,
                          progress = FALSE, seed = 6)
    for (part in c("curves", "sites_included", "radius", "dr")) {
      expect_identical(wf[[part]], wf2[[part]])
    }
    set.seed(6)
    seeds <- sample.int(nrow(d$x), 4, replace = TRUE)
    pa <- d$x > 0
    for (s in 1:4) {
      inside <- lapply(wf$radius, function(r) which(as.matrix(dist)[seeds[s], ] <= r))
      expect_identical(wf$curves[s, ], vapply(inside, function(i) sum(colSums(pa[i, , drop = FALSE]) > 0), integer(1)))
      expect_identical(wf$sites_included[s, ], lengths(inside))
    }
    dd <- distanceDecay(d$x, d$coords, n_seeds = 4, distance = d$distance, progress = FALSE, seed = 6)
    dd2 <- distanceDecay(d$x, dist, n_seeds = 4, distance = d$distance, progress = FALSE, seed = 6)
    expect_identical(dd$curves, dd2$curves)
    expect_identical(dd$breaks, dd2$breaks)
  }
})

test_that("taxonomic beta reads the same distances from coordinates as from the matrix", {
  for (geo in c(FALSE, TRUE)) {
    d <- make_community(geo = geo)
    a <- spaccBeta(d$x, d$coords, n_seeds = 5, method = "nn_walk", distance = d$distance,
                   progress = FALSE, seed = 3)
    b <- spaccBeta(d$x, distances(d$coords, method = d$distance), n_seeds = 5,
                   method = "nn_walk", distance = d$distance, progress = FALSE, seed = 3)
    for (part in c("beta_total", "beta_turnover", "beta_nestedness", "distance")) {
      expect_identical(a[[part]], b[[part]])
    }
  }
})

test_that("pairwise beta for betaDecay equals the pair-by-pair count", {
  d <- make_community(n = 40)
  pa <- d$x > 0
  for (index in c("sorensen", "jaccard")) {
    bd <- betaDecay(d$x, d$coords, index = index, progress = FALSE)
    dist <- as.matrix(stats::dist(d$coords))
    pairs <- which(upper.tri(dist), arr.ind = TRUE)
    pairs <- pairs[order(pairs[, 1], pairs[, 2]), ]
    a <- rowSums(pa[pairs[, 1], ] & pa[pairs[, 2], ])
    b <- rowSums(pa[pairs[, 1], ] & !pa[pairs[, 2], ])
    cc <- rowSums(!pa[pairs[, 1], ] & pa[pairs[, 2], ])
    denom <- if (index == "sorensen") 2 * a + b + cc else a + b + cc
    expect_identical(bd$pairs$dissimilarity, ifelse(denom > 0, (b + cc) / denom, 0))
    expect_identical(bd$pairs$site_i, unname(pairs[, 1]))
    expect_equal(bd$pairs$distance, dist[pairs], tolerance = 1e-14)
  }
})

test_that("zeta neighbourhoods from coordinates equal those from the matrix", {
  for (geo in c(FALSE, TRUE)) {
    d <- make_community(geo = geo)
    a <- zetaDiversity(d$x, d$coords, orders = 1:6, n_samples = 30, distance = d$distance,
                       seed = 8, progress = FALSE)
    b <- zetaDiversity(d$x, distances(d$coords, method = d$distance), orders = 1:6,
                       n_samples = 30, distance = d$distance, seed = 8, progress = FALSE)
    expect_identical(a$zeta, b$zeta)
    expect_identical(a$zeta_sd, b$zeta_sd)
  }
})


# ---- Gaussian walk ---------------------------------------------------------

test_that("Gaussian walks from coordinates and from the matrix agree and leave the RNG in step", {
  for (geo in c(FALSE, TRUE)) {
    d <- make_community(n = 90, geo = geo)
    # a tight cluster far away makes the last weights of most walks underflow
    shift <- if (geo) c(60, 20) else c(5000, 5000)
    d$coords$x[1:5] <- d$coords$x[1:5] + shift[1]
    d$coords$y[1:5] <- d$coords$y[1:5] + shift[2]
    for (sigma in list(NULL, if (geo) 5 else 0.5)) {
      run <- function(cc, n_cores) {
        s <- spacc(d$x, cc, n_seeds = 9, method = "gaussian", sigma = sigma,
                   distance = d$distance, n_cores = n_cores, progress = FALSE, seed = 12)
        list(orders = s$orders, sigma = s$sigma, next_draw = stats::runif(1))
      }
      ref <- run(d$coords, 1L)
      expect_identical(run(d$coords, 4L), ref)
      expect_identical(run(distances(d$coords, method = d$distance), 4L), ref)
    }
  }
})

test_that("the default bandwidth is the median positive distance of the matrix", {
  d <- make_community(n = 61)
  d$coords[2, ] <- d$coords[1, ]
  dist <- spacc:::cpp_distance_matrix(d$coords$x, d$coords$y, "euclidean")
  expect_identical(spacc:::.median_positive_distance(d$coords, NULL, "euclidean", 2L),
                   stats::median(dist[dist > 0]))
  expect_identical(spacc:::.median_positive_distance(d$coords[c(1, 1), ], NULL, "euclidean"),
                   NA_real_)
})


# ---- Null models -----------------------------------------------------------

# The R implementations the compiled null models follow draw for draw.
reference_curveball <- function(m) {
  nr <- nrow(m)
  row_cols <- lapply(seq_len(nr), function(i) which(m[i, ] == 1L))
  for (t in seq_len(5L * nr)) {
    ab <- sample(nr, 2)
    a <- ab[1]; b <- ab[2]
    only_a <- setdiff(row_cols[[a]], row_cols[[b]])
    only_b <- setdiff(row_cols[[b]], row_cols[[a]])
    n_a <- length(only_a); n_b <- length(only_b)
    n_trade <- min(n_a, n_b)
    if (n_trade == 0) next
    n_swap <- sample.int(n_trade, 1)
    swap_a <- if (n_a == 1) only_a else only_a[sample.int(n_a, n_swap)]
    swap_b <- if (n_b == 1) only_b else only_b[sample.int(n_b, n_swap)]
    row_cols[[a]] <- sort(c(setdiff(row_cols[[a]], swap_a), swap_b))
    row_cols[[b]] <- sort(c(setdiff(row_cols[[b]], swap_b), swap_a))
  }
  result <- matrix(0L, nrow = nr, ncol = ncol(m))
  for (i in seq_len(nr)) result[i, row_cols[[i]]] <- 1L
  result
}

reference_swap <- function(m, n_swaps, pairs = NULL) {
  for (s in seq_len(n_swaps)) {
    rows <- if (is.null(pairs)) sample(nrow(m), 2) else pairs[sample.int(nrow(pairs), 1), ]
    cols <- sample(ncol(m), 2)
    sub <- m[rows, cols]
    if ((sub[1, 1] == 1 && sub[2, 2] == 1 && sub[1, 2] == 0 && sub[2, 1] == 0) ||
        (sub[1, 1] == 0 && sub[2, 2] == 0 && sub[1, 2] == 1 && sub[2, 1] == 1)) {
      m[rows, cols] <- 1L - sub
    }
  }
  m
}

test_that("null models draw as their R reference implementations", {
  set.seed(21)
  m <- matrix(rbinom(40 * 12, 1, 0.35), 40, 12)
  pairs <- which(upper.tri(diag(40)) & matrix(runif(1600) < 0.2, 40), arr.ind = TRUE)
  storage.mode(pairs) <- "integer"
  check <- function(compiled, reference) {
    set.seed(5); a <- compiled(); after_a <- runif(1)
    set.seed(5); b <- reference(); after_b <- runif(1)
    expect_identical(a, b)
    expect_identical(after_a, after_b)
  }
  check(function() spacc:::curveball(m), function() reference_curveball(m))
  check(function() spacc:::independent_swap(m, 5L * sum(m)),
        function() reference_swap(m, 5L * sum(m)))
  check(function() spacc:::cpp_independent_swap(m, 300, unname(pairs)),
        function() reference_swap(m, 300, unname(pairs)))
  coords <- data.frame(x = runif(40), y = runif(40))
  q <- data.frame(x = runif(40), y = runif(40))
  expect_identical(
    spacc:::cpp_nearest_point(q$x, q$y, coords$x, coords$y),
    vapply(1:40, function(i) which.min((q$x[i] - coords$x)^2 + (q$y[i] - coords$y)^2), integer(1))
  )
})
