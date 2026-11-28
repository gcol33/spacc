map_fixture <- function() {
  set.seed(7)
  n <- 40
  coords <- data.frame(x = runif(n), y = runif(n))
  x <- matrix(rpois(n * 25, 0.8), n, 25)
  list(x = x, coords = coords,
       d = as.matrix(stats::dist(coords)))
}

# The k nearest sites of site i (itself first, ties to the lower index): the
# neighbourhood `knn` accumulates from i in its first k steps.
neighbourhood <- function(d, i, k) order(d[i, ], seq_len(ncol(d)))[seq_len(k)]

test_that("map = TRUE needs map_k in a valid range", {
  fx <- map_fixture()
  expect_error(spaccHill(fx$x, fx$coords, n_seeds = 2, map = TRUE, progress = FALSE),
               "needs `map_k`")
  expect_error(spaccHill(fx$x, fx$coords, n_seeds = 2, map = TRUE, map_k = 0,
                         progress = FALSE), "between 1 and 40")
  expect_error(spaccCoverage(fx$x, fx$coords, n_seeds = 2, map = TRUE, map_k = 41,
                             progress = FALSE), "between 1 and 40")
  expect_error(spaccBeta(fx$x, fx$coords, n_seeds = 2, map = TRUE, map_k = 1,
                         progress = FALSE), "between 2 and 40")
})

test_that("Hill map holds the Hill numbers of each site's k-neighbourhood", {
  fx <- map_fixture()
  k <- 5
  h <- spaccHill(fx$x, fx$coords, q = c(0, 2), n_seeds = 2, method = "knn",
                 map = TRUE, map_k = k, progress = FALSE)
  pooled <- t(vapply(seq_len(nrow(fx$x)), function(i) {
    colSums(fx$x[neighbourhood(fx$d, i, k), , drop = FALSE])
  }, numeric(ncol(fx$x))))
  q0 <- rowSums(pooled > 0)
  q2 <- apply(pooled, 1, function(n) { p <- n[n > 0] / sum(n); 1 / sum(p^2) })
  expect_equal(h$site_values$q0, q0)
  expect_equal(h$site_values$q2, q2, tolerance = 1e-12)
  expect_gt(length(unique(h$site_values$q0)), 1)
})

test_that("map_k = 1 maps each site alone; the last step is the same everywhere", {
  fx <- map_fixture()
  h1 <- spaccHill(fx$x, fx$coords, q = 0, n_seeds = 2, map = TRUE, map_k = 1,
                  progress = FALSE)
  expect_equal(h1$site_values$q0, rowSums(fx$x > 0))
  hn <- spaccHill(fx$x, fx$coords, q = 0, n_seeds = 2, map = TRUE,
                  map_k = nrow(fx$x), progress = FALSE)
  expect_equal(unique(hn$site_values$q0), sum(colSums(fx$x) > 0))
})

test_that("coverage map reads richness and individuals at k sites", {
  fx <- map_fixture()
  k <- 4
  cv <- spaccCoverage(fx$x, fx$coords, n_seeds = 2, method = "knn",
                      map = TRUE, map_k = k, progress = FALSE)
  pooled <- t(vapply(seq_len(nrow(fx$x)), function(i) {
    colSums(fx$x[neighbourhood(fx$d, i, k), , drop = FALSE])
  }, numeric(ncol(fx$x))))
  expect_equal(cv$site_values$richness, rowSums(pooled > 0))
  expect_equal(cv$site_values$individuals, rowSums(pooled))
  expect_true(all(c("coverage", "richness", "individuals") %in% names(cv$site_values)))
})

test_that("beta map compares the first k - 1 sites with the k-th", {
  fx <- map_fixture()
  k <- 3
  b <- spaccBeta(fx$x, fx$coords, n_seeds = 2, method = "knn",
                 map = TRUE, map_k = k, progress = FALSE)
  pa <- fx$x > 0
  sor <- vapply(seq_len(nrow(fx$x)), function(i) {
    nb <- neighbourhood(fx$d, i, k)
    pool <- colSums(pa[nb[-k], , drop = FALSE]) > 0
    new <- pa[nb[k], ]
    a <- sum(pool & new); bb <- sum(pool & !new); cc <- sum(!pool & new)
    (bb + cc) / (2 * a + bb + cc)
  }, numeric(1))
  expect_equal(b$site_values$beta_total, sor)
})
