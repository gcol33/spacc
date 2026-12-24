# Shared argument checks of the front doors: n_seeds, sigma, longitude and
# latitude under haversine distance, and count data for coverage estimators.

check_data <- function(n = 12, n_sp = 8, seed = 11) {
  set.seed(seed)
  list(coords = data.frame(x = runif(n), y = runif(n)),
       species = matrix(rpois(n * n_sp, 2), n, n_sp,
                        dimnames = list(NULL, paste0("sp", seq_len(n_sp)))))
}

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
