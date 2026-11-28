sar_fixture <- function(n_sites = 30, n_species = 12, n_seeds = 6) {
  set.seed(11)
  coords <- data.frame(x = runif(n_sites, 0, 10), y = runif(n_sites, 0, 10))
  species <- matrix(rbinom(n_sites * n_species, 1, 0.3), nrow = n_sites)
  species[1, ] <- 1L
  species[rowSums(species) == 0, 1] <- 1L
  sac <- spacc(species, coords, n_seeds = n_seeds, method = "knn",
               parallel = FALSE, progress = FALSE, seed = 1)
  list(coords = coords, species = species, sac = sac)
}


# --- spaccEndemism(map = TRUE): endemism richness (Kier et al. 2009) ---------

test_that("per-site endemism is the sum of range fractions", {
  coords <- data.frame(x = c(0, 1, 2, 3), y = c(0, 0, 0, 0))
  species <- cbind(
    c(1, 0, 0, 0),   # one site: 1 range equivalent at site 1
    c(1, 1, 0, 0),   # two sites: 1/2 each
    c(1, 1, 1, 0),   # three sites: 1/3 each
    c(0, 0, 0, 3)    # one site, abundance 3: 1 range equivalent at site 4
  )

  result <- spaccEndemism(species, coords, n_seeds = 2, map = TRUE,
                          parallel = FALSE, progress = FALSE, seed = 1)
  sv <- result$site_values

  expect_equal(sv$endemism, c(1 + 1 / 2 + 1 / 3, 1 / 2 + 1 / 3, 1 / 3, 1))
  expect_equal(sum(sv$endemism), 4)
  expect_equal(sv$endemism_prop, sv$endemism / 4)
  expect_equal(sv$site_id, 1:4)
  expect_equal(sv$x, coords$x)
})


test_that("per-site endemism varies between sites and sums to total richness", {
  fx <- sar_fixture()
  result <- spaccEndemism(fx$species, fx$coords, n_seeds = 3, map = TRUE,
                          parallel = FALSE, progress = FALSE, seed = 1)
  sv <- result$site_values

  expect_gt(length(unique(round(sv$endemism, 10))), 1)
  expect_equal(sum(sv$endemism), sum(colSums(fx$species) > 0))
  expect_equal(sum(sv$endemism_prop), 1)
  expect_equal(sv$endemism,
               as.vector((fx$species > 0) %*% (1 / colSums(fx$species > 0))))
})


# --- sesars(): effort accumulated along the site orders ----------------------

test_that("sesars accumulates effort in the order the sites are added", {
  fx <- sar_fixture()
  effort <- seq(1, 59, by = 2)
  fit <- sesars(fx$sac, effort)
  d <- fit$data

  expect_equal(nrow(d), fx$sac$n_seeds * fx$sac$n_sites)
  for (s in seq_len(fx$sac$n_seeds)) {
    rows <- d[d$seed == s, ]
    expect_equal(rows$area, seq_len(fx$sac$n_sites))
    expect_equal(rows$effort, cumsum(effort[fx$sac$orders[s, ]]))
    expect_equal(rows$richness, as.numeric(fx$sac$curves[s, ]))
  }
  # every order ends with the effort of all sites
  expect_equal(unique(d$effort[d$area == fx$sac$n_sites]), sum(effort))
})


test_that("sesars recovers planted area and effort exponents", {
  fx <- sar_fixture()
  set.seed(5)
  effort <- rexp(fx$sac$n_sites, rate = 0.2) + 0.5

  planted <- fx$sac
  for (s in seq_len(planted$n_seeds)) {
    cum_effort <- cumsum(effort[planted$orders[s, ]])
    planted$curves[s, ] <- 2 * seq_len(planted$n_sites)^0.3 * cum_effort^0.15
  }

  fit <- suppressWarnings(sesars(planted, effort, model = "power"))
  expect_equal(unname(fit$coef), c(log(2), 0.3, 0.15), tolerance = 1e-8)
  expect_equal(fit$r_squared, 1)
})


# --- sfar(): Hanski et al. (2013) -------------------------------------------

test_that("metapopulation capacity of two fragments matches the closed form", {
  # m = [0, a1^x a2^y f; a2^x a1^y f, 0] has leading eigenvalue
  # (a1 a2)^((x + y) / 2) f, with f = exp(-d / dispersal)
  lambda <- spacc:::.metapop_capacity(area = c(2, 3), cx = c(0, 1), cy = c(0, 0),
                                      dispersal = 2, scaling = c(1.5, 1),
                                      distance = "euclidean")
  expect_equal(lambda, 6^1.25 * exp(-0.5))

  # the kernel is cut off at 0.01 for distant fragments
  far <- spacc:::.metapop_capacity(area = c(2, 3), cx = c(0, 100), cy = c(0, 0),
                                   dispersal = 2, scaling = c(1.5, 1),
                                   distance = "euclidean")
  expect_equal(far, 6^1.25 * 0.01)

  # three equal fragments at mutual distance 1: m = a^(x + y) f (J - I),
  # leading eigenvalue 2 a^(x + y) f
  tri <- spacc:::.metapop_capacity(area = c(4, 4, 4), cx = c(0, 1, 0.5),
                                   cy = c(0, 0, sqrt(3) / 2), dispersal = 1,
                                   scaling = c(2, 1), distance = "euclidean")
  expect_equal(tri, 2 * 4^3 * exp(-1))

  expect_equal(spacc:::.metapop_capacity(5, 0, 0, 1, c(1.5, 1), "euclidean"), 0)
})


test_that("sfar counts the fragments reached along each site order", {
  fx <- sar_fixture()
  patches <- kmeans(fx$coords, centers = 4)$cluster
  fit <- sfar(fx$sac, patches, dispersal = 3)
  d <- fit$data

  for (s in seq_len(fx$sac$n_seeds)) {
    visited <- patches[fx$sac$orders[s, ]]
    n_frag <- vapply(seq_along(visited), function(k) length(unique(visited[1:k])),
                     integer(1))
    rows <- d[d$seed == s, ]
    expect_equal(rows$n_fragments, n_frag[rows$area])
    # steps inside a single fragment have no capacity and are not fitted
    expect_equal(rows$area, which(n_frag > 1))
  }
  expect_true(all(d$n_fragments >= 2 & d$n_fragments <= 4))
  # knn orders stay inside the seed's patch for several steps
  expect_true(any(d$n_fragments[d$area > 4] < 4))
})


test_that("sfar capacity at a step is that of the accumulated fragments", {
  fx <- sar_fixture()
  patches <- kmeans(fx$coords, centers = 4)$cluster
  fit <- sfar(fx$sac, patches, dispersal = 3, scaling = c(2, 1))

  k <- 20
  first <- fx$sac$orders[1, seq_len(k)]
  area <- as.numeric(table(patches[first]))
  cx <- as.numeric(tapply(fx$coords$x[first], patches[first], mean))
  cy <- as.numeric(tapply(fx$coords$y[first], patches[first], mean))
  d <- as.matrix(dist(cbind(cx, cy)))
  m <- outer(area^2, area) * pmax(exp(-d / 3), 0.01)
  diag(m) <- 0
  expected <- max(Re(eigen(m, only.values = TRUE)$values))

  row <- fit$data[fit$data$seed == 1 & fit$data$area == k, ]
  expect_equal(row$capacity, expected)
})


test_that("sfar recovers planted area exponent and fragmentation coefficient", {
  fx <- sar_fixture()
  patches <- kmeans(fx$coords, centers = 4)$cluster
  first <- sfar(fx$sac, patches, dispersal = 3)

  planted <- fx$sac
  for (i in seq_len(nrow(first$data))) {
    r <- first$data[i, ]
    planted$curves[r$seed, r$area] <- 3 * r$area^0.25 * exp(-40 / r$capacity)
  }
  fit <- suppressWarnings(sfar(planted, patches, dispersal = 3))

  expect_equal(unname(fit$coef), c(log(3), 0.25, 40), tolerance = 1e-8)
  expect_equal(names(fit$coef), c("log_c", "z", "b"))
})


test_that("sfar needs the dispersal distance of the taxon and keeps the bird scaling", {
  fx <- sar_fixture()
  patches <- kmeans(fx$coords, centers = 4)$cluster
  expect_error(sfar(fx$sac, patches), "needs `dispersal`")

  fit <- sfar(fx$sac, patches, dispersal = 3)
  expect_equal(fit$dispersal, 3)
  # x = 1.5, y = 1 for birds and mammals (Hanski et al. 2013, p. 12718)
  expect_equal(fit$scaling, c(1.5, 1))
})


test_that("sfar print writes the sign of the fragmentation term once", {
  fx <- sar_fixture()
  patches <- kmeans(fx$coords, centers = 4)$cluster
  fit <- sfar(fx$sac, patches, dispersal = 3)

  fit$coef["b"] <- 0.25
  out <- capture.output(print(fit))
  expect_true(any(grepl("exp(-0.25 / lambda)", out, fixed = TRUE)))
  expect_true(any(grepl("Fragmentation reduces richness", out, fixed = TRUE)))

  fit$coef["b"] <- -0.25
  out <- capture.output(print(fit))
  expect_true(any(grepl("exp(0.25 / lambda)", out, fixed = TRUE)))
  expect_false(any(grepl("--", out[-2], fixed = TRUE)))
  expect_true(any(grepl("No additional fragmentation penalty", out, fixed = TRUE)))
})


test_that("sfar and sesars reject objects without usable site orders", {
  fx <- sar_fixture()
  patches <- rep(1:3, each = 10)

  expect_error(sfar(fx$sac, rep(1, 30), dispersal = 3), "at least two fragments")
  expect_error(sfar(fx$sac, patches[-1], dispersal = 3), "patches must match")
  expect_error(sfar(fx$sac, patches, dispersal = -1), "positive")
  expect_error(sesars(fx$sac, 1:5), "effort length")

  no_orders <- fx$sac
  no_orders$orders <- NULL
  expect_error(sesars(no_orders, rep(1, 30)), "site orders")
  expect_error(sfar(no_orders, patches, dispersal = 3), "site orders")
})
