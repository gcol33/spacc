test_that("spaccBeta returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)

  result <- spaccBeta(species, coords, n_seeds = 5,
                      parallel = FALSE, progress = FALSE)

  expect_s3_class(result, "spacc_beta")
  expect_equal(result$n_sites, 20)
  expect_equal(result$n_seeds, 5)
  expect_equal(result$index, "sorensen")

  # Beta matrices should be n_seeds x (n_sites - 1)
  expect_equal(dim(result$beta_total), c(5, 19))
  expect_equal(dim(result$beta_turnover), c(5, 19))
  expect_equal(dim(result$beta_nestedness), c(5, 19))
})


test_that("Beta components sum to total", {
  skip_on_cran()

  set.seed(123)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.4), nrow = 15)

  result <- spaccBeta(species, coords, n_seeds = 3,
                      parallel = FALSE, progress = FALSE)

  # turnover + nestedness should equal total (within tolerance)
  computed_total <- result$beta_turnover + result$beta_nestedness
  expect_equal(computed_total, result$beta_total, tolerance = 1e-10)
})


test_that("Beta diversity values are bounded 0-1", {
  skip_on_cran()

  set.seed(456)
  coords <- data.frame(x = runif(25), y = runif(25))
  species <- matrix(rbinom(25 * 12, 1, 0.35), nrow = 25)

  result <- spaccBeta(species, coords, n_seeds = 5,
                      parallel = FALSE, progress = FALSE)

  expect_true(all(result$beta_total >= 0 & result$beta_total <= 1))
  expect_true(all(result$beta_turnover >= 0 & result$beta_turnover <= 1))
  expect_true(all(result$beta_nestedness >= 0 & result$beta_nestedness <= 1))
})


test_that("Jaccard and Sorensen give different results", {
  skip_on_cran()

  set.seed(789)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)

  result_sor <- spaccBeta(species, coords, n_seeds = 3, index = "sorensen",
                          parallel = FALSE, progress = FALSE, seed = 1)
  result_jac <- spaccBeta(species, coords, n_seeds = 3, index = "jaccard",
                          parallel = FALSE, progress = FALSE, seed = 1)

  # Should be different
  expect_false(identical(result_sor$beta_total, result_jac$beta_total))
})


test_that("spaccBeta print works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)

  result <- spaccBeta(species, coords, n_seeds = 3,
                      parallel = FALSE, progress = FALSE, seed = 1)

  expect_output(print(result), "spacc beta diversity")
})


test_that("spaccBeta summary returns data.frame", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(20), y = runif(20))
  species <- matrix(rbinom(20 * 10, 1, 0.3), nrow = 20)

  result <- spaccBeta(species, coords, n_seeds = 3,
                      parallel = FALSE, progress = FALSE, seed = 1)

  summ <- summary(result)
  expect_s3_class(summ, "data.frame")
  expect_true("step" %in% names(summ))
  expect_true("beta_total" %in% names(summ))
  expect_true("beta_turnover" %in% names(summ))
  expect_true("beta_nestedness" %in% names(summ))
  expect_true("mean_distance" %in% names(summ))
  expect_equal(nrow(summ), 19)
})


test_that("spaccBeta with map = TRUE stores site_values", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)

  result <- spaccBeta(species, coords, n_seeds = 3, map = TRUE, map_k = 3,
                      parallel = FALSE, progress = FALSE, seed = 1)

  expect_false(is.null(result$site_values))
  expect_equal(nrow(result$site_values), 15)
  expect_true("beta_total" %in% names(result$site_values))
})


test_that("spaccBeta map error without map data", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)

  result <- spaccBeta(species, coords, n_seeds = 3,
                      parallel = FALSE, progress = FALSE, seed = 1)

  expect_error(as_sf(result), "No map data")
})


test_that("spaccBeta with spacc_dist coords", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)

  d <- distances(coords)
  result <- spaccBeta(species, d, n_seeds = 3,
                      parallel = FALSE, progress = FALSE, seed = 1)

  expect_s3_class(result, "spacc_beta")
})


test_that("spaccBeta functional returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)
  traits <- matrix(rnorm(8 * 3), nrow = 8)
  colnames(species) <- paste0("sp", 1:8)
  rownames(traits) <- paste0("sp", 1:8)

  result <- spaccBeta(species, coords, traits = traits, n_seeds = 3,
                           parallel = FALSE, progress = FALSE, seed = 1)

  expect_s3_class(result, "spacc_beta")
  expect_equal(result$beta_type, "functional")
  expect_equal(result$n_seeds, 3)
})


test_that("spaccBeta functional jaccard works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)
  traits <- matrix(rnorm(8 * 3), nrow = 8)

  result <- spaccBeta(species, coords, traits = traits, n_seeds = 3,
                           index = "jaccard",
                           parallel = FALSE, progress = FALSE, seed = 1)

  expect_equal(result$index, "jaccard")
})


test_that("spaccBeta phylogenetic returns correct structure", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)

  skip_if_not_installed("ape")
  # tip distances of a dated tree: an ultrametric matrix
  phylo_dist <- as.matrix(cophenetic(hclust(dist(matrix(rnorm(8 * 2), 8)), "average")))

  result <- spaccBeta(species, coords, tree = phylo_dist, n_seeds = 3,
                            parallel = FALSE, progress = FALSE, seed = 1)

  expect_s3_class(result, "spacc_beta")
  expect_equal(result$beta_type, "phylogenetic")
})


test_that("spaccBeta phylogenetic jaccard works", {
  skip_on_cran()

  set.seed(42)
  coords <- data.frame(x = runif(15), y = runif(15))
  species <- matrix(rbinom(15 * 8, 1, 0.3), nrow = 15)

  skip_if_not_installed("ape")
  # tip distances of a dated tree: an ultrametric matrix
  phylo_dist <- as.matrix(cophenetic(hclust(dist(matrix(rnorm(8 * 2), 8)), "average")))

  result <- spaccBeta(species, coords, tree = phylo_dist, n_seeds = 3,
                            index = "jaccard",
                            parallel = FALSE, progress = FALSE, seed = 1)

  expect_equal(result$index, "jaccard")
})


test_that("spaccBeta phylogenetic errors on bad tree input", {
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 5, 1, 0.3), nrow = 10)

  expect_error(
    spaccBeta(species, coords, tree = "not_a_tree", n_seeds = 1,
              parallel = FALSE, progress = FALSE),
    "tree must be"
  )
})


test_that("spaccBeta functional errors on missing species in traits", {
  coords <- data.frame(x = runif(10), y = runif(10))
  species <- matrix(rbinom(10 * 5, 1, 0.3), nrow = 10)
  colnames(species) <- paste0("sp", 1:5)
  traits <- matrix(rnorm(3 * 3), nrow = 3)
  rownames(traits) <- paste0("sp", 1:3)

  expect_error(
    spaccBeta(species, coords, traits = traits, n_seeds = 1,
              parallel = FALSE, progress = FALSE),
    "Some species"
  )
})


# Phylogenetic and functional partitions -------------------------------------

test_that("phylogenetic beta partitions shared and unique branch length", {
  skip_if_not_installed("ape")

  tree <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  sites <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), c(1, 0, 0, 0), c(0, 1, 0, 0))
  colnames(sites) <- c("A", "B", "C", "D")
  coords <- data.frame(x = c(0, 1), y = 0)
  first_step <- function(rows, ...) {
    b <- spaccBeta(sites[rows, ], coords, tree = tree, n_seeds = 1,
                   parallel = FALSE, progress = FALSE, seed = 1, ...)
    c(b$beta_total[1], b$beta_turnover[1], b$beta_nestedness[1])
  }

  # {A, B} and {C, D} have no branch in common: complete turnover
  expect_equal(first_step(1:2), c(1, 1, 0))
  # {A} and {B} share the branch above their ancestor (1) and hold 1 each
  expect_equal(first_step(3:4), c(0.5, 0.5, 0))
  # {A, B} and {A}: 2 shared, 1 unique to the first, none to the second
  expect_equal(first_step(c(1, 3)), c(0.2, 0, 0.2))
  expect_equal(first_step(c(1, 3), index = "jaccard"), c(1 / 3, 0, 1 / 3))
})


test_that("phylogenetic beta matches betapart along an accumulation", {
  skip_if_not_installed("ape")
  skip_if_not_installed("betapart")

  set.seed(3)
  n <- 10
  tree <- ape::rcoal(14)
  x <- matrix(rbinom(n * 14, 1, 0.3), n)
  x[rowSums(x) == 0, 1] <- 1L
  colnames(x) <- tree$tip.label
  orders <- rbind(seq_len(n), rev(seq_len(n)))
  dist_mat <- as.matrix(dist(seq_len(n)))

  for (index in c("sorensen", "jaccard")) {
    got <- spacc:::beta_phylogenetic(x, tree, dist_mat, orders, index, FALSE)
    for (s in seq_len(nrow(orders))) {
      pool <- x[orders[s, 1], ]
      for (step in seq_len(n - 1)) {
        site <- x[orders[s, step + 1], ]
        ref <- betapart::phylo.beta.pair(rbind(pool, site), tree, index.family = index)
        expect_equal(c(got$beta_turnover[s, step], got$beta_nestedness[s, step],
                       got$beta_total[s, step]),
                     as.numeric(unlist(ref)), tolerance = 1e-10)
        pool <- pmax(pool, site)
      }
    }
  }
})


test_that("phylogenetic beta on a star tree is taxonomic beta", {
  skip_if_not_installed("ape")

  set.seed(5)
  x <- matrix(rbinom(12 * 10, 1, 0.4), 12)
  colnames(x) <- paste0("sp", 1:10)
  coords <- data.frame(x = runif(12), y = runif(12))
  star <- ape::stree(10, "star", tip.label = colnames(x))
  star$edge.length <- rep(1, 10)
  star$root.edge <- 0

  taxonomic <- spaccBeta(x, coords, n_seeds = 4, parallel = FALSE, progress = FALSE, seed = 1)
  on_star <- spaccBeta(x, coords, tree = star, n_seeds = 4, parallel = FALSE,
                       progress = FALSE, seed = 1)
  expect_equal(on_star$beta_total, taxonomic$beta_total)
  expect_equal(on_star$beta_turnover, taxonomic$beta_turnover)
})


test_that("phylogenetic beta takes an ultrametric distance matrix as its tree", {
  skip_if_not_installed("ape")

  set.seed(6)
  tree <- ape::rcoal(8)
  x <- matrix(rbinom(10 * 8, 1, 0.4), 10)
  colnames(x) <- tree$tip.label
  coords <- data.frame(x = runif(10), y = runif(10))
  run <- function(tree) spaccBeta(x, coords, tree = tree, n_seeds = 3, parallel = FALSE,
                                  progress = FALSE, seed = 1)

  from_tree <- run(tree)
  from_matrix <- run(ape::cophenetic.phylo(tree)[colnames(x), colnames(x)])
  expect_equal(from_matrix$beta_total, from_tree$beta_total)
  expect_equal(from_matrix$beta_nestedness, from_tree$beta_nestedness)

  not_a_tree <- matrix(runif(64), 8)
  not_a_tree <- (not_a_tree + t(not_a_tree)) / 2
  diag(not_a_tree) <- 0
  expect_error(run(not_a_tree), "ultrametric")
  expect_error(run(ape::unroot(tree)), "rooted")
})


test_that("functional beta partitions shared and unique trait volume", {
  # One trait, so a volume is a range
  traits <- matrix(c(0, 4, 2, 6, 10, 11, 1, 3), ncol = 1,
                   dimnames = list(letters[1:8], "size"))
  sites <- matrix(0L, 4, 8, dimnames = list(NULL, letters[1:8]))
  sites[1, c("a", "b")] <- 1L   # range [0, 4]
  sites[2, c("c", "d")] <- 1L   # range [2, 6]
  sites[3, c("e", "f")] <- 1L   # range [10, 11]
  sites[4, c("g", "h")] <- 1L   # range [1, 3]
  coords <- data.frame(x = c(0, 1), y = 0)
  first_step <- function(rows, ...) {
    b <- spaccBeta(sites[rows, ], coords, traits = traits, n_seeds = 1,
                   parallel = FALSE, progress = FALSE, seed = 1, ...)
    c(b$beta_total[1], b$beta_turnover[1], b$beta_nestedness[1])
  }

  # [0, 4] and [2, 6] share no species but overlap on [2, 4]: a = 2, b = c = 2
  expect_equal(first_step(1:2), c(0.5, 0.5, 0))
  expect_equal(first_step(1:2, index = "jaccard"), c(2 / 3, 2 / 3, 0))
  # disjoint ranges: complete turnover
  expect_equal(first_step(c(1, 3)), c(1, 1, 0))
  # [1, 3] lies inside [0, 4]: a = 2, b = 2, c = 0, nestedness only
  expect_equal(first_step(c(1, 4)), c(1 / 3, 0, 1 / 3))
})


test_that("functional beta equals betapart where the convex hulls are boxes", {
  # Communities A, B and C of the example of betapart::functional.beta.pair():
  # four species at the corners of a rectangle each
  traits <- cbind(c(1, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5), c(1, 2, 4, 1, 2, 3, 5, 1, 4, 3, 5))
  dimnames(traits) <- list(paste0("sp", 1:11), c("trait1", "trait2"))
  comm <- matrix(0L, 3, 11, dimnames = list(c("A", "B", "C"), rownames(traits)))
  comm["A", c(1, 2, 4, 5)] <- 1L
  comm["B", c(1, 3, 8, 9)] <- 1L
  comm["C", c(6, 7, 10, 11)] <- 1L
  coords <- data.frame(x = c(0, 1), y = 0)
  first_step <- function(rows) {
    b <- spaccBeta(comm[rows, ], coords, traits = traits, n_seeds = 1,
                   parallel = FALSE, progress = FALSE, seed = 1)
    c(sim = b$beta_turnover[1], sne = b$beta_nestedness[1], sor = b$beta_total[1])
  }

  # A = [1,2]^2 (volume 1) inside B = [1,4]^2 (volume 9)
  expect_equal(first_step(c("A", "B")), c(sim = 0, sne = 0.8, sor = 0.8))
  # A and C = [3,5]^2 do not overlap
  expect_equal(first_step(c("A", "C")), c(sim = 1, sne = 0, sor = 1))
  # B and C overlap on [3,4]^2: a = 1, b = 8, c = 3
  expect_equal(first_step(c("B", "C")), c(sim = 0.75, sne = 11 / 13 - 0.75, sor = 11 / 13))

  skip_on_cran()
  skip_if_not_installed("betapart")
  ref <- betapart::functional.beta.pair(comm, traits, index.family = "sorensen")
  pair <- function(d, i, j) as.matrix(d)[i, j]
  for (rows in list(c("A", "B"), c("A", "C"), c("B", "C"))) {
    got <- first_step(rows)
    expect_equal(got[["sor"]], pair(ref$funct.beta.sor, rows[1], rows[2]), tolerance = 1e-6)
    expect_equal(got[["sim"]], pair(ref$funct.beta.sim, rows[1], rows[2]), tolerance = 1e-6)
  }
})


test_that("functional beta gives no volume to fewer species than traits + 1", {
  traits <- cbind(c(0, 1, 0, 1, 5), c(0, 0, 1, 1, 5))
  rownames(traits) <- paste0("sp", 1:5)
  sites <- matrix(0L, 2, 5, dimnames = list(NULL, rownames(traits)))
  sites[1, 1:4] <- 1L
  sites[2, c(1, 5)] <- 1L   # two species, two traits: no volume
  b <- spaccBeta(sites, data.frame(x = 0:1, y = 0), traits = traits, n_seeds = 2,
                 parallel = FALSE, progress = FALSE, seed = 1)
  # the four-species site holds all the volume: total 1, nestedness only
  expect_equal(b$beta_total[, 1], c(1, 1))
  expect_equal(b$beta_turnover[, 1], c(0, 0))
})
