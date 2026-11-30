# Every accumulation function takes the site orders of spacc(): all methods,
# user-supplied orders, and no coordinates where the order reads none.

set.seed(42)
n_sites <- 24L
n_species <- 12L
coords <- data.frame(x = runif(n_sites), y = runif(n_sites))
abund <- matrix(rpois(n_sites * n_species, 1.2), nrow = n_sites,
                dimnames = list(NULL, paste0("sp", seq_len(n_species))))
traits <- matrix(rnorm(n_species * 2), nrow = n_species,
                 dimnames = list(colnames(abund), NULL))
phylo_dist <- as.matrix(dist(traits))
pool <- rep(1:4, each = 6)

methods <- eval(formals(spacc)$method)

doors <- list(
  spacc = function(...) spacc(abund, ...),
  spaccHill = function(...) spaccHill(abund, ...),
  spaccHillBeta = function(...) spaccHillBeta(abund, ...),
  spaccHillCoverage = function(...) spaccHillCoverage(abund, ..., target_coverage = 0.8),
  spaccBeta = function(...) spaccBeta(abund, ...),
  spaccBeta_func = function(...) spaccBeta(abund, ..., traits = traits),
  spaccBeta_pool = function(...) spaccBeta(abund, ..., pool = pool),
  spaccCoverage = function(...) spaccCoverage(abund, ...),
  spaccPhylo = function(...) spaccPhylo(abund, ..., tree = phylo_dist),
  spaccFunc = function(...) spaccFunc(abund, ..., traits = traits),
  spaccRedundancy = function(...) spaccRedundancy(abund, ..., traits = traits),
  spaccEndemism = function(...) spaccEndemism(abund, ...),
  spaccDiversity = function(...) spaccDiversity(abund, ..., fun = sum)
)
run <- function(door, ...) doors[[door]](..., progress = FALSE)

test_that("the accumulation functions offer the methods of spacc()", {
  for (f in c("spaccHill", "spaccHillBeta", "spaccHillCoverage", "spaccBeta",
              "spaccCoverage", "spaccPhylo", "spaccFunc", "spaccRedundancy",
              "spaccEndemism", "spaccNetwork", "spaccDiversity")) {
    expect_identical(eval(formals(get(f))$method), methods, info = f)
  }
})

test_that("every method runs, prints and summarises in every function", {
  for (door in names(doors)) for (m in methods) {
    obj <- suppressWarnings(run(door, coords = coords, n_seeds = 3, method = m))
    expect_identical(obj$method, m, info = paste(door, m))
    expect_output(print(obj))
    expect_no_error(summary(obj))
  }
})

test_that("functions accumulate along the orders they are given", {
  sac <- spacc(abund, coords, n_seeds = 4, method = "cone", cone_width = 0.5,
               seed = 1, progress = FALSE)
  hill <- spaccHill(abund, coords, q = 0, order = sac$orders, progress = FALSE)
  expect_identical(hill$orders, sac$orders)
  expect_equal(hill$curves[[1]], sac$curves, ignore_attr = TRUE)
  expect_identical(hill$method, "user")
  end <- spaccEndemism(abund, coords, order = sac$orders, progress = FALSE)
  expect_equal(end$richness, sac$curves, ignore_attr = TRUE)
  cov <- spaccCoverage(abund, coords, order = sac$orders, progress = FALSE)
  expect_equal(cov$richness, sac$curves, ignore_attr = TRUE)
  expect_error(spaccHill(abund, coords, order = rep(1, n_sites), progress = FALSE),
               "permutation")
})

test_that("the mean random-order curve follows the exact expectation", {
  # occupancies low enough that the curve still rises at the last sites
  sparse <- rbind(diag(n_sites), diag(n_sites))[seq_len(n_sites) + 6L, ]
  sparse[cbind(seq_len(n_sites - 1L), seq_len(n_sites - 1L) + 1L)] <- 1
  sac <- spacc(sparse, n_seeds = 4000, method = "random", seed = 1, progress = FALSE)
  expected <- mao_tau(sparse)$expected
  se <- apply(sac$curves, 2, sd) / sqrt(nrow(sac$curves))
  expect_true(all(abs(colMeans(sac$curves) - expected) < 5 * se + 1e-8))
  hill <- spaccHill(sparse, q = 0, n_seeds = 4000, method = "random", seed = 1,
                    progress = FALSE)
  expect_equal(hill$curves[[1]], sac$curves, ignore_attr = TRUE)
})

test_that("coordinates are optional where the order reads none", {
  for (door in names(doors)) {
    for (m in c("random", "collector")) {
      with_xy <- suppressWarnings(run(door, coords = coords, n_seeds = 3, method = m, seed = 5))
      without <- suppressWarnings(run(door, n_seeds = 3, method = m, seed = 5))
      field <- intersect(c("curves", "richness", "beta_total", "hills", "beta"), names(without))[1]
      expect_equal(without[[field]], with_xy[[field]], info = paste(door, m))
      expect_null(without$coords)
    }
    expect_no_error(suppressWarnings(run(door, order = n_sites:1)))
    expect_error(run(door), "needs `coords`", info = door)
  }
  beta <- spaccBeta(abund, method = "random", n_seeds = 2, progress = FALSE)
  expect_true(all(is.na(beta$distance)))
})

test_that("objects without coordinates print, plot and extrapolate", {
  skip_if_not_installed("ggplot2")
  for (door in names(doors)) {
    obj <- suppressWarnings(run(door, n_seeds = 5, method = "random"))
    expect_output(print(obj))
    expect_s3_class(plot(obj), "ggplot")
  }
  sac <- spacc(abund, n_seeds = 10, method = "random", seed = 1, progress = FALSE)
  expect_s3_class(extrapolate(sac), "spacc_fit")
  expect_s3_class(compare(sac, sac), "spacc_comp")
  expect_s3_class(dar(sac, area_method = "count"), "spacc_dar")
  expect_error(dar(sac), "needs site coordinates")
  grouped <- spacc(abund, method = "random", groups = rep(c("a", "b"), 6),
                   n_seeds = 3, progress = FALSE)
  expect_s3_class(grouped, "spacc")
})

test_that("maps, support and time still need what they read", {
  expect_error(spaccHill(abund, method = "random", map = TRUE, map_k = 3,
                         progress = FALSE), "needs `coords`")
  expect_error(spaccHill(abund, coords, method = "collector", map = TRUE, map_k = 3,
                         progress = FALSE), "starts one order")
  expect_error(spaccEndemism(abund, method = "random", map = TRUE, progress = FALSE),
               "needs `coords`")
  expect_error(spacc(abund, method = "random", support = "France", progress = FALSE),
               "needs `coords`")
  expect_error(spacc(abund, coords[-1, ], method = "random", progress = FALSE),
               "same number of rows")
})

test_that("random orders from every site start at that site", {
  ord <- spacc:::.accumulation_orders("random", coords, n_sites, all_sites = TRUE)$orders
  expect_identical(ord[, 1], seq_len(n_sites))
  expect_true(all(apply(ord, 1, function(o) setequal(o, seq_len(n_sites)))))
  m <- spaccHill(abund, coords, q = 0, method = "random", map = TRUE, map_k = 1,
                 progress = FALSE)
  expect_equal(m$site_values$q0, rowSums(abund > 0), ignore_attr = TRUE)
  expect_identical(dim(spacc:::.random_orders(1L, c(NA, NA, 1L))), c(3L, 1L))
})

test_that("spaccNetwork takes every method and user orders", {
  inter <- data.frame(site = rep(seq_len(n_sites), each = 4),
                      lower = sample(letters[1:5], 96, TRUE),
                      upper = sample(LETTERS[1:5], 96, TRUE))
  for (m in methods) {
    net <- spaccNetwork(inter, coords, n_seeds = 2, method = m, progress = FALSE)
    expect_identical(net$method, m)
  }
  net <- spaccNetwork(inter, coords, order = n_sites:1, progress = FALSE)
  expect_identical(net$orders[1, ], n_sites:1)
})

test_that("ses() reruns curves built on user orders and without coordinates", {
  objs <- list(spacc(abund, coords, order = n_sites:1, progress = FALSE),
               spaccHill(abund, order = n_sites:1, progress = FALSE),
               spaccBeta(abund, method = "random", n_seeds = 3, progress = FALSE),
               spaccPhylo(abund, order = n_sites:1, tree = phylo_dist, progress = FALSE),
               spaccFunc(abund, order = n_sites:1, traits = traits, progress = FALSE))
  for (obj in objs) {
    expect_s3_class(ses(obj, abund, n_perm = 9, progress = FALSE), "spacc_ses")
  }
})
