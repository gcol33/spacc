#' Accumulate beta diversity along a site order
#'
#' Analyze how beta diversity changes as sites are accumulated spatially.
#' Partitions beta diversity into turnover (species replacement) and
#' nestedness (species loss) components following Baselga (2010).
#'
#' @param x A site-by-species matrix (presence/absence or abundance).
#' @param coords A data.frame with columns `x` and `y`, or a `spacc_dist` object.
#'   Not needed (`NULL`, the default) when the order reads no positions:
#'   `method = "random"`, `"collector"`, or `order`.
#' @param traits Optional species-by-traits matrix or data.frame of numeric
#'   traits (row names matching species). When supplied, functional beta
#'   diversity is computed.
#' @param tree Optional rooted phylogenetic tree of class `phylo` with branch
#'   lengths, or an ultrametric matrix of pairwise phylogenetic distances (the
#'   tip distances of a dated tree). When supplied, phylogenetic beta diversity
#'   is computed. Supply at most one of `traits` or `tree`.
#' @param n_seeds Integer. Number of random starting points. Default 50.
#' @param method Character. Accumulation method, one of those of [spacc()]:
#'   `"knn"` (default), `"kncn"`, `"nn_walk"`, `"random"`, `"gaussian"`,
#'   `"cone"` or `"collector"`.
#' @param order Optional site order(s) that replace `method`, as in [spacc()],
#'   for example the `orders` of a `spacc` object. Default `NULL`.
#' @param index Character. Dissimilarity index: `"sorensen"` (default) or `"jaccard"`.
#' @param distance Character. Distance method: `"euclidean"` or `"haversine"`.
#' @param parallel Logical. Use parallel processing? Default `TRUE`.
#' @param n_cores Integer. Number of cores.
#' @param progress Logical. Show progress? Default `interactive()`, so on in an interactive session and off in scripts.
#' @param seed Integer. Random seed.
#' @param map Logical. If `TRUE`, run accumulation from every site as seed
#'   and store per-site beta values at `map_k` sites for spatial mapping.
#'   Enables [as_sf()] and `plot(type = "map")`. Default `FALSE`.
#' @param map_k Integer. With `map = TRUE`, the step whose beta values are
#'   mapped: the beta diversity between the first `map_k - 1` sites
#'   accumulated from each site and the `map_k`-th. Required with
#'   `map = TRUE`; at least 2.
#' @param focal_points Optional focal points for `method = "knn"`. See [spacc()].
#' @param focal_domain Optional polygonal focal domain. See [spacc()].
#' @param pool Optional vector with one value per site (habitat, degradation
#'   level, region) grouping sites into pools. The partition is then also
#'   computed between pooled assemblages along the same orders.
#'
#' @return An object of class `spacc_beta` containing:
#'   \item{beta_total}{Matrix of total beta diversity (n_seeds x n_sites-1)}
#'   \item{beta_turnover}{Matrix of turnover component}
#'   \item{beta_nestedness}{Matrix of nestedness component}
#'   \item{distance}{Matrix of cumulative distances}
#'   \item{pooled}{With `pool`: the same four matrices for the pooled
#'     assemblages (n_seeds x n_pools-1), plus `pool` and `n_pools`; else `NULL`}
#'   \item{orders}{Matrix of 1-based site indices (n_seeds x n_sites): the
#'     order in which each seed visited the sites, as in [spacc()]}
#'   \item{n_seeds, n_sites, method, index}{Parameters used}
#'   \item{distance_type}{The `distance` argument used}
#'
#' @details
#' At each step of spatial accumulation, beta diversity is calculated between
#' the accumulated species pool and the newly added site. This reveals how
#' species composition changes as you expand spatially.
#'
#' **Interpretation:**
#' - High turnover: New sites contribute different species (replacement)
#' - High nestedness: New sites contribute subsets of existing species (loss)
#'
#' The sum of turnover and nestedness equals total beta diversity.
#'
#' The taxonomic partition is computed from three species counts: \eqn{a}
#' shared by the accumulated pool and the new site, \eqn{b} found in the pool
#' only and \eqn{c} in the site only. The functional and phylogenetic variants
#' keep the formulas and measure \eqn{a}, \eqn{b} and \eqn{c} in other units.
#'
#' Supplying `tree` computes phylogenetic beta diversity (Leprieur et al.
#' 2012): \eqn{a} is the branch length the two assemblages share, \eqn{b} and
#' \eqn{c} the branch length each holds alone. An assemblage holds every branch
#' between one of its species and the root of the tree, as in
#' `betapart::phylo.beta.pair()`. The Sorensen total is one minus the PhyloSor
#' similarity of Bryant et al. (2008). Two assemblages with no branch in common
#' score 1, and on a star tree with equal branch lengths the partition equals
#' the taxonomic one.
#'
#' Supplying `traits` computes functional beta diversity (Villeger et al.
#' 2013): \eqn{a} is the volume of trait space the two assemblages share,
#' \eqn{b} and \eqn{c} the volume each fills alone. The volume of an
#' assemblage is the functional richness of [spaccFunc()], the box spanned by
#' the ranges of its species on each trait, so the shared volume is the product
#' of the overlaps of the two ranges trait by trait. With a single trait this
#' is the convex-hull partition of `betapart::functional.beta.pair()`; with
#' several traits the box contains the convex hull. As for functional
#' richness, an assemblage has no volume until it holds more species than
#' there are traits and they differ on every trait; the partition is 0 at a
#' step where neither the pool nor the site has any.
#'
#' The taxonomic, functional, and phylogenetic variants all return a
#' `spacc_beta` object whose `beta_type` field records which was computed.
#' `map = TRUE` is supported for the taxonomic variant only.
#'
#' With `pool`, sites are aggregated into pooled assemblages (a species is
#' present in a pool if it occurs in any of its sites) and the partition is
#' repeated between pools: each site order becomes the order in which its
#' pools are first reached, and the distance between two pools is the mean
#' distance between their sites. Partitions at the two resolutions can
#' disagree, for example when degraded habitats are homogenised at the pool
#' level while individual sites still differ (Jones et al. 2025).
#' `summary(x, resolution = "pooled")` and
#' `plot(x, resolution = "pooled")` or `"both"` show the pooled partition.
#'
#' @references
#' Baselga, A. (2010). Partitioning the turnover and nestedness components
#' of beta diversity. Global Ecology and Biogeography, 19, 134-143.
#'
#' Bryant, J.A., Lamanna, C., Morlon, H., Kerkhoff, A.J., Enquist, B.J., et al.
#' (2008). Microbes on mountainsides: contrasting elevational patterns of
#' bacterial and plant diversity. Proceedings of the National Academy of
#' Sciences of the United States of America, 105, 11505-11511.
#'
#' Jones, F.A.M., Hardenbol, A.A., Hekkala, A.-M., et al. (2025). Partitioning
#' beta diversity at two spatial resolutions reveals biotic homogenisation
#' with habitat degradation. Diversity and Distributions, 31, e70080.
#' \doi{10.1111/ddi.70080}
#'
#' Leprieur, F., Albouy, C., De Bortoli, J., Cowman, P.F., Bellwood, D.R., et al.
#' (2012). Quantifying phylogenetic beta diversity: distinguishing between
#' "true" turnover of lineages and phylogenetic diversity gradients. PLoS ONE,
#' 7, e42760. \doi{10.1371/journal.pone.0042760}
#'
#' Villeger, S., Grenouillet, G. & Brosse, S. (2013). Decomposing functional
#' beta-diversity reveals that low functional beta-diversity is driven by low
#' functional turnover in European fish assemblages. Global Ecology and
#' Biogeography, 22, 671-681.
#'
#' @seealso [betapart::beta.pair()] for pairwise beta diversity
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(50), y = runif(50))
#' species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
#'
#' beta <- spaccBeta(species, coords, n_seeds = 30)
#' plot(beta)
#'
#' # Compare Sorensen vs Jaccard
#' beta_jac <- spaccBeta(species, coords, index = "jaccard")
#'
#' # Functional beta diversity (pass a species-by-traits matrix)
#' traits <- matrix(rnorm(30 * 3), nrow = 30)
#' rownames(traits) <- colnames(species) <- paste0("sp", 1:30)
#' beta_func <- spaccBeta(species, coords, traits = traits)
#' }
#'
#' @aliases as.data.frame.spacc_beta plot.spacc_beta print.spacc_beta summary.spacc_beta
#' @export
spaccBeta <- function(x,
                      coords = NULL,
                      traits = NULL,
                      tree = NULL,
                      n_seeds = 50L,
                      method = c("knn", "kncn", "nn_walk", "random", "gaussian", "cone", "collector"),
                      index = c("sorensen", "jaccard"),
                      distance = c("euclidean", "haversine"),
                      parallel = TRUE,
                      n_cores = NULL,
                      progress = interactive(),
                      seed = NULL,
                      map = FALSE,
                      map_k = NULL,
                      focal_points = NULL,
                      focal_domain = NULL,
                      pool = NULL,
                      order = NULL) {

  method <- match.arg(method)
  index <- match.arg(index)
  distance <- match.arg(distance)
  n_seeds <- .check_n_seeds(n_seeds)

  if (!is.null(traits) && !is.null(tree)) {
    stop("Supply either `traits` (functional beta) or `tree` (phylogenetic beta), not both.")
  }
  if (map && (!is.null(traits) || !is.null(tree))) {
    stop("`map = TRUE` is supported for taxonomic beta only (no `traits`/`tree`).")
  }

  if (!is.null(seed)) set.seed(seed)

  n_cores <- resolve_cores(n_cores, parallel)

  x <- .as_species_matrix(x)
  map_k <- if (map) .check_map_k(map_k, nrow(x), method, order, coords, min_k = 2L) else NULL
  species_pa <- (x > 0) * 1L
  storage.mode(species_pa) <- "integer"

  site <- .resolve_sites(coords, nrow(x), method, distance, order)
  coord_data <- site$coords

  n_sites <- nrow(x)
  n_species <- ncol(x)
  ordering <- .accumulation_orders(method, coord_data, n_seeds, distance,
                                   site$dist_mat, focal_points, focal_domain,
                                   n_cores = n_cores, order = order,
                                   n_sites = nrow(x))
  n_seeds <- ordering$n_seeds

  # Every variant reports the cumulative distance along the orders, which is
  # unknown (NA) for sites without positions
  dist_mat <- site$dist_mat
  if (is.null(coord_data) && is.null(dist_mat)) {
    dist_mat <- matrix(NA_real_, n_sites, n_sites)
  }
  if (is.null(dist_mat) && (!is.null(traits) || !is.null(tree) || !is.null(pool))) {
    if (progress) cli_info("Computing site distances")
    dist_mat <- cpp_distance_matrix(coord_data$x, coord_data$y, distance)
  }

  # Dispatch on the requested dimension; the same partition runs on sites and,
  # with `pool`, on pooled assemblages.
  beta_type <- if (!is.null(tree)) "phylogenetic" else if (!is.null(traits)) "functional" else "taxonomic"
  partition <- function(pa, dmat, orders, map_k) {
    switch(beta_type,
      phylogenetic = beta_phylogenetic(pa, tree, dmat, orders, index, progress),
      functional = beta_functional(pa, traits, dmat, orders, index, progress),
      taxonomic = beta_taxonomic(pa, dmat, orders, index, n_cores, progress, map_k,
                                 coord_data, method, distance))
  }
  comp <- partition(species_pa, dist_mat, ordering$orders, map_k)

  pooled <- NULL
  if (!is.null(pool)) {
    pools <- .pool_sites(species_pa, dist_mat, ordering$orders, pool)
    pooled <- c(partition(pools$pa, pools$dist_mat, pools$orders, NULL)[
                  c("beta_total", "beta_turnover", "beta_nestedness", "distance")],
                list(pool = pool, n_pools = nrow(pools$pa)))
  }

  if (progress) cli_success("Done")

  structure(
    list(
      beta_total = comp$beta_total,
      beta_turnover = comp$beta_turnover,
      beta_nestedness = comp$beta_nestedness,
      distance = comp$distance,
      pooled = pooled,
      orders = ordering$orders,
      coords = coord_data,
      site_values = comp$site_values,
      n_seeds = n_seeds,
      n_sites = n_sites,
      n_species = n_species,
      method = ordering$method,
      distance_type = distance,
      focal_points = ordering$focal_points,
      index = index,
      beta_type = beta_type,
      call = match.call()
    ),
    class = "spacc_beta"
  )
}


# Pooled assemblages for spaccBeta(pool = ): presence in any site of a pool,
# each site order turned into the order in which its pools are first reached,
# and the mean distance between the sites of two pools (the site distance
# when every pool is one site).
.pool_sites <- function(species_pa, dist_mat, orders, pool) {
  if (length(pool) != nrow(species_pa)) stop("pool must have one value per site", call. = FALSE)
  if (anyNA(pool)) stop("pool must not contain NA", call. = FALSE)
  groups <- unique(pool)
  if (length(groups) < 2) stop("pool needs at least two groups", call. = FALSE)
  id <- match(pool, groups)

  pa <- (rowsum(species_pa, id) > 0) * 1L
  storage.mode(pa) <- "integer"
  rownames(pa) <- as.character(groups)

  members <- split(seq_along(id), id)
  n <- length(groups)
  group_dist <- matrix(0, n, n)
  for (g in seq_len(n - 1)) {
    for (h in (g + 1):n) {
      group_dist[g, h] <- group_dist[h, g] <- mean(dist_mat[members[[g]], members[[h]]])
    }
  }

  group_orders <- t(apply(orders, 1, function(o) unique(id[o])))
  list(pa = pa, dist_mat = group_dist, orders = group_orders)
}


#' @export
print.spacc_beta <- function(x, ...) {
  cat(sprintf("spacc beta diversity: %d sites, %d seeds\n",
              x$n_sites, x$n_seeds))
  cat(sprintf("Index: %s, Method: %s\n", x$index, x$method))
  final_line <- function(label, part) {
    cat(sprintf("%s: %.3f (turnover: %.3f, nestedness: %.3f)\n", label,
                mean(.final_per_seed(part$beta_total)),
                mean(.final_per_seed(part$beta_turnover)),
                mean(.final_per_seed(part$beta_nestedness))))
  }
  final_line("Mean final beta", x)
  if (!is.null(x$pooled)) {
    final_line(sprintf("Mean final beta, %d pools", x$pooled$n_pools), x$pooled)
  }
  invisible(x)
}


#' @export
summary.spacc_beta <- function(object, ci_level = 0.95, resolution = c("site", "pooled"),
                               ...) {
  resolution <- match.arg(resolution)
  part <- if (resolution == "site") object else object$pooled
  if (is.null(part)) stop("No pooled partition; rerun spaccBeta() with `pool`", call. = FALSE)
  total <- .curve_stats(part$beta_total, ci_level)
  data.frame(
    step = seq_len(ncol(part$beta_total)),
    mean_distance = colMeans(part$distance),
    beta_total = total$mean,
    beta_total_lower = total$lower,
    beta_total_upper = total$upper,
    beta_turnover = colMeans(part$beta_turnover),
    beta_nestedness = colMeans(part$beta_nestedness)
  )
}


#' @export
plot.spacc_beta <- function(x, type = c("curve", "map"), partition = TRUE,
                            xaxis = c("sites", "distance"),
                            ci = TRUE, ci_alpha = 0.2,
                            component = c("beta_total", "beta_turnover", "beta_nestedness"),
                            point_size = 3, palette = "viridis",
                            resolution = c("site", "pooled", "both"), ...) {
  type <- match.arg(type)
  resolution <- match.arg(resolution)

  if (type == "map") {
    component <- match.arg(component)
    return(.plot_site_map(x, component,
                          title = sprintf("Beta diversity map: %s", component),
                          subtitle = sprintf("%d sites, %s (%s)", x$n_sites, x$index, x$method),
                          point_size = point_size, palette = palette))
  }

  check_suggests("ggplot2")

  xaxis <- match.arg(xaxis)
  levels <- if (resolution == "both") c("site", "pooled") else resolution
  summ <- do.call(rbind, lapply(levels, function(r) {
    s <- summary(x, resolution = r)
    s$resolution <- r
    s
  }))

  if (xaxis == "sites") {
    summ$x <- summ$step + 1  # step 1 = second site (or pool)
    xlab <- if (resolution == "site") "Sites accumulated" else "Sites or pools accumulated"
  } else {
    summ$x <- summ$mean_distance
    xlab <- "Cumulative distance"
  }
  ylab <- paste0("Beta diversity (", x$index, ")")
  title <- "Beta Diversity Accumulation"

  if (!partition && resolution != "both") {
    return(.plot_curve(summ, x = "x", y = "beta_total",
                       lower = "beta_total_lower", upper = "beta_total_upper",
                       xlab = xlab, ylab = ylab, title = title,
                       ci = ci, ci_alpha = ci_alpha))
  }

  components <- if (partition) c("Total", "Turnover", "Nestedness") else "Total"
  columns <- c(Total = "beta_total", Turnover = "beta_turnover", Nestedness = "beta_nestedness")
  df <- do.call(rbind, lapply(components, function(cmp) {
    data.frame(x = summ$x, value = summ[[columns[[cmp]]]], component = cmp,
               resolution = summ$resolution)
  }))
  df$component <- factor(df$component, levels = c("Total", "Turnover", "Nestedness"))
  df$resolution <- factor(df$resolution, levels = c("site", "pooled"),
                          labels = c("Sites", "Pools"))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = value, color = component)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_color_manual(values = c("Total" = "#2E7D32",
                                            "Turnover" = "#1565C0",
                                            "Nestedness" = "#C62828")) +
    ggplot2::labs(x = xlab, y = ylab, color = "Component", title = title) +
    spacc_theme() +
    ggplot2::theme(legend.position = "bottom")
  if (resolution != "site") {
    p <- p + ggplot2::geom_point(data = df[df$resolution == "Pools", ], size = 1.5)
  }
  if (resolution == "both") p <- p + ggplot2::facet_wrap(~ resolution, scales = "free_x")
  if (xaxis == "sites") {
    p <- p + ggplot2::scale_x_continuous(breaks = function(lim) {
      b <- pretty(lim)
      b[b == round(b)]
    })
  }
  p
}


#' @export
as_sf.spacc_beta <- function(x, crs = NULL) .as_sf_site_values(x, crs)


# ============================================================================
# INTERNAL COMPUTE HELPERS (taxonomic / functional / phylogenetic)
# ============================================================================

# Taxonomic beta via the C++ backend; optionally per-site map values.
beta_taxonomic <- function(species_pa, dist_mat, orders, index, n_cores,
                           progress, map_k, coord_data, method, distance) {
  use_jaccard <- index == "jaccard"

  if (progress) cli_info(sprintf("Computing beta diversity (%s, %d seeds)",
                                  index, nrow(orders)))

  run <- function(orders) {
    if (is.null(dist_mat)) {
      cpp_beta_coords_order_parallel(species_pa, coord_data$x, coord_data$y, orders - 1L,
                                     use_jaccard, distance, n_cores)
    } else {
      cpp_beta_order_parallel(species_pa, dist_mat, orders - 1L, use_jaccard, n_cores)
    }
  }
  result <- run(orders)

  site_values <- NULL
  if (!is.null(map_k)) {
    if (progress) cli_info("Computing per-site beta map values (all sites as seeds)")
    site_values <- .site_map_values(method, coord_data, distance, dist_mat, n_cores,
      function(orders) {
        map_result <- run(orders)
        map_result[c("beta_total", "beta_turnover", "beta_nestedness")]
      }, col = map_k - 1L)
    if (progress) cli_success("Map values computed")
  }

  list(
    beta_total = result$beta_total,
    beta_turnover = result$beta_turnover,
    beta_nestedness = result$beta_nestedness,
    distance = result$distance,
    site_values = site_values
  )
}


# Baselga partition from the amount shared by two assemblages (a) and the
# amounts unique to each (b, c): branch lengths or trait-space volumes.
.beta_partition <- function(a, b, c, use_jaccard) {
  min_bc <- min(b, c)
  if (use_jaccard) {
    total_den <- a + b + c
    turn_num <- 2 * min_bc
    turn_den <- a + 2 * min_bc
  } else {
    total_den <- 2 * a + b + c
    turn_num <- min_bc
    turn_den <- a + min_bc
  }
  total <- if (total_den > 0) (b + c) / total_den else 0
  turnover <- if (turn_den > 0) turn_num / turn_den else 0
  c(total = total, turnover = turnover, nestedness = total - turnover)
}


# Partition between the accumulated pool and each new site along every order.
# `start(site)` gives the state of a pool holding one site; `add(pool, site)`
# returns the amounts `abc` (shared, unique to the pool, unique to the site)
# and the pool after the site has joined it.
.beta_along_orders <- function(orders, dist_mat, use_jaccard, start, add) {
  n_orderings <- nrow(orders)
  n_steps <- ncol(orders) - 1L
  beta_total <- matrix(0, n_orderings, n_steps)
  beta_turn <- matrix(0, n_orderings, n_steps)
  beta_nest <- matrix(0, n_orderings, n_steps)
  distances <- matrix(0, n_orderings, n_steps)

  for (s in seq_len(n_orderings)) {
    visit_order <- orders[s, ]
    pool <- start(visit_order[1])
    for (step in seq_len(n_steps)) {
      next_site <- visit_order[step + 1L]
      distances[s, step] <- dist_mat[visit_order[step], next_site]
      joined <- add(pool, next_site)
      part <- .beta_partition(joined$abc[1], joined$abc[2], joined$abc[3], use_jaccard)
      beta_total[s, step] <- part[["total"]]
      beta_turn[s, step] <- part[["turnover"]]
      beta_nest[s, step] <- part[["nestedness"]]
      pool <- joined$pool
    }
  }

  list(
    beta_total = beta_total,
    beta_turnover = beta_turn,
    beta_nestedness = beta_nest,
    distance = t(apply(distances, 1, cumsum)),
    site_values = NULL
  )
}


# Functional beta (Villeger et al. 2013): the partition of the trait-space
# volume shared by, and unique to, the accumulated pool and each new site.
# The volume of an assemblage is the box spanned by its species' ranges on
# each trait (the FRic of spaccFunc(): 0 unless there are more species than
# traits), so two volumes intersect in the box of their overlapping ranges.
# The pool is the set of accumulated species with its range on each trait.
beta_functional <- function(species_pa, traits, dist_mat, orders, index, progress) {
  traits <- .match_traits(traits, colnames(species_pa), ncol(species_pa))
  stopifnot("traits must be numeric" = is.numeric(traits))
  n_traits <- ncol(traits)

  if (progress) cli_info(sprintf("Computing functional beta diversity (%s, %d seeds)",
                                  index, nrow(orders)))

  # Range of each site on each trait; an empty site has the empty range
  # (Inf, -Inf), which has no volume and overlaps nothing.
  site_bound <- function(bound, empty) {
    out <- matrix(empty, nrow(species_pa), n_traits)
    for (site in seq_len(nrow(species_pa))) {
      present <- species_pa[site, ] > 0
      if (any(present)) out[site, ] <- apply(traits[present, , drop = FALSE], 2, bound)
    }
    out
  }
  lower <- site_bound(min, Inf)
  upper <- site_bound(max, -Inf)
  present <- species_pa > 0
  volume <- function(lo, hi, n_present) {
    if (n_present > n_traits) prod(pmax(hi - lo, 0)) else 0
  }

  .beta_along_orders(orders, dist_mat, index == "jaccard",
    start = function(site) {
      list(lo = lower[site, ], hi = upper[site, ], present = present[site, ])
    },
    add = function(pool, site) {
      pool_volume <- volume(pool$lo, pool$hi, sum(pool$present))
      site_volume <- volume(lower[site, ], upper[site, ], sum(present[site, ]))
      shared <- if (pool_volume > 0 && site_volume > 0) {
        prod(pmax(pmin(pool$hi, upper[site, ]) - pmax(pool$lo, lower[site, ]), 0))
      } else {
        0
      }
      list(abc = c(shared, pool_volume - shared, site_volume - shared),
           pool = list(lo = pmin(pool$lo, lower[site, ]), hi = pmax(pool$hi, upper[site, ]),
                       present = pool$present | present[site, ]))
    })
}


# Phylogenetic beta (Leprieur et al. 2012): the partition of the branch length
# shared by, and unique to, the accumulated pool and each new site. An
# assemblage holds every branch between one of its species and the root.
beta_phylogenetic <- function(species_pa, tree, dist_mat, orders, index, progress) {
  branches <- .tree_branches(tree, colnames(species_pa), ncol(species_pa))

  if (progress) cli_info(sprintf("Computing phylogenetic beta diversity (%s, %d seeds)",
                                  index, nrow(orders)))

  site_branches <- (species_pa %*% branches$on_path) > 0
  len <- branches$length

  .beta_along_orders(orders, dist_mat, index == "jaccard",
    start = function(site) site_branches[site, ],
    add = function(pool, site) {
      new <- site_branches[site, ]
      list(abc = c(sum(len[pool & new]), sum(len[pool & !new]), sum(len[new & !pool])),
           pool = pool | new)
    })
}


# Branches of a rooted tree: a species x branch incidence, 1 where the branch
# lies between the species' tip and the root, and the branch lengths. A
# distance matrix stands for a tree only when it is ultrametric; its tree is
# then the average-linkage dendrogram, whose tip distances reproduce it.
.tree_branches <- function(tree, species_names, n_species) {
  check_suggests("ape")
  if (is.matrix(tree)) tree <- .ultrametric_tree(tree, species_names)
  if (!inherits(tree, "phylo")) stop("tree must be a phylo object or distance matrix")
  if (is.null(tree$edge.length)) {
    stop("Phylogenetic beta diversity needs a tree with branch lengths", call. = FALSE)
  }
  if (!ape::is.rooted(tree)) {
    stop("Phylogenetic beta diversity needs a rooted tree", call. = FALSE)
  }

  tip <- .species_tips(tree, species_names, n_species) + 1L
  n_nodes <- max(tree$edge)
  parent <- integer(n_nodes)
  branch_above <- integer(n_nodes)
  parent[tree$edge[, 2]] <- tree$edge[, 1]
  branch_above[tree$edge[, 2]] <- seq_len(nrow(tree$edge))

  on_path <- matrix(0L, n_species, nrow(tree$edge))
  for (sp in seq_len(n_species)) {
    node <- tip[sp]
    while (parent[node] > 0L) {
      on_path[sp, branch_above[node]] <- 1L
      node <- parent[node]
    }
  }
  list(on_path = on_path, length = tree$edge.length)
}


.ultrametric_tree <- function(dist_mat, species_names) {
  if (nrow(dist_mat) != ncol(dist_mat) || !isSymmetric(unname(dist_mat))) {
    stop("A phylogenetic distance matrix must be square and symmetric", call. = FALSE)
  }
  if (is.null(rownames(dist_mat)) && length(species_names) == nrow(dist_mat)) {
    dimnames(dist_mat) <- list(species_names, species_names)
  }
  dendrogram <- stats::hclust(stats::as.dist(dist_mat), method = "average")
  rebuilt <- as.matrix(stats::cophenetic(dendrogram))
  if (max(abs(rebuilt - dist_mat)) > 1e-8 * max(dist_mat)) {
    stop("Phylogenetic beta diversity partitions branch lengths, which a distance ",
         "matrix gives only when it is ultrametric; pass the tree as a `phylo` object",
         call. = FALSE)
  }
  ape::as.phylo(dendrogram)
}
