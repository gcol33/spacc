# Accumulate beta diversity along a site order

Analyze how beta diversity changes as sites are accumulated spatially.
Partitions beta diversity into turnover (species replacement) and
nestedness (species loss) components following Baselga (2010).

## Usage

``` r
spaccBeta(
  x,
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
  order = NULL
)
```

## Arguments

- x:

  A site-by-species matrix (presence/absence or abundance).

- coords:

  A data.frame with columns `x` and `y`, or a `spacc_dist` object. Not
  needed (`NULL`, the default) when the order reads no positions:
  `method = "random"`, `"collector"`, or `order`.

- traits:

  Optional species-by-traits matrix or data.frame of numeric traits (row
  names matching species). When supplied, functional beta diversity is
  computed.

- tree:

  Optional rooted phylogenetic tree of class `phylo` with branch
  lengths, or an ultrametric matrix of pairwise phylogenetic distances
  (the tip distances of a dated tree). When supplied, phylogenetic beta
  diversity is computed. Supply at most one of `traits` or `tree`.

- n_seeds:

  Integer. Number of random starting points. Default 50.

- method:

  Character. Accumulation method, one of those of
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md):
  `"knn"` (default), `"kncn"`, `"nn_walk"`, `"random"`, `"gaussian"`,
  `"cone"` or `"collector"`.

- index:

  Character. Dissimilarity index: `"sorensen"` (default) or `"jaccard"`.

- distance:

  Character. Distance method: `"euclidean"` or `"haversine"`.

- parallel:

  Logical. Use parallel processing? Default `TRUE`.

- n_cores:

  Integer. Number of cores.

- progress:

  Logical. Show progress? Default
  [`interactive()`](https://rdrr.io/r/base/interactive.html), so on in
  an interactive session and off in scripts.

- seed:

  Integer. Random seed.

- map:

  Logical. If `TRUE`, run accumulation from every site as seed and store
  per-site beta values at `map_k` sites for spatial mapping. Enables
  [`as_sf()`](https://gillescolling.com/spacc/reference/as_sf.md) and
  `plot(type = "map")`. Default `FALSE`.

- map_k:

  Integer. With `map = TRUE`, the step whose beta values are mapped: the
  beta diversity between the first `map_k - 1` sites accumulated from
  each site and the `map_k`-th. Required with `map = TRUE`; at least 2.

- focal_points:

  Optional focal points for `method = "knn"`. See
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md).

- focal_domain:

  Optional polygonal focal domain. See
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md).

- pool:

  Optional vector with one value per site (habitat, degradation level,
  region) grouping sites into pools. The partition is then also computed
  between pooled assemblages along the same orders.

- order:

  Optional site order(s) that replace `method`, as in
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md), for
  example the `orders` of a `spacc` object. Default `NULL`.

## Value

An object of class `spacc_beta` containing:

- beta_total:

  Matrix of total beta diversity (n_seeds x n_sites-1)

- beta_turnover:

  Matrix of turnover component

- beta_nestedness:

  Matrix of nestedness component

- distance:

  Matrix of cumulative distances

- pooled:

  With `pool`: the same four matrices for the pooled assemblages
  (n_seeds x n_pools-1), plus `pool` and `n_pools`; else `NULL`

- orders:

  Matrix of 1-based site indices (n_seeds x n_sites): the order in which
  each seed visited the sites, as in
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md)

- n_seeds, n_sites, method, index:

  Parameters used

- distance_type:

  The `distance` argument used

## Details

At each step of spatial accumulation, beta diversity is calculated
between the accumulated species pool and the newly added site. This
reveals how species composition changes as you expand spatially.

**Interpretation:**

- High turnover: New sites contribute different species (replacement)

- High nestedness: New sites contribute subsets of existing species
  (loss)

The sum of turnover and nestedness equals total beta diversity.

The taxonomic partition is computed from three species counts: \\a\\
shared by the accumulated pool and the new site, \\b\\ found in the pool
only and \\c\\ in the site only. The functional and phylogenetic
variants keep the formulas and measure \\a\\, \\b\\ and \\c\\ in other
units.

Supplying `tree` computes phylogenetic beta diversity (Leprieur et al.
2012): \\a\\ is the branch length the two assemblages share, \\b\\ and
\\c\\ the branch length each holds alone. An assemblage holds every
branch between one of its species and the root of the tree, as in
[`betapart::phylo.beta.pair()`](https://rdrr.io/pkg/betapart/man/phylo.beta.pair.html).
The Sorensen total is one minus the PhyloSor similarity of Bryant et al.
(2008). Two assemblages with no branch in common score 1, and on a star
tree with equal branch lengths the partition equals the taxonomic one.

Supplying `traits` computes functional beta diversity (Villeger et al.
2013): \\a\\ is the volume of trait space the two assemblages share,
\\b\\ and \\c\\ the volume each fills alone. The volume of an assemblage
is the functional richness of
[`spaccFunc()`](https://gillescolling.com/spacc/reference/spaccFunc.md),
the box spanned by the ranges of its species on each trait, so the
shared volume is the product of the overlaps of the two ranges trait by
trait. With a single trait this is the convex-hull partition of
[`betapart::functional.beta.pair()`](https://rdrr.io/pkg/betapart/man/functional.beta.pair.html);
with several traits the box contains the convex hull. As for functional
richness, an assemblage has no volume until it holds more species than
there are traits and they differ on every trait; the partition is 0 at a
step where neither the pool nor the site has any.

The taxonomic, functional, and phylogenetic variants all return a
`spacc_beta` object whose `beta_type` field records which was computed.
`map = TRUE` is supported for the taxonomic variant only.

With `pool`, sites are aggregated into pooled assemblages (a species is
present in a pool if it occurs in any of its sites) and the partition is
repeated between pools: each site order becomes the order in which its
pools are first reached, and the distance between two pools is the mean
distance between their sites. Partitions at the two resolutions can
disagree, for example when degraded habitats are homogenised at the pool
level while individual sites still differ (Jones et al. 2025).
`summary(x, resolution = "pooled")` and `plot(x, resolution = "pooled")`
or `"both"` show the pooled partition.

## References

Baselga, A. (2010). Partitioning the turnover and nestedness components
of beta diversity. Global Ecology and Biogeography, 19, 134-143.

Bryant, J.A., Lamanna, C., Morlon, H., Kerkhoff, A.J., Enquist, B.J., et
al. (2008). Microbes on mountainsides: contrasting elevational patterns
of bacterial and plant diversity. Proceedings of the National Academy of
Sciences of the United States of America, 105, 11505-11511.

Jones, F.A.M., Hardenbol, A.A., Hekkala, A.-M., et al. (2025).
Partitioning beta diversity at two spatial resolutions reveals biotic
homogenisation with habitat degradation. Diversity and Distributions,
31, e70080. [doi:10.1111/ddi.70080](https://doi.org/10.1111/ddi.70080)

Leprieur, F., Albouy, C., De Bortoli, J., Cowman, P.F., Bellwood, D.R.,
et al. (2012). Quantifying phylogenetic beta diversity: distinguishing
between "true" turnover of lineages and phylogenetic diversity
gradients. PLoS ONE, 7, e42760.
[doi:10.1371/journal.pone.0042760](https://doi.org/10.1371/journal.pone.0042760)

Villeger, S., Grenouillet, G. & Brosse, S. (2013). Decomposing
functional beta-diversity reveals that low functional beta-diversity is
driven by low functional turnover in European fish assemblages. Global
Ecology and Biogeography, 22, 671-681.

## See also

[`betapart::beta.pair()`](https://rdrr.io/pkg/betapart/man/beta.pair.html)
for pairwise beta diversity

## Examples

``` r
# \donttest{
coords <- data.frame(x = runif(50), y = runif(50))
species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

beta <- spaccBeta(species, coords, n_seeds = 30)
plot(beta)

# Compare Sorensen vs Jaccard
beta_jac <- spaccBeta(species, coords, index = "jaccard")

# Functional beta diversity (pass a species-by-traits matrix)
traits <- matrix(rnorm(30 * 3), nrow = 30)
rownames(traits) <- colnames(species) <- paste0("sp", 1:30)
beta_func <- spaccBeta(species, coords, traits = traits)
# }
```
