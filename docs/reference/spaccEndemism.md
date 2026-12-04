# Accumulate endemic species along a site order

Compute the number of endemic species (species found only within the
accumulated area) as sites are added. Complements the standard SAC by
tracking species unique to each spatial extent.

## Usage

``` r
spaccEndemism(
  x,
  coords = NULL,
  n_seeds = 50L,
  method = c("knn", "kncn", "nn_walk", "random", "gaussian", "cone", "collector"),
  distance = c("euclidean", "haversine"),
  map = FALSE,
  parallel = TRUE,
  n_cores = NULL,
  progress = interactive(),
  seed = NULL,
  focal_points = NULL,
  focal_domain = NULL,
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

- n_seeds:

  Integer. Number of random starting points. Default 50.

- method:

  Character. Accumulation method, one of those of
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md):
  `"knn"` (default), `"kncn"`, `"nn_walk"`, `"random"`, `"gaussian"`,
  `"cone"` or `"collector"`.

- distance:

  Character. Distance method: `"euclidean"` or `"haversine"`.

- map:

  Logical. If `TRUE`, compute the endemism richness of each site (Kier
  et al. 2009; see Details) and store it in a `site_values` data.frame,
  enabling `plot(type = "map")` and
  [`as_sf()`](https://gillescolling.com/spacc/reference/as_sf.md).
  Default `FALSE`.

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

- focal_points:

  Optional focal points for `method = "knn"`. See
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md).

- focal_domain:

  Optional polygonal focal domain. See
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md).

- order:

  Optional site order(s) that replace `method`, as in
  [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md), for
  example the `orders` of a `spacc` object. Default `NULL`.

## Value

An object of class `spacc_endemism` containing:

- richness:

  Matrix of cumulative richness (n_seeds x n_sites)

- endemism:

  Matrix of endemic species count (n_seeds x n_sites)

- site_values:

  Per-site data.frame (if `map = TRUE`) with `site_id`, `x`, `y`,
  `endemism` (endemism richness in range equivalents) and
  `endemism_prop` (its share of the total over all sites)

- coords, n_seeds, n_sites, method:

  Parameters used

## Details

At each accumulation step k, an endemic species is one that is present
in the accumulated sites (1..k) but absent from all remaining unvisited
sites (k+1..n). This tracks how many species are unique to the area
sampled so far.

The endemism curve typically starts low (few endemics at small areas),
increases as the region grows, and eventually equals total richness when
all sites are included.

The per-site map (`map = TRUE`) uses the endemism richness of Kier et
al. (2009) with the site as mapping unit. Each species carries one range
equivalent, spread equally over the sites it occupies, and the endemism
richness of a site is the sum of the fractions it holds: \$\$ER_i =
\sum\_{s \in i} \frac{1}{t_s}\$\$ where \\t_s\\ is the number of sites
species \\s\\ occupies. A species found at one site only contributes 1
to that site; a species found at ten sites contributes 0.1 to each. The
values sum to the total number of species over all sites, so
`endemism_prop`, the endemism richness divided by total richness, is the
share of the region's species a site accounts for. The map does not
depend on the accumulation method.

## References

Kier, G., Kreft, H., Lee, T.M., et al. (2009). A global assessment of
endemism and species richness across island and mainland regions.
Proceedings of the National Academy of Sciences, 106, 9322-9327.

May, F., Gerstner, K., McGlinn, D.J., et al. (2018). mobsim: an R
package for the simulation and measurement of biodiversity across
spatial scales. Methods in Ecology and Evolution, 9, 1401-1408.

## See also

[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md),
[`spaccHill()`](https://gillescolling.com/spacc/reference/spaccHill.md)

## Examples

``` r
# \donttest{
coords <- data.frame(x = runif(50), y = runif(50))
species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)

end <- spaccEndemism(species, coords, n_seeds = 30)
plot(end)
# }
```
