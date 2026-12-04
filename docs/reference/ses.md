# Compute standardized effect sizes (SES) against null models

Compute standardized effect sizes by comparing observed diversity
metrics against a null distribution from randomized communities.
Supports multiple null model algorithms and works with most spacc output
classes.

## Usage

``` r
ses(
  x,
  species,
  coords = NULL,
  metric = NULL,
  null_model = c("frequency", "richness", "both", "curveball", "torus", "spatial_swap",
    "shift_rotate"),
  n_perm = 999L,
  parallel = TRUE,
  n_cores = NULL,
  progress = interactive(),
  seed = NULL
)
```

## Arguments

- x:

  A spacc output object. Supported classes: `spacc`, `spacc_hill`,
  `spacc_phylo`, `spacc_func`, `spacc_beta`, `spacc_metrics`,
  `spacc_alpha`, `spacc_partition`.

- species:

  A site-by-species matrix (required). The species matrix used to
  produce `x`. Needed because spacc objects do not store the raw species
  matrix.

- coords:

  Optional data.frame with columns `x` and `y`. Required if the original
  analysis used coordinates. If `x` contains stored coordinates, they
  will be used automatically.

- metric:

  Character or `NULL`. For multi-metric objects (e.g., `spacc_hill` with
  multiple q), specify which metric to extract. If `NULL`, uses the
  first/default metric.

- null_model:

  Character. Null model algorithm:

  - `"frequency"`: Shuffle species columns independently (maintains
    column totals = species frequency)

  - `"richness"`: Shuffle species rows independently (maintains row
    totals = site richness)

  - `"both"`: Independent swap algorithm maintaining both row and column
    totals (Gotelli 2000)

  - `"curveball"`: Curveball algorithm for efficient swap (Strona et al.
    2014)

  - `"torus"`: Toroidal shift preserving spatial autocorrelation. Shifts
    all coordinates by a random offset and reassigns species to shifted
    sites. Requires `coords`.

  - `"spatial_swap"`: Independent swap restricted to spatially proximate
    site pairs. Preserves both marginals while respecting spatial
    structure. Requires `coords`.

  - `"shift_rotate"`: Keeps the community and moves the sampling design:
    the user-supplied focal points of a `method = "knn"` analysis are
    rotated by a random angle and shifted by a random offset (Ridder et
    al. 2024). Requires `coords`.

- n_perm:

  Integer. Number of permutations. Default 999.

- parallel:

  Logical. Use parallel processing for the underlying analysis? Default
  `TRUE`.

- n_cores:

  Integer. Number of cores. Default `NULL` (auto-detect).

- progress:

  Logical. Show progress? Default
  [`interactive()`](https://rdrr.io/r/base/interactive.html), so on in
  an interactive session and off in scripts.

- seed:

  Integer. Random seed for reproducibility.

## Value

An object of class `spacc_ses` containing:

- observed:

  Numeric vector of observed metric values

- null_mean:

  Mean of null distribution

- null_sd:

  Standard deviation of null distribution

- ses:

  Standardized effect size: (observed - null_mean) / null_sd

- p_value:

  Two-tailed p-value

- n_perm:

  Number of permutations

- null_model:

  Null model algorithm used

- metric:

  Metric name

- input_class:

  Class of input object

## Details

SES is computed as: \$\$SES = \frac{observed -
\bar{null}}{sd\_{null}}\$\$

The two-tailed permutation p-value doubles the smaller of the two
one-tailed p-values \\(b + 1)/(n\_{perm} + 1)\\, each counted with the
observed value included among the permutations (Phipson & Smyth 2010,
Sections 4 and 5): \$\$p = \min\left(1, \frac{2 \cdot (\min(b\_{\le},
b\_{\ge}) + 1)}{n\_{perm} + 1}\right)\$\$ where \\b\_{\le}\\ is the
number of null values at or below the observed value and \\b\_{\ge}\\
the number at or above it. A null value equal to the observed one counts
in both tails, so an observed value that every null value equals has \\p
= 1\\. The smallest attainable p-value is \\2 / (n\_{perm} + 1)\\.
Permutations on which the analysis fails are dropped, and \\n\_{perm}\\
is then the number of valid ones (`n_valid`).

Under the null hypothesis the observed value is equally likely to take
any of the \\n\_{perm} + 1\\ ranks, and this p-value is exactly the
probability of a rank at least as far into either tail, so a test at
level \\\alpha\\ rejects with probability at most \\\alpha\\.
[`vegan::oecosimu()`](https://vegandevs.github.io/vegan/reference/oecosimu.html)
computes \\(2 \min(b\_{\le}, b\_{\ge}) + 1)/(n\_{perm} + 1)\\, which is
smaller by \\1/(n\_{perm} + 1)\\: with 99 permutations its smallest
value is 0.01, which a null observation reaches with probability 0.02.

**Null model algorithms:**

- `"frequency"`: Tests whether species composition matters given
  observed species frequencies

- `"richness"`: Tests whether species identity matters given observed
  site richness

- `"both"`: Maintains both marginal totals; tests non-random species
  co-occurrence patterns

- `"curveball"`: Efficient alternative to `"both"` with proven uniform
  sampling properties

- `"shift_rotate"`: The permutation nulls destroy the spatial structure
  of the community, so a spatially structured curve differs from almost
  any of them. The shift-and-rotate null keeps that structure intact and
  asks instead whether the curve depends on where the fixed design sits
  within it: each replicate moves the focal points by a rigid motion
  (rotation about their centroid, shift within the extent of the sites),
  drops those that leave the convex hull of the sites, and recomputes
  the curve. It is defined only for a fixed design; randomly drawn focal
  points are already a sample over all positions.

For `method = "knn"` analyses the permutation nulls reuse the observed
focal points, so observed and null curves share one design.

## References

Gotelli, N.J. (2000). Null model analysis of species co-occurrence
patterns. Ecology, 81, 2606-2621.

Phipson, B. & Smyth, G.K. (2010). Permutation p-values should never be
zero: calculating exact p-values when permutations are randomly drawn.
Statistical Applications in Genetics and Molecular Biology, 9(1).
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

Strona, G., Nappo, D., Boccacci, F., Fattorini, S. & San-Miguel-Ayanz,
J. (2014). A fast and unbiased procedure to randomize ecological binary
matrices with fixed row and column totals. Nature Communications, 5,
4114.

Ridder, G., Hardy, O.J. & Ovaskainen, O. (2024). Generating spatially
realistic environmental null models with the shift-&-rotate approach
helps evaluate false positives in species distribution modelling.
Methods in Ecology and Evolution, 15, 2331-2342.
[doi:10.1111/2041-210X.14443](https://doi.org/10.1111/2041-210X.14443)

## See also

[`spaccHill()`](https://gillescolling.com/spacc/reference/spaccHill.md),
[`spaccBeta()`](https://gillescolling.com/spacc/reference/spaccBeta.md),
[`spaccMetrics()`](https://gillescolling.com/spacc/reference/spaccMetrics.md)

## Examples

``` r
# \donttest{
coords <- data.frame(x = runif(20), y = runif(20))
species <- matrix(rbinom(20 * 15, 1, 0.3), nrow = 20)

sac <- spacc(species, coords, n_seeds = 10)
result <- ses(sac, species, n_perm = 19)
print(result)
# }
```
