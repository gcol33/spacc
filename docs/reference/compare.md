# Compare two accumulation curves

Test whether two species accumulation curves differ significantly.

## Usage

``` r
compare(
  x,
  y,
  method = c("permutation", "bootstrap", "auc"),
  normalize = FALSE,
  n_perm = 999L,
  seed = NULL,
  ...
)
```

## Arguments

- x:

  A `spacc` object.

- y:

  A `spacc` object.

- method:

  Character. Comparison method: `"permutation"` (default),
  `"bootstrap"`, or `"auc"` (area under curve difference, no test). See
  Details.

- normalize:

  Logical. If `TRUE`, each seed's curve is divided by its final value
  before computing AUC, so that curves are compared on a \[0, 1\] scale
  (proportion of total species). This compares the **shape** of
  accumulation rather than absolute species counts. Default `FALSE`.

- n_perm:

  Integer. Number of permutations/bootstrap replicates. Default 999.

- seed:

  Integer or `NULL`. Seed of the random number generator for the
  permutations or bootstrap replicates; `NULL` uses the current state.

- ...:

  Additional arguments passed to comparison methods.

## Value

An object of class `spacc_comp` containing:

- x_name, y_name:

  Names of compared objects

- auc_diff:

  Difference in area under curve

- p_value:

  Two-sided p-value of the permutation or bootstrap test; `NA` for
  `method = "auc"`

- auc_diff_ci:

  For `method = "bootstrap"`, the 95% percentile bootstrap interval of
  the area difference; `NULL` otherwise

- saturation_diff:

  Difference in saturation points

- method:

  Comparison method used

- normalized:

  Whether curves were normalized before comparison

## Details

The area under the mean curve is the mean over seeds of each seed's own
area, so both tests compare the mean per-seed area of the two objects.

`"permutation"` shuffles the seeds between the two objects and
recomputes the area difference `n_perm` times. It tests whether the two
sets of curves come from the same distribution.

`"bootstrap"` is the bootstrap test of equal means of Efron and
Tibshirani (1993, Algorithm 16.2, p. 224), which does not assume that
the two objects have the same variance between seeds. The per-seed areas
of each object are shifted to the mean of the combined areas, so that
the null hypothesis holds, and resampled with replacement within each
object `n_perm` times. The statistic is the area difference divided by
its standard error, `sqrt(var_x / n_x + var_y / n_y)` (their Eq. 16.5).
Efron and Tibshirani count the replicates at or above the observed
statistic, a one-sided test (Eq. 16.7); `compare()` counts them in
absolute value, so the test is two-sided like the permutation test. It
needs at least two seeds in each object.

Both p-values are two-sided and computed as `(1 + b) / (n_perm + 1)`,
where `b` counts the replicates whose statistic is at least as large in
absolute value as the observed one (Davison and Hinkley 1997, Eqs. 4.11
and 4.13, pp. 141 and 148; Phipson and Smyth 2010, Sections 4 and 5).
The smallest possible value is `1 / (n_perm + 1)`.

## References

Colwell, R.K., Mao, C.X. & Chang, J. (2004). Interpolating,
extrapolating, and comparing incidence-based species accumulation
curves. Ecology, 85, 2717-2727.

Gotelli, N.J. & Colwell, R.K. (2011). Estimating species richness. In:
Biological Diversity: Frontiers in Measurement and Assessment, pp.
39-54. Oxford University Press.

Efron, B. & Tibshirani, R.J. (1993). An Introduction to the Bootstrap.
Chapman & Hall, New York.

Davison, A.C. & Hinkley, D.V. (1997). Bootstrap Methods and their
Application. Cambridge University Press.

Phipson, B. & Smyth, G.K. (2010). Permutation p-values should never be
zero: calculating exact p-values when permutations are randomly drawn.
Statistical Applications in Genetics and Molecular Biology, 9, Article
39. [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

## Examples

``` r
# \donttest{
coords <- data.frame(x = runif(50), y = runif(50))
sp_a <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
sp_b <- matrix(rbinom(50 * 30, 1, 0.5), nrow = 50)

sac_a <- spacc(sp_a, coords, n_seeds = 10)
sac_b <- spacc(sp_b, coords, n_seeds = 10)
comp <- compare(sac_a, sac_b)
print(comp)
# }
```
