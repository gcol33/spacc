# Partition diversity into alpha, beta and gamma components

Decompose regional (gamma) diversity into local (alpha) and turnover
(beta) components using multiplicative partitioning of Hill numbers.

## Usage

``` r
diversityPartition(x, q = c(0, 1, 2), weights = "equal", coords = NULL)
```

## Arguments

- x:

  A site-by-species matrix (abundance data).

- q:

  Numeric vector. Orders of diversity. Default `c(0, 1, 2)`.

- weights:

  Character or numeric. Site weights, used for alpha and for gamma:

  - `"equal"`: Equal weights (default)

  - `"proportional"`: Weights proportional to site abundance

  - Numeric vector of custom weights

- coords:

  Optional data.frame with columns `x` and `y` for spatial mapping. When
  provided, enables
  [`as_sf()`](https://gillescolling.com/spacc/reference/as_sf.md) and
  `plot(type = "map")`.

## Value

An object of class `spacc_partition` containing:

- alpha:

  Mean alpha diversity (effective number of species per site)

- beta:

  Beta diversity (effective number of communities)

- gamma:

  Gamma diversity (regional species pool)

- q:

  Orders of diversity

- n_sites:

  Number of sites

- n_species:

  Total species count

## Details

This function implements Jost (2007) multiplicative partitioning:

\$\$\gamma = \alpha \times \beta\$\$

Where:

- **Alpha**: Mean effective number of species per site

- **Beta**: Effective number of distinct communities (1 = all identical,
  n_sites = all completely different)

- **Gamma**: Total effective number of species in the region

Alpha and gamma use the same site weights \\w_j\\. Gamma is the Hill
number of the weighted mean relative abundances \\\sum_j w_j p\_{ij}\\.
Alpha is (Jost 2007, Eq. 11a, p. 2431) \$\${}^qD\_\alpha =
\left(\frac{\sum_j w_j^q \sum_i p\_{ij}^q}{\sum_j
w_j^q}\right)^{1/(1-q)},\$\$ and \\\exp(\sum_j w_j H_j)\\ with the
Shannon entropies \\H_j\\ at \\q = 1\\ (Eq. 11b); at \\q = 0\\ the
weights drop out and alpha is the mean site richness. With equal weights
every site counts the same whatever its number of individuals. With
`"proportional"` weights gamma is the Hill number of the pooled counts,
as returned by
[`gammaDiversity()`](https://gillescolling.com/spacc/reference/gammaDiversity.md).
With unequal weights alpha never exceeds gamma only at \\q = 0\\ and \\q
= 1\\; at other orders it can (Jost 2007, p. 2433).

Beta diversity is interpreted as the effective number of communities:

- Beta = 1: All sites have identical composition

- Beta = n_sites: Sites share no species

## References

Jost, L. (2007). Partitioning diversity into independent alpha and beta
components. Ecology, 88, 2427-2439.
[doi:10.1890/06-1736.1](https://doi.org/10.1890/06-1736.1)

Chao, A., Chiu, C.H. & Jost, L. (2014). Unifying species diversity,
phylogenetic diversity, functional diversity, and related similarity and
differentiation measures through Hill numbers. Annual Review of Ecology,
Evolution, and Systematics, 45, 297-324.

## See also

[`alphaDiversity()`](https://gillescolling.com/spacc/reference/alphaDiversity.md),
[`gammaDiversity()`](https://gillescolling.com/spacc/reference/gammaDiversity.md),
[`spaccBeta()`](https://gillescolling.com/spacc/reference/spaccBeta.md)
for spatial beta diversity accumulation

## Examples

``` r
# Simulated community data
species <- matrix(rpois(50 * 30, 2), nrow = 50)

# Partition diversity
part <- diversityPartition(species, q = c(0, 1, 2))
print(part)

# Beta near 1 = homogeneous region
# Beta near n_sites = heterogeneous region
```
