# Fit the species-fragmented area relationship (SFAR)

Separate the effect of habitat fragmentation from the effect of habitat
area on species richness. Extends the power-law SAR with the
metapopulation capacity of the fragmented landscape (Hanski et al.
2013).

## Usage

``` r
sfar(object, patches, dispersal, scaling = c(1.5, 1), ...)
```

## Arguments

- object:

  An ungrouped `spacc` object.

- patches:

  Factor or integer vector assigning each site to a habitat fragment
  (patch), in the row order of the species matrix. Must have length
  equal to the number of sites.

- dispersal:

  Positive number, required. Average dispersal distance of the species,
  \\1/\alpha\\ of the dispersal kernel, in the units of the coordinates
  (kilometres for `distance = "haversine"`). It has no default because
  it is a property of the taxon: Hanski et al. (2013, p. 12717) take 300
  m for forest birds from independent empirical data, and Hanski &
  Ovaskainen (2000, p. 758) take \\\alpha = 1\\ km\\^{-1}\\ for the
  Glanville fritillary from mark-release-recapture studies. The
  capacity, and with it `b`, changes with this value.

- scaling:

  Numeric vector of length 2. Exponents \\x\\ and \\y\\ that scale the
  effect of fragment area in the metapopulation capacity. The default
  `c(1.5, 1)` is the pair Hanski et al. (2013, pp. 12718-12719) use for
  birds and mammals; their simulations use `c(2, 1)`.

- ...:

  Additional arguments passed to
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html).

## Value

An object of class `spacc_sfar` containing:

- fit:

  Fitted model object

- coef:

  Coefficients: `log_c` (log intercept), `z` (area exponent), `b`
  (fragmentation coefficient)

- data:

  Data frame used for fitting, one row per seed and accumulation step
  with at least two fragments: `seed`, `area` (number of sites
  accumulated), `richness`, `n_fragments` (fragments those sites lie in)
  and `capacity` (their metapopulation capacity)

- n_patches:

  Number of habitat fragments

- dispersal, scaling:

  Kernel parameters used

- r_squared:

  Coefficient of determination of the fit

## Details

The SFAR multiplies the species number that the power-law SAR predicts
for contiguous habitat by the fraction of species expected to persist at
the given degree of fragmentation (Hanski et al. 2013, eqs. 1 and 2):
\$\$S = c A^z \exp(-b / \lambda), \qquad \log S = \log c + z \log A - b
\lambda^{-1}\$\$ where \\A\\ is the total habitat area and \\\lambda\\
the metapopulation capacity of the landscape. A positive `b` means that
fragmentation reduces richness beyond what the area alone predicts.

The metapopulation capacity is the leading eigenvalue of the matrix with
elements \\m\_{ii} = 0\\ and \\m\_{ij} = A_i^x A_j^y f(d\_{ij})\\, where
\\A_i\\ is the area of fragment \\i\\, \\d\_{ij}\\ the distance between
the centroids of fragments \\i\\ and \\j\\, and \\f(d) =
\max(\exp(-\alpha d), 0.01)\\ the dispersal kernel. It grows with the
pooled area and falls as the habitat is split into smaller and more
distant fragments.

Every accumulation step of every seed is one landscape: the first k
sites of that site order. Its area is k (sites as the area proxy), its
fragments are the patches those sites lie in, the area of a fragment is
the number of accumulated sites in it and its centroid their mean
position. A landscape of one fragment has \\\lambda = 0\\ under this
definition, since the matrix has no off-diagonal element; such steps are
left out of the fit.

## References

Hanski, I., Zurita, G.A., Bellocq, M.I. & Rybicki, J. (2013).
Species-fragmented area relationship. Proceedings of the National
Academy of Sciences, 110, 12715-12720.
[doi:10.1073/pnas.1311491110](https://doi.org/10.1073/pnas.1311491110)

Hanski, I. & Ovaskainen, O. (2000). The metapopulation capacity of a
fragmented landscape. Nature, 404, 755-758.
[doi:10.1038/35008063](https://doi.org/10.1038/35008063)

Rybicki, J. & Hanski, I. (2013). Species-area relationships and
extinctions caused by habitat loss and fragmentation. Ecology Letters,
16, 27-38. [doi:10.1111/ele.12065](https://doi.org/10.1111/ele.12065)

## See also

[`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md),
[`sesars()`](https://gillescolling.com/spacc/reference/sesars.md)

## Examples

``` r
# \donttest{
coords <- data.frame(x = runif(50), y = runif(50))
species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
sac <- spacc(species, coords)
patches <- kmeans(coords, centers = 5)$cluster
sfar_result <- sfar(sac, patches, dispersal = 0.1)
print(sfar_result)
# }
```
