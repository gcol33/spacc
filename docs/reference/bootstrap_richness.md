# Estimate richness with the bootstrap estimator

Bootstrap estimator of total species richness (Smith & van Belle 1984).
Uses species detection probabilities to estimate undetected species.

## Usage

``` r
bootstrap_richness(x)
```

## Arguments

- x:

  A site-by-species matrix (presence/absence or abundance).
  Automatically binarized.

## Value

An object of class `spacc_estimate`.

## Details

The bootstrap estimator is: \$\$S\_{boot} = S\_{obs} +
\sum\_{i=1}^{S\_{obs}} (1 - p_i)^n\$\$ where \\p_i\\ is the proportion
of sites where species \\i\\ occurs. It is the expectation, over
resamples of the \\n\\ sites with replacement, of the species a resample
misses, so no resampling is needed.

The variance is the closed form of Smith & van Belle (1984),
\$\$var(S\_{boot}) = \sum_i (1 - p_i)^n \left(1 - (1 - p_i)^n\right) +
\sum\_{i \ne j} \left(q\_{ij}^n - (1 - p_i)^n (1 - p_j)^n\right),\$\$
with \\q\_{ij}\\ the proportion of sites where neither species \\i\\ nor
\\j\\ occurs. The interval is the estimate plus or minus 1.96 standard
errors, with the lower bound no smaller than the observed richness.

## References

Smith, E.P. & van Belle, G. (1984). Nonparametric estimation of species
richness. Biometrics, 40, 119-129.

## See also

[`jackknife()`](https://gillescolling.com/spacc/reference/jackknife.md),
[`chao2()`](https://gillescolling.com/spacc/reference/chao2.md)

## Examples

``` r
species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
bootstrap_richness(species)
```
