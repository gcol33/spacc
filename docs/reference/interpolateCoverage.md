# Interpolate richness at target coverage levels

Estimate species richness at specified coverage levels by interpolation.

## Usage

``` r
interpolateCoverage(x, target = c(0.9, 0.95, 0.99))
```

## Arguments

- x:

  A `spacc_coverage` object.

- target:

  Numeric vector of target coverage levels (0 to 1). Default
  `c(0.90, 0.95, 0.99)`.

## Value

A data.frame with columns for each target coverage level, showing
interpolated richness for each seed.

## Details

Each seed's curve gives richness and coverage after 1, 2, ... sites. A
target between the coverages of two consecutive sites is read off by
linear interpolation in coverage. A target below the coverage of the
seed's first site is reached inside that site, so the value is the
coverage-based rarefaction of that site's individuals (Chao & Jost
2012): the expected richness of a random subsample of the size whose
expected coverage equals the target, as in
`iNEXT::estimateD(base = "coverage")`. A target above the seed's final
coverage gives `NA`;
[`extrapolateCoverage()`](https://gillescolling.com/spacc/reference/extrapolateCoverage.md)
goes beyond it.

## References

Chao, A. & Jost, L. (2012). Coverage-based rarefaction and
extrapolation: standardizing samples by completeness rather than size.
Ecology, 93, 2533-2547.
