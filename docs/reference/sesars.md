# Fit the sampling-effort species-area relationship (SESARS)

Model the joint effect of sampling effort and area on species richness.
Corrects for unequal survey intensity across sites, common in atlas data
and citizen science datasets.

## Usage

``` r
sesars(object, effort, model = c("power", "additive"), ...)
```

## Arguments

- object:

  An ungrouped `spacc` object.

- effort:

  Numeric vector. Sampling effort per site (e.g., hours, visits,
  trap-nights), in the row order of the species matrix. Must have length
  equal to number of sites.

- model:

  Character. SESARS model:

  - `"power"` (default): S = c \* A^z \* E^w (multiplicative power law)

  - `"additive"`: S = c + z \* log(A) + w \* log(E)

- ...:

  Additional arguments passed to
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html).

## Value

An object of class `spacc_sesars` containing:

- model:

  Model type

- fit:

  Fitted model object

- coef:

  Model coefficients

- data:

  Data frame used for fitting, one row per seed and accumulation step:
  `seed`, `area` (number of sites accumulated), `richness` and `effort`
  (summed effort of those sites)

- r_squared:

  Coefficient of determination of the fit

## Details

Standard SARs assume complete sampling within each area unit. SESARS
incorporates sampling effort (E) alongside area (A), so that the area
exponent is estimated net of unequal survey intensity. The power model
is the log-log model \\\log S = \log c + z \log A + w \log E\\ of
Azovsky (2011, eq. 6); de la Sancha & Boyle (2019) compare it with the
semi-log form fitted by `model = "additive"`.

Every accumulation step of every seed is one observation: the richness
of the first k sites of that site order, their number as the area proxy,
and the summed effort of exactly those k sites. Orders that reach the
same number of sites through differently surveyed sites separate the
effort effect from the area effect. When effort varies little between
sites, cumulative effort is nearly proportional to the number of sites,
the two predictors are collinear and their exponents cannot be estimated
independently (Azovsky 2011);
`cor(log(fit$data$area), log(fit$data$effort))` shows how close a
dataset is to that case.

## References

Azovsky, A.I. (2011). Species-area and species-sampling effort
relationships: disentangling the effects. Ecography, 34, 18-30.
[doi:10.1111/j.1600-0587.2010.06288.x](https://doi.org/10.1111/j.1600-0587.2010.06288.x)

de la Sancha, N.U. & Boyle, S.A. (2019). Predictive sampling effort and
species-area relationship models for estimating richness in fragmented
landscapes. PLOS ONE, 14, e0226529.
[doi:10.1371/journal.pone.0226529](https://doi.org/10.1371/journal.pone.0226529)

## See also

[`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md),
[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md)

## Examples

``` r
# \donttest{
coords <- data.frame(x = runif(50), y = runif(50))
species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
sac <- spacc(species, coords)
effort <- rpois(50, 10) + 1
ses <- sesars(sac, effort, model = "power")
print(ses)
# }
```
