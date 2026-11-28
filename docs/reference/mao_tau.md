# Compute the exact (Mao Tau) expected accumulation curve

Compute the expected species accumulation curve using sample-based
rarefaction (Mao Tau estimator). This is analytically identical to the
expected curve from random permutations.

## Usage

``` r
mao_tau(x)
```

## Arguments

- x:

  A site-by-species matrix (presence/absence or abundance).

## Value

A data.frame with columns: sites, expected, sd, lower, upper

## Details

The expected richness of \\h\\ of the \\H\\ sites is \\\tau(h) = \sum_i
(1 - \alpha\_{ih})\\, where \\\alpha\_{ih}\\ is the probability that
none of the \\h\\ sites holds species \\i\\. The standard deviation is
the unconditional one of Colwell et al. (2004, Eq. 6), \$\$\sigma^2(h) =
\sum_i (1 - \alpha\_{ih})^2 - \frac{\tau(h)^2}{\tilde{S}},\$\$ with
\\\tilde{S}\\ the Chao2 estimate of total richness
([`chao2()`](https://gillescolling.com/spacc/reference/chao2.md)). It
treats the \\H\\ sites as a sample of a larger assemblage, so it does
not fall to 0 at \\h = H\\, and
`vegan::specaccum(method = "exact", conditioned = FALSE, gamma = "chao")`
gives the same values. `lower` and `upper` are \\\tau(h) \pm 1.96
\sigma(h)\\.

## References

Colwell, R.K., Mao, C.X. & Chang, J. (2004). Interpolating,
extrapolating, and comparing incidence-based species accumulation
curves. Ecology, 85, 2717-2727.
