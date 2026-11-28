# Estimating total richness

Observed richness is a floor. A survey records the species it happens to
detect, and those with few individuals or few occurrences are the most
likely to be missed; the deficit shrinks as effort grows but does not
reach zero in a finite sample. This article runs spacc’s non-parametric
richness estimators on a simulated community of known richness, checks
them against the truth as effort grows, covers their tuning parameters
and their agreement with iNEXT, and ends on a completeness profile
across Hill orders; the formulas follow the example. Installation is
covered in [Get started](https://gillescolling.com/spacc/spacc.md); the
figures need ggplot2 and the cross-check needs iNEXT.

The estimators assume no shape for the abundance distribution. Instead
of fitting a log-series or log-normal and reading off its tail, they use
one structural fact: the species seen once or twice carry almost all the
information about the species seen zero times. A community in which many
species are singletons is still discovering new species with every added
sample, so its true richness lies well above the recorded count. A
community with no singletons has in effect been sampled to saturation.

1.  **Estimate from abundances** with
    [`chao1()`](https://gillescolling.com/spacc/reference/chao1.md),
    [`ace()`](https://gillescolling.com/spacc/reference/ace.md) and
    [`iChao1()`](https://gillescolling.com/spacc/reference/iChao1.md).

2.  **Estimate from incidences** with
    [`chao2()`](https://gillescolling.com/spacc/reference/chao2.md),
    [`jackknife()`](https://gillescolling.com/spacc/reference/jackknife.md),
    [`bootstrap_richness()`](https://gillescolling.com/spacc/reference/bootstrap_richness.md)
    and
    [`iChao2()`](https://gillescolling.com/spacc/reference/iChao2.md).

3.  **Fit the accumulation rate curve** with
    [`arc()`](https://gillescolling.com/spacc/reference/arc.md).

4.  **Profile completeness** across Hill orders with
    [`completenessProfile()`](https://gillescolling.com/spacc/reference/completenessProfile.md).

## Example

``` r

library(spacc)
```

### Simulating a community of known richness

The simulated community has 120 species with log-normal relative
abundances, so a few species dominate and a long tail is rare. Each of
80 sampling units draws 25 individuals at random. Several true species
stay undetected and many are detected only once or twice, so the
observed richness sits below 120 and the gap is what the estimators must
recover.

``` r

set.seed(1)
S_true <- 120
rel <- exp(rnorm(S_true, mean = 0, sd = 1.5))
rel <- rel / sum(rel)

n_sites <- 80
species <- t(sapply(seq_len(n_sites),
                    function(i) rmultinom(1, size = 25, prob = rel)))
species <- species[, colSums(species) > 0, drop = FALSE]
colnames(species) <- paste0("sp", seq_len(ncol(species)))
```

The estimators work from the rare-frequency counts: \\f_k\\ is the
number of species represented by exactly \\k\\ individuals in the pooled
sample, so \\f_1\\ counts singletons and \\f_2\\ doubletons.

``` r

ab <- colSums(species)
data.frame(S_true = S_true, S_obs = ncol(species),
           f1 = sum(ab == 1), f2 = sum(ab == 2),
           f3 = sum(ab == 3), f4 = sum(ab == 4))
#>   S_true S_obs f1 f2 f3 f4
#> 1    120   113 11 15 11  8
```

Singletons and doubletons feed the Chao bounds, and the non-zero
tripletons and quadrupletons give the improved estimators something to
correct.

### Abundance-based estimators

Abundance-based estimators pool each species’ individuals across the
survey. [chao1()](https://gillescolling.com/spacc/reference/chao1.md) is
a lower bound built from \\f_1\\ and \\f_2\\.
[ace()](https://gillescolling.com/spacc/reference/ace.md) splits species
into a rare and an abundant group, estimates the coverage of the rare
group from its singletons and divides the rare count by that coverage.
Each call prints the observed count, the estimate, its standard error
and a 95% interval.

``` r

chao1(species)
#> Richness Estimator: chao1
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       117.0
#> Standard error:           3.3
#> 95% CI:                   [114.0, 129.5]
spacc::ace(species)
#> Richness Estimator: ace
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       119.1
#> Standard error:           3.6
#> 95% CI:                   [115.1, 131.0]
```

The call names its package because ape, which phylogenetic analyses
often attach, also exports a function
[`ace()`](https://gillescolling.com/spacc/reference/ace.md).

### Incidence-based estimators

Incidence-based estimators binarise the matrix first and use the number
of sampling units each species occupies: \\Q_k\\ is the number of
species detected in exactly \\k\\ units, so \\Q_1\\ counts uniques and
\\Q_2\\ duplicates.
[chao2()](https://gillescolling.com/spacc/reference/chao2.md) is the
incidence analogue of Chao1.
[jackknife()](https://gillescolling.com/spacc/reference/jackknife.md)
asks how the observed count would change if units were deleted one at a
time; the first order uses \\Q_1\\ only and the second adds a \\Q_2\\
term.
[bootstrap_richness()](https://gillescolling.com/spacc/reference/bootstrap_richness.md)
sums each species’ probability of being missed in every unit.

``` r

chao2(species)
#> Richness Estimator: chao2
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       117.0
#> Standard error:           3.3
#> 95% CI:                   [114.0, 129.4]
jackknife(species, order = 1)
#> Richness Estimator: jackknife1
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       123.9
#> Standard error:           4.6
#> 95% CI:                   [114.8, 133.0]
jackknife(species, order = 2)
#> Richness Estimator: jackknife2
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       120.1
#> Standard error:           8.0
#> 95% CI:                   [113.0, 135.8]
```

``` r

bootstrap_richness(species)
#> Richness Estimator: bootstrap
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       119.7
#> Standard error:           2.5
#> 95% CI:                   [114.9, 124.5]
```

Every estimator returns a `spacc_estimate` object.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) turns
each into one row, which gives a comparison table with the distance to
the true richness.

``` r

estimators <- list(
  chao1(species), chao2(species), spacc::ace(species),
  jackknife(species, order = 1), jackknife(species, order = 2),
  bootstrap_richness(species)
)
tab <- do.call(rbind, lapply(estimators, as.data.frame))
tab$gap_to_truth <- S_true - tab$estimate
tab
#>    estimator S_obs estimate       se    lower    upper gap_to_truth
#> 1      chao1   113 117.0333 3.321657 113.9844 129.5254    2.9666667
#> 2      chao2   113 116.9829 3.287717 113.9696 129.3604    3.0170833
#> 3        ace   113 119.1117 3.646381 115.0722 131.0253    0.8882910
#> 4 jackknife1   113 123.8625 4.646420 114.7555 132.9695   -3.8625000
#> 5 jackknife2   113 120.1476 7.963276 113.0000 135.7556   -0.1476266
#> 6  bootstrap   113 119.7154 2.456076 114.9015 124.5293    0.2846335
```

Every estimate lies above the 113 observed species. Chao1 and Chao2 sit
lowest, about three species short of the truth, and the first-order
jackknife highest, about four above it. The standard errors run from 2.5
for the bootstrap estimator to 8.0 for the second-order jackknife, and
all six intervals contain the true 120.

### Improved Chao estimators

Chao1 and Chao2 use information only up to doubletons, which makes them
conservative when tripletons and quadrupletons still carry signal.
[iChao1()](https://gillescolling.com/spacc/reference/iChao1.md) and
[iChao2()](https://gillescolling.com/spacc/reference/iChao2.md) (Chiu et
al. 2014) add a correction from \\f_3\\ and \\f_4\\ (respectively
\\Q_3\\ and \\Q_4\\) that raises the estimate when the rare tail is
heavy. The correction vanishes when \\f_4 = 0\\ (respectively \\Q_4 =
0\\), and the improved estimator then returns its Chao parent exactly.

``` r

r_ichao1 <- iChao1(species)
r_ichao2 <- iChao2(species)
ich <- rbind(
  as.data.frame(chao1(species)), as.data.frame(r_ichao1),
  as.data.frame(chao2(species)), as.data.frame(r_ichao2)
)
ich$gap_to_truth <- S_true - ich$estimate
ich
#>   estimator S_obs estimate       se    lower    upper gap_to_truth
#> 1     chao1   113 117.0333 3.321657 113.9844 129.5254     2.966667
#> 2    iChao1   113 117.2697 4.819028 113.7226 138.2293     2.730339
#> 3     chao2   113 116.9829 3.287717 113.9696 129.3604     3.017083
#> 4    iChao2   113 116.9829 3.287717 113.9696 129.3604     3.017083
```

The improved estimates are always at least as large as the standard
ones. Here iChao1 exceeds Chao1 by about 0.2 species and iChao2 equals
Chao2, because its correction term is zero on these incidence counts. A
small or zero gap fits a sample close to saturation; a large gap between
iChao and Chao would flag a heavy rare tail and a sample far from
complete.

### Accumulation rate curve

[arc()](https://gillescolling.com/spacc/reference/arc.md) is the
accumulation rate curve estimator of Shestopaloff (2025). It uses more
of the frequency counts than the Chao family: it computes the rate at
which new species appear as the observations are drawn in random order,
fits three decay curves (log-normal, log-logistic and Weibull) to the
tail of that rate, and counts the undetected species as the integral of
each curve beyond the observed sample. A weighted combination of the
three gives the estimate ([Accumulation rate curve
(ARC)](#accumulation-rate-curve-arc) has the details). `n_boot = 0`
skips the interval.

``` r

r_arc <- arc(species, n_boot = 0)
r_arc
#> Richness Estimator: ARC
#> -------------------------------- 
#> Observed species (S_obs): 113
#> Estimated richness:       122.3
#> Standard error:           NA
#> 95% CI:                   [NA, NA]
r_arc$details$undetected
#>   lognormal loglogistic     weibull 
#>    9.501777   21.039103    5.819697
r_arc$details$weights
#>   lognormal loglogistic     weibull 
#> 0.929488214 0.006864283 0.040640018
```

The Weibull decays fastest and gives the fewest undetected species, the
log-logistic decays slowest and gives the most. The interval comes from
a parametric bootstrap of the frequency counts, which refits the curves
`n_boot` times (default 2000).

``` r

set.seed(2)
arc(species, n_boot = 200)
```

With this seed the interval is \[116.2, 142.3\] around 122.3.
`data = "incidence"` runs the same estimator on the number of sites each
species occupies.

On 200 samples per scenario of the simulation below, with the default
`n_boot = 2000`, the 95% interval contained the true richness in 96.0%,
94.5%, 93.0%, 93.5%, 89.0% and 89.5% of samples, from the sparsest
scenario to the densest (standard errors 1.4 to 2.2 points). In the two
densest scenarios the misses are mostly intervals lying entirely above
the truth, from the upward bias of the point estimate there;
Shestopaloff (2025) reports the same drop in coverage for non-sparse
data.

On 40 samples of 1000 species with Poisson counts and Gamma-mixture
rates (the scenarios of Shestopaloff 2025, from sparse to dense), the
relative bias and RMSE are:

| Gamma mixture     | \\S\_{obs}\\ | ARC bias | ARC RMSE | iChao1 bias | iChao1 RMSE |
|-------------------|--------------|----------|----------|-------------|-------------|
| 1.0 / 0 / 0 / 0   | 333          | +0.9%    | 0.164    | -24.6%      | 0.258       |
| 0.6 / 0.4 / 0 / 0 | 401          | +3.9%    | 0.078    | -24.8%      | 0.253       |
| 0.2 / 0.8 / 0 / 0 | 466          | +3.6%    | 0.101    | -20.7%      | 0.219       |
| 0 / 1 / 0 / 0     | 501          | -1.1%    | 0.099    | -21.2%      | 0.203       |
| 0 / 0.4 / 0.6 / 0 | 649          | +3.6%    | 0.059    | -10.9%      | 0.115       |
| 0 / 0 / 0.6 / 0.4 | 802          | +2.9%    | 0.042    | -3.4%       | 0.045       |

The mixture weights are those of Gamma(1, 2), Gamma(1, 1), Gamma(2, 1)
and Gamma(3, 1). ARC has the lower RMSE in every row, by a wide margin
in sparse samples. The weights matter in the middle rows: the penalty in
the weight loss gives it one local minimum that uses the log-logistic
and one that uses the Weibull.
[`arc()`](https://gillescolling.com/spacc/reference/arc.md) takes the
one reached by gradient flow from zero weights, as the author’s
reference code does, which is the log-logistic one there. The global
minimum is the Weibull one, and with it the bias in the four middle rows
would be -9.4%, -12.7%, -17.0% and +2.9%, at RMSE 0.130, 0.166, 0.169
and 0.061.

### Sites drawn from a finite set of units

Chao2 treats the sites as draws with replacement from an unlimited set
of units. An atlas grid or a plot network is finite, and a survey often
covers a large fraction \\w = t / T\\ of its \\T\\ units. Once \\w\\ is
large, species not yet seen can only sit in the few remaining units, and
at \\w = 1\\ the survey is a census. `chao2(n_units = T)` switches to
the moment-based estimator MoRE for sampling without replacement (Chiu
2023, *Methods in Ecology and Evolution*). The example is a 20 by 20
grid of 300 rare species, with occupancies drawn between 0.001 and 0.03,
of which a survey visits 320 cells.

``` r

set.seed(1)
grid <- sapply(runif(300, 0.001, 0.03),
               function(p) rbinom(400, 1, p) * (1L + rpois(400, 1)))
grid <- grid[, colSums(grid) > 0]
surveyed <- sample(400, 320)
survey <- grid[surveyed, ]

c(true = ncol(grid), observed = sum(colSums(survey) > 0),
  chao2 = chao2(survey)$estimate,
  MoRE = chao2(survey, n_units = 400)$estimate)
#>     true observed    chao2     MoRE 
#> 283.0000 275.0000 289.2842 280.5959
```

Chao2 places the total above the true 283 species, MoRE below it and
closer. The same estimate of the undetected species enters the
finite-population coverage of `spaccCoverage(n_units = )`
([Standardising by sample
coverage](https://gillescolling.com/spacc/articles/coverage.html#sites-drawn-from-a-finite-set-of-units)),
and `extrapolate(n_units = )` prints MoRE next to the fitted asymptote
([Extrapolating curves and predicting
richness](https://gillescolling.com/spacc/articles/extrapolation.md)).

### Estimates as effort grows

A useful estimator climbs towards the truth as effort grows while its
standard error shrinks. The check subsamples rows of the matrix at eight
effort levels, recomputes Chao1, and averages 30 replicate subsamples
per level.

``` r

set.seed(4)
effort <- c(10, 20, 30, 40, 50, 60, 70, 80)
conv <- do.call(rbind, lapply(effort, function(k) {
  reps <- t(vapply(1:30, function(r) {
    e <- chao1(species[sample(nrow(species), k), , drop = FALSE])
    c(e$S_obs, e$estimate, e$se)
  }, numeric(3)))
  data.frame(sites = k, S_obs = mean(reps[, 1]),
             estimate = mean(reps[, 2]), se = mean(reps[, 3]))
}))
round(conv, 1)
#>   sites S_obs estimate   se
#> 1    10  69.0     97.4 14.5
#> 2    20  86.0    109.7 12.5
#> 3    30  96.1    118.8 12.3
#> 4    40 102.4    121.0 10.4
#> 5    50 105.8    120.7  8.8
#> 6    60 108.9    117.4  5.6
#> 7    70 111.3    117.3  4.3
#> 8    80 113.0    117.0  3.3
```

``` r

library(ggplot2)
ggplot(conv, aes(sites)) +
  geom_ribbon(aes(ymin = estimate - se, ymax = estimate + se),
              fill = "#4CAF50", alpha = 0.2) +
  geom_line(aes(y = estimate, linetype = "Chao1"), colour = "#4CAF50",
            linewidth = 1) +
  geom_line(aes(y = S_obs, linetype = "Observed"), colour = "#78909C",
            linewidth = 1) +
  geom_hline(yintercept = S_true, linetype = "dashed") +
  labs(x = "Sampling units", y = "Richness", linetype = NULL) +
  theme_minimal(base_size = 17)
```

![Chao1 estimate with a one-standard-error band and observed richness
against number of sampling units, with a dashed line at the true 120
species; the observed count stays below the line, the estimate
approaches
it.](richness-estimators_files/figure-html/convergence-plot-1.svg)

The dashed line marks the true 120 and the band is the Chao1 estimate
plus or minus one standard error. The observed count rises steeply and
never reaches the truth. The Chao1 estimate is close to 120 from 30
units on and ends at 117 with all 80 units, and its standard error falls
at every step, from 14.5 to 3.3. The gap between the observed count and
the dashed line is the deficit the estimator exists to close, and from
about 30 units on the estimate closes most of it.

### Tuning the estimators

Chao1, Chao2, iChao1, iChao2 and the bootstrap estimator have no free
parameters; they are determined by the frequency counts. Two estimators
have one.

The ACE threshold \\\tau\\ (`threshold`, default 10, following Chao &
Lee 1992) sets the abundance boundary between the rare and the abundant
group. Only the rare group enters the coverage and heterogeneity
correction, so \\\tau\\ decides how much of the distribution ACE treats
as informative about unseen species. Raising it pulls moderately common
species into the rare group, which can stabilise the estimate when the
rare group is otherwise tiny but dilutes the singleton signal. Lowering
it sharpens the focus on the rarest species but can leave too few rare
individuals for a stable coverage estimate.

``` r

do.call(rbind, lapply(c(5, 10, 15, 20), function(th) {
  e <- spacc::ace(species, threshold = th)
  data.frame(threshold = th, estimate = round(e$estimate, 1),
             se = round(e$se, 1))
}))
#>   threshold estimate  se
#> 1         5    117.7 2.8
#> 2        10    119.1 3.6
#> 3        15    120.0 3.9
#> 4        20    120.7 4.1
```

The jackknife `order` (default 1) chooses between bias corrections. The
first order uses \\Q_1\\ alone and tends to under-correct in
heterogeneous communities; the second adds a \\Q_2\\ term and corrects
more strongly, at the price of a higher variance. A common rule moves to
`order = 2` when the first-order estimate still sits far below an
estimator that uses more of the counts, such as Chao2 or iChao2.

### Agreement with iNEXT

[iNEXT](https://sites.google.com/view/chao-lab-website/software/inext)
is the standard reference implementation for asymptotic richness. Its
`ChaoRichness()` computes the same Chao1 bound on pooled abundance data,
which gives a cross-check on identical input.

``` r

cr <- iNEXT::ChaoRichness(as.numeric(colSums(species)),
                          datatype = "abundance")
sp_c1 <- chao1(species)
data.frame(
  source = c("spacc::chao1", "iNEXT::ChaoRichness", "truth"),
  estimate = round(c(sp_c1$estimate, cr[["Estimator"]], S_true), 2),
  se = round(c(sp_c1$se, cr[["Est_s.e."]], NA), 2)
)
#>                source estimate   se
#> 1        spacc::chao1   117.03 3.32
#> 2 iNEXT::ChaoRichness   117.03 3.32
#> 3               truth   120.00   NA
```

The point estimates and the standard errors agree to the displayed
precision, as expected for the same estimator and the same variance
(Chao 1987) on the same counts, and both estimates lie below the true
120, as a lower bound on an incomplete sample should.

### Profiling completeness across Hill orders

Richness is the Hill order \\q = 0\\, where every species counts equally
and the rare tail dominates.
[completenessProfile()](https://gillescolling.com/spacc/reference/completenessProfile.md)
reports the ratio of observed to estimated diversity at each order,

\\ C_q = \frac{D_q^{obs}}{D_q^{est}}, \\

where \\D_q^{obs}\\ is the observed Hill number of order \\q\\ and
\\D_q^{est}\\ its estimated asymptote. A completeness near one means the
sample captures most of the diversity at that order.

``` r

cp <- completenessProfile(species)
cp
#> Sample Completeness Profile: 80 sites, 113 species
#> ---------------------------------------- 
#>    q observed estimated completeness
#>  0.0   113.00    117.03        0.966
#>  0.2    95.34     98.84        0.965
#>  0.4    80.51     83.47        0.965
#>  0.6    68.27     70.49        0.969
#>  0.8    58.28     59.53        0.979
#>  1.0    50.20     50.28        0.998
#>  1.2    43.68     44.84        0.974
#>  1.4    38.43     39.99        0.961
#>  1.6    34.20     35.67        0.959
#>  1.8    30.77     31.82        0.967
#>  2.0    27.99     28.38        0.986
```

``` r

plot(cp)
```

![Sample completeness against Hill order q from 0 to 2, between 0.96 and
1 at every order, highest at q =
1.](richness-estimators_files/figure-html/completeness-plot-1.svg)

Completeness stays between 0.96 and 1 at every order, so this sample
captures most of the diversity whichever weighting is used. Its highest
value is at \\q = 1\\, and it does not rise steadily with \\q\\. A
profile that is low only at small \\q\\ would place the incompleteness
among the rare species, where undetected species weigh most and the \\q
= 0\\ estimators above have work to do; a flat profile near one means
the survey is essentially complete.

## Estimator formulas

The formulas below are those spacc evaluates. \\S\_{obs}\\ is the
observed richness, \\f_k\\ and \\Q_k\\ the abundance and incidence
frequency counts defined above, and \\m\\ the number of sampling units.
All estimators return the point estimate, a standard error, a 95%
interval, the observed richness and the frequency counts used. The
Chao-family intervals are log-transformed so that the lower bound never
drops below \\S\_{obs}\\, as fits a quantity that can only be
underestimated.

### Chao1

With at least one doubleton, Chao1 (Chao 1984) is

\\ S\_{Chao1} = S\_{obs} + \frac{f_1^2}{2 f_2}, \qquad f_2 \> 0 . \\

When \\f_2 = 0\\ the ratio is undefined and spacc switches to the
bias-corrected form:

\\ S\_{Chao1} = S\_{obs} + \frac{f_1 (f_1 - 1)}{2}, \qquad f_2 = 0 . \\

The variance follows Chao (1987). With \\f_2 \> 0\\,

\\ \widehat{\mathrm{var}} = f_2 \left\[
\frac{1}{2}\left(\frac{f_1}{f_2}\right)^2 +
\left(\frac{f_1}{f_2}\right)^3 +
\frac{1}{4}\left(\frac{f_1}{f_2}\right)^4 \right\] , \\

and the standard error is its square root. The interval is
log-transformed about \\T = S\_{Chao1} - S\_{obs}\\.

### Chao2

Chao2 replaces individual frequencies with occurrence frequencies and
carries a finite-sample factor \\(m-1)/m\\:

\\ S\_{Chao2} = S\_{obs} + \frac{m-1}{m}\\\frac{Q_1^2}{2 Q_2}, \qquad
Q_2 \> 0 . \\

When \\Q_2 = 0\\ the bias-corrected structure of Chao1 applies, scaled
by the same factor:

\\ S\_{Chao2} = S\_{obs} + \frac{m-1}{m}\\\frac{Q_1 (Q_1 - 1)}{2},
\qquad Q_2 = 0 . \\

The factor \\(m-1)/m\\ tends to one as the number of units grows, so the
correction matters most when \\m\\ is small.

### ACE

ACE (Chao & Lee 1992) puts the species with pooled abundance at most
\\\tau\\ in a rare group and the rest in an abundant group. Let
\\S\_{rare}\\ and \\S\_{abund}\\ be the numbers of species in each group
and \\n\_{rare}\\ the total individuals in the rare group. The sample
coverage of the rare group is

\\ C\_{ACE} = 1 - \frac{f_1}{n\_{rare}} , \\

and the squared coefficient of variation of the rare abundances is

\\ \gamma^2 = \max\left( \frac{S\_{rare}}{C\_{ACE}}
\frac{\sum\_{i=1}^{\tau} i(i-1)\\ f_i}{n\_{rare}(n\_{rare} - 1)} - 1,\\
0 \right) . \\

The estimate combines the abundant count, the coverage-inflated rare
count and a heterogeneity term:

\\ S\_{ACE} = S\_{abund} + \frac{S\_{rare}}{C\_{ACE}} +
\frac{f_1}{C\_{ACE}}\\ \gamma^2 . \\

With no species in the rare group, ACE returns \\S\_{obs}\\. When the
rare group is all singletons, \\C\_{ACE} \le 0\\ and spacc falls back to
the bias-corrected Chao1 form. The standard error is the delta-method
one of Chao & Lee (1992): \\S\_{ACE}\\ is a function of the counts
\\f_1, \dots, f\_\tau\\ and of \\S\_{abund}\\, which are treated as
multinomial over the estimated richness.

### Jackknife

The first-order jackknife (Burnham & Overton 1978) adds one \\Q_1\\
term:

\\ S\_{jack1} = S\_{obs} + Q_1 \frac{m-1}{m} . \\

The second-order jackknife adds a \\Q_2\\ term and raises the \\Q_1\\
weight:

\\ S\_{jack2} = S\_{obs} + \frac{Q_1 (2m - 3)}{m} - \frac{Q_2 (m -
2)^2}{m(m - 1)} . \\

They are first- and second-order approximations to the bias of
\\S\_{obs}\\; the second order corrects for curvature the first misses.
Both are linear in the counts, \\S\_{jack} = \sum_i a_i Q_i\\ with \\a_i
= 1\\ for every count but \\Q_1\\ and \\Q_2\\, and the variance is
\\\sum_i a_i^2 Q_i - S\_{jack}\\ (Burnham & Overton 1978). The intervals
are symmetric Gaussian bands truncated at \\S\_{obs}\\ from below.

### Bootstrap

The bootstrap estimator (Smith & van Belle 1984) adds each species’
probability of being absent from all \\m\\ units. With \\p_i\\ the
proportion of units occupied by species \\i\\,

\\ S\_{boot} = S\_{obs} + \sum\_{i=1}^{S\_{obs}} (1 - p_i)^{m} . \\

A species present in half the units contributes almost nothing, one
present in a single unit contributes most of its weight, so the
correction comes from the rare end of the occurrence distribution. The
estimate is the expected number of species that a resample of the \\m\\
units with replacement would miss, in closed form, and so is its
variance (Smith & van Belle 1984):

\\ \widehat{\mathrm{var}} = \sum_i (1 - p_i)^m \left\[ 1 - (1 - p_i)^m
\right\] + \sum\_{i \ne j} \left\[ q\_{ij}^m - (1 - p_i)^m (1 - p_j)^m
\right\] , \\

with \\q\_{ij}\\ the proportion of units in which neither species \\i\\
nor species \\j\\ occurs. The interval is the estimate plus or minus
1.96 standard errors, truncated at \\S\_{obs}\\ from below.

### iChao1 and iChao2

The improved estimators (Chiu et al. 2014) add a correction from the
next two frequency counts. For iChao1, with \\f_3 \> 0\\ and \\f_4 \>
0\\,

\\ S\_{iChao1} = S\_{Chao1} + \frac{f_3}{4 f_4} \max\\\left( f_1 -
\frac{f_2 f_3}{2 f_4},\\ 0 \right) . \\

For iChao2 the incidence counts take over:

\\ S\_{iChao2} = S\_{Chao2} + \frac{m-3}{4m}\\\frac{Q_3}{Q_4}
\max\\\left( Q_1 - \frac{m-3}{2(m-1)}\\\frac{Q_2 Q_3}{Q_4},\\ 0 \right)
. \\

When \\f_4 = 0\\ (respectively \\Q_4 = 0\\) the correction is dropped
and the estimator returns its Chao parent, standard error included. With
a positive correction the standard error is the delta-method one over
the four frequency counts. The \\\max(\cdot, 0)\\ keeps the correction
non-negative, so the improved estimates are always at least as large as
the standard ones, and the gap between the two measures how far from
saturation a sample sits.

### Accumulation rate curve (ARC)

Drawing the \\N\\ observations of the species seen at most \\K\\ times
(`K`, default 20) in random order, the expected number of these species
seen after \\n\\ draws is

\\ S(n) = \sum\_{k=1}^{K} f_k \left\[ 1 - \left(1 -
\frac{n}{N}\right)^{k} \right\] , \\

and its increments \\s_n = S(n) - S(n-1)\\ are the rate at which new
species appear. Log-normal, log-logistic and Weibull decay curves are
fitted to the tail of \\s_n\\; the integral of each beyond \\N\\ is its
count of undetected species. The estimate combines them with weights
fitted by the misfit to \\s_n\\ plus a penalty on using the log-logistic
and the Weibull together, each weight bounded by caps built from the
three estimates and \\S\_{obs}\\, and averages over fits to the last 100
down to 70 percent of the curve (Shestopaloff 2025).

## Practical guidance

Use an abundance-based estimator (Chao1, ACE, iChao1) when individual
counts are trustworthy and pooling them is meaningful. Use an
incidence-based estimator (Chao2, jackknife, bootstrap, iChao2) when
only presence or absence per unit is reliable, which covers most plot,
transect and trap surveys. Use iChao1 or iChao2 whenever \\f_3, f_4 \>
0\\ (respectively \\Q_3, Q_4 \> 0\\): the rare tail still carries signal
and the standard Chao bound will be conservative. When \\f_4 = 0\\,
iChao1 returns Chao1 and switching gains nothing.

- With \\f_2 = 0\\ the standard Chao1 ratio is undefined and spacc uses
  the bias-corrected form. Treat an estimate from such a sample as a
  soft lower bound, since a single observed doubleton can move it
  considerably.

- Use at least 20 sampling units before trusting an incidence estimator.
  The \\(m-1)/m\\ factor in Chao2 and the bias terms of the jackknives
  are unstable when \\m\\ is in single digits, and the estimate in
  [Estimates as effort grows](#estimates-as-effort-grows) still drifts
  below 30 units.

- When the iChao-minus-Chao gap exceeds about 10% of \\S\_{obs}\\, the
  sample is far from saturation and the point estimate is a weak lower
  bound; collect more data before reporting a single number.

A sample with \\f_1 \approx S\_{obs}\\, almost every species a
singleton, gives a large, badly determined Chao1 estimate with a
standard error of the same order as the estimate, and the jackknives
grow without bound in that regime. The observed count with a statement
that the community is undersampled is then the defensible report.

| Data | Estimator | Use when | Unreliable when |
|----|----|----|----|
| abundance | [`chao1()`](https://gillescolling.com/spacc/reference/chao1.md) | counts reliable, \\f_2 \> 0\\ | \\f_2 = 0\\ |
| abundance | [`ace()`](https://gillescolling.com/spacc/reference/ace.md) | many rare species, heterogeneous | \\C\_{ACE} \le 0\\ (all singletons) |
| abundance | [`iChao1()`](https://gillescolling.com/spacc/reference/iChao1.md) | \\f_3, f_4 \> 0\\, sample incomplete | \\f_4 = 0\\ |
| incidence | [`chao2()`](https://gillescolling.com/spacc/reference/chao2.md) | presence/absence, \\m \ge 20\\ | \\Q_2 = 0\\ or \\m \< 10\\ |
| incidence | [`jackknife()`](https://gillescolling.com/spacc/reference/jackknife.md) | simple bias correction | few units |
| incidence | [`iChao2()`](https://gillescolling.com/spacc/reference/iChao2.md) | \\Q_3, Q_4 \> 0\\, sample incomplete | \\Q_4 = 0\\ |

Abundance estimators need enough individuals that singletons and
doubletons are countable, on the order of a few hundred for a community
of dozens of species. Incidence estimators need about 20 or more
sampling units before the finite-sample corrections settle. Below those
sizes the estimators still return a number, but it is governed by
sampling noise in \\f_1\\ or \\Q_1\\ rather than by the structure of the
community.

## References

- Burnham, K.P. & Overton, W.S. (1978). Estimation of the size of a
  closed population when capture probabilities vary among animals.
  *Biometrika*, 65, 625-633.

- Chao, A. (1984). Nonparametric estimation of the number of classes in
  a population. *Scandinavian Journal of Statistics*, 11, 265-270.

- Chao, A. (1987). Estimating the population size for capture-recapture
  data with unequal catchability. *Biometrics*, 43, 783-791.

- Chao, A. & Lee, S.M. (1992). Estimating the number of classes via
  sample coverage. *Journal of the American Statistical Association*,
  87, 210-217.

- Chiu, C.H., Wang, Y.T., Walther, B.A. & Chao, A. (2014). An improved
  nonparametric lower bound of species richness via a modified
  Good-Turing frequency formula. *Biometrics*, 70, 671-682.

- Chiu, C.-H. (2023). A species richness estimator for sample-based
  incidence data sampled without replacement. *Methods in Ecology and
  Evolution*, 14, 2482-2493.

- Shestopaloff, K. (2025). An accumulation rate curve estimator for
  total species. *Environmental and Ecological Statistics*, 32, 311-345.

- Smith, E.P. & van Belle, G. (1984). Nonparametric estimation of
  species richness. *Biometrics*, 40, 119-129.
