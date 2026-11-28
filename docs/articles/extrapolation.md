# Extrapolating curves and predicting richness

Most surveys stop before the last species is found. The observed species
count is then a lower bound, and the gap to the true richness depends on
how the accumulation curve was approaching its plateau when sampling
ended. This article fits asymptotic models to the mean accumulation
curve, ranks them, reads total richness and its interval off the best
fit, predicts richness at more sites and over a larger area, and ends on
when extrapolation should be avoided; the model equations follow the
example. Installation is covered in [Get
started](https://gillescolling.com/spacc/spacc.md); the figures need
ggplot2. [Standardising by sample
coverage](https://gillescolling.com/spacc/articles/coverage.md)
extrapolates along the completeness axis instead, and [Estimating total
richness](https://gillescolling.com/spacc/articles/richness-estimators.md)
covers the non-parametric estimators.

1.  **Build** the accumulation curve with
    [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md).

2.  **Fit** an asymptotic model with
    [`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md).

3.  **Rank** every model by AIC with
    [`compareModels()`](https://gillescolling.com/spacc/reference/compareModels.md).

4.  **Predict** richness at new effort with
    [`predict()`](https://rdrr.io/r/stats/predict.html).

5.  **Extend** the prediction to a larger area with
    [`extrapolateArea()`](https://gillescolling.com/spacc/reference/extrapolateArea.md).

## Example

``` r

library(spacc)
```

### Simulating a community of known richness

The example community has 50 species over 100 sites on a 100 by 100
square. Each species has a random spatial centre and a Poisson abundance
that decays with distance from it, so range edges thin out as real
ranges do. The true richness of 50 anchors every estimate below, which
is rarely possible with field data. `pa` is the presence/absence version
of the abundance matrix `species`.

``` r

set.seed(42)
n_sites <- 100
n_species <- 50
coords <- data.frame(x = runif(n_sites, 0, 100),
                     y = runif(n_sites, 0, 100))

species <- matrix(0L, n_sites, n_species)
for (sp in seq_len(n_species)) {
  cx <- runif(1, 10, 90)
  cy <- runif(1, 10, 90)
  d2 <- (coords$x - cx)^2 + (coords$y - cy)^2
  species[, sp] <- rpois(n_sites, 4 * exp(-0.0008 * d2))
}
colnames(species) <- paste0("sp", seq_len(n_species))
pa <- (species > 0) * 1L
```

### Fitting asymptotic models

[extrapolate()](https://gillescolling.com/spacc/reference/extrapolate.md)
reduces a `spacc` object to its mean accumulation curve, fits one
nonlinear model to it by least squares through
[`stats::nls()`](https://rdrr.io/r/stats/nls.html), and reads the
model’s asymptote as the estimate of total richness. The `model`
argument takes `"michaelis-menten"` (the default), `"lomolino"`,
`"asymptotic"`, `"weibull"`, `"logistic"` or `"evt"`; [The asymptotic
models](#the-asymptotic-models) gives their equations. The curve comes
from 30 random starting sites.

``` r

sac <- spacc(pa, coords, n_seeds = 30, progress = FALSE, seed = 1)
```

Fitting the five single-curve models with `interval = "none"` skips the
bootstrap and gives each model’s asymptote and AIC.

``` r

models <- c("michaelis-menten", "lomolino", "asymptotic", "weibull",
            "logistic")
fits <- lapply(models, function(m) {
  extrapolate(sac, model = m, interval = "none")
})
names(fits) <- models
data.frame(
  asymptote = sapply(fits, function(f) round(f$asymptote, 1)),
  AIC = sapply(fits, function(f) round(f$aic, 1))
)
#>                  asymptote   AIC
#> michaelis-menten      50.8 180.2
#> lomolino              51.5 145.7
#> asymptotic            49.3 405.7
#> weibull               50.3  30.5
#> logistic              49.9 186.0
```

The asymptotes spread across models even though all fit the same curve.
The ceiling is an extrapolated quantity, and models that agree closely
over the observed range can still disagree about where they level off;
set against the true 50, the spread shows how much the model choice
matters here.

The returned `spacc_fit` object carries the asymptote, its interval, the
AIC and the underlying `nls` fit, which is what makes
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) work on it. By
default the interval is a bootstrap across the seed curves (see [Reading
parameters and intervals](#reading-parameters-and-intervals)).

``` r

set.seed(2)
best_name <- names(fits)[which.min(sapply(fits, function(f) f$aic))]
best <- extrapolate(sac, model = best_name)
plot(best)
```

![Observed mean accumulation curve with the best-fitting asymptotic
model extended to twice the observed number of sites, a bootstrap band
and a dotted horizontal line at the estimated
asymptote.](extrapolation_files/figure-html/plot-best-1.svg)

The solid line is the observed mean curve, the dashed line the fitted
model extended past the data, the shaded band the bootstrap prediction
interval and the dotted horizontal line the estimated asymptote.

### Fitting the EVT mixture

The extreme value theory model of Borda-de-Agua et al. (2025) represents
the species-area relationship as a two-component Weibull mixture.
Empirical species-area relationships are often triphasic: a steep
small-scale phase, a shallower intermediate phase and a second
steepening at very large extents. A single saturating curve cannot bend
twice, so the mixture sums two Weibull components with separate scales
and shapes and a mixing weight. It is fitted with the bounded `"port"`
algorithm and falls back to a single Weibull, with a warning, when the
curve has fewer than ten accumulation points.

``` r

set.seed(3)
fit_evt <- extrapolate(sac, model = "evt")
fit_evt
#> Extrapolation: evt 
#> -------------------------------------- 
#> Estimated asymptote: 50.1 species
#> 95% CI (bootstrap):       49.8 - 55.2
#> Observed:            50.0 species (100% of estimated)
#> AIC: -68.3   RMSE: 0.16 (0.3% of mean)
#> Reliable to ~250 sites (2.5x sampled effort of 100)
#> -------------------------------------- 
#> Nonparametric:  chao2 = 50.0   iChao2 = 50.0
#> (prefer these for calibrated total-richness intervals; see ?extrapolate)
```

Its asymptote lies within half a species of the single Weibull’s, and
its AIC is far lower, since six parameters follow the smooth mean curve
more closely than three. The simulation has a single phase, so the extra
components refine the fit over the observed range without changing the
ceiling. The mixture is built for large multi-scale datasets where the
curve bends more than once, and it works best on real data with a clear
triphasic pattern.

### Ranking every model

[compareModels()](https://gillescolling.com/spacc/reference/compareModels.md)
fits every model in one call and ranks them by AIC, adding BIC,
delta-AIC, Akaike weights, parameter counts and a convergence flag. The
printed table lists the best model first and stars it.

``` r

set.seed(4)
cm <- compareModels(sac)
cm
#> SAR Model Comparison
#> ------------------------------ 
#>   evt                  AIC:    -68.3  dAIC:    0.0  w: 1.000  S_max:   50.1 *
#>   weibull              AIC:     30.5  dAIC:   98.9  w: 0.000  S_max:   50.3
#>   lomolino             AIC:    145.7  dAIC:  214.0  w: 0.000  S_max:   51.5
#>   michaelis-menten     AIC:    180.2  dAIC:  248.5  w: 0.000  S_max:   50.8
#>   logistic             AIC:    186.0  dAIC:  254.4  w: 0.000  S_max:   49.9
#>   asymptotic           AIC:    405.7  dAIC:  474.0  w: 0.000  S_max:   49.3
#> ------------------------------ 
#> Best model: evt
```

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the same columns for further use.

``` r

as.data.frame(cm)[, c("model", "AIC", "delta_AIC", "AIC_weight",
                      "converged")]
#>              model       AIC delta_AIC    AIC_weight converged
#> 1              evt -68.33915   0.00000  1.000000e+00      TRUE
#> 2          weibull  30.52917  98.86832  3.396387e-22      TRUE
#> 3         lomolino 145.68768 214.02683  3.347068e-47      TRUE
#> 4 michaelis-menten 180.18855 248.52771  1.078684e-54      TRUE
#> 5         logistic 186.01185 254.35100  5.866534e-56      TRUE
#> 6       asymptotic 405.69716 474.03631 1.159639e-103      TRUE
```

The EVT mixture takes all the weight here, while its asymptote differs
from the others by less than two species. Models within about 2
delta-AIC units of the best are usually treated as indistinguishable on
the data, and the Akaike weight is the probability that each model is
the best in the set. A single model with a weight near 1 is a clear
winner; weights spread across several models mean the asymptote is
poorly identified and any single point estimate is fragile.

[`nls()`](https://rdrr.io/r/stats/nls.html) can fail to converge when
the curve is short, noisy or far from saturated; the bounded `"port"`
algorithm used for EVT is more stable but still not guaranteed. A failed
fit returns an object with an `NA` asymptote instead of an error, and
[`compareModels()`](https://gillescolling.com/spacc/reference/compareModels.md)
marks its row as not converged so the remaining models are still ranked.

### Reading parameters and intervals

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the fitted
parameters and [`confint()`](https://rdrr.io/r/stats/confint.html) the
asymptote interval. By default
[`confint()`](https://rdrr.io/r/stats/confint.html) returns the
bootstrap interval stored on the fit; `method = "profile"` gives the
`nls` profile-likelihood interval for comparison.

``` r

coef(best)
#>          a          b          c 
#> 50.2808788  1.7061031  0.4696052
confint(best)
#>      2.5 %   97.5 %
#> a 49.93775 50.68008
confint(best, method = "profile")
#>      2.5 %   97.5 %
#> a 50.19535 50.36881
```

The profile interval comes from the residuals of a single fit to the
mean curve. Averaging many seeds makes that curve very smooth, so the
residuals are tiny and the profile interval is narrow, ignoring the
variation between seed orderings. The bootstrap interval refits the
model across resampled seed curves, so it carries that variation and is
the wider, more realistic summary of how well the asymptote is
determined.

The fit also stores the residual root-mean-square error over the
observed range. [`print()`](https://rdrr.io/r/base/print.html) shows it
with the asymptote, the non-parametric
[`chao2()`](https://gillescolling.com/spacc/reference/chao2.md) and
[`iChao2()`](https://gillescolling.com/spacc/reference/iChao2.md)
estimates, the ratio of observed richness to the asymptote, and an
effort range within which predictions are reasonable. With `n_units`,
the number of units in a finite study region, it also prints the MoRE
estimator ([Estimating total
richness](https://gillescolling.com/spacc/articles/richness-estimators.html#sites-drawn-from-a-finite-set-of-units)).

``` r

best$gof$rmse
#> [1] 0.2708222
best
#> Extrapolation: weibull 
#> -------------------------------------- 
#> Estimated asymptote: 50.3 species
#> 95% CI (bootstrap):       49.9 - 50.7
#> Observed:            50.0 species (99% of estimated)
#> AIC: 30.5   RMSE: 0.27 (0.6% of mean)
#> Reliable to ~250 sites (2.5x sampled effort of 100)
#> -------------------------------------- 
#> Nonparametric:  chao2 = 50.0   iChao2 = 50.0
#> (prefer these for calibrated total-richness intervals; see ?extrapolate)
```

A small residual confirms that the model tracks the observed range but
says nothing about the extrapolated part, where there are no data to
compute a residual against. Two models can have nearly identical
residuals over the sampled effort and still place their ceilings far
apart, which is why the AIC table and the asymptote interval carry more
weight than the in-sample fit.

On clustered or strongly undersampled presence/absence data the
parametric asymptote tends to overestimate true richness, sometimes by
tens of percent, because the curve is far from saturation. The bootstrap
interval quantifies the uncertainty of the fitted asymptote but is
centred on that possibly biased estimate, so it is not a calibrated
interval for true total richness.
[`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md)
warns when the asymptote runs well above the observed richness
(`warn_ratio`, default 2) or disagrees with
[`chao2()`](https://gillescolling.com/spacc/reference/chao2.md). For
calibrated intervals on total richness the estimators in [Estimating
total
richness](https://gillescolling.com/spacc/articles/richness-estimators.md)
are the better tool, and checking that both routes roughly agree is more
defensible than trusting the asymptote alone.

### Predicting richness at new effort

[`predict()`](https://rdrr.io/r/stats/predict.html) reads the fitted
curve at any effort, inside or beyond the sampled range. Point
predictions come back as a plain vector.

``` r

predict(best, n = c(50, 100, 200))
#> [1] 49.90093 50.22287 50.27658
```

With `interval = "bootstrap"` the same call returns a prediction band
built from the bootstrap refits.

``` r

predict(best, n = c(50, 100, 200), interval = "bootstrap")
#>     n      fit    lower    upper
#> 1  50 49.90093 49.61481 50.04930
#> 2 100 50.22287 49.93774 50.50256
#> 3 200 50.27658 49.93775 50.65805
```

The first value lies within the observed 100 sites, so it is an
interpolation. The prediction at 200 sites doubles the effort and
depends on the model.
[`predict()`](https://rdrr.io/r/stats/predict.html) warns once the
requested effort runs past 2.5 times the maximum observed effort, the
common rarefaction rule of thumb; past that range models that fit the
data equally well diverge sharply, and the prediction band is a more
faithful summary than the point estimate.

### Extrapolating to a larger area

A prediction at 200 sites describes a survey twice the size of the one
run, within the same spatial extent.
[extrapolateArea()](https://gillescolling.com/spacc/reference/extrapolateArea.md)
answers a different question: how many species a region larger than the
sampled extent would hold. It builds the total-species (T-S) curve of
Ugland, Gray & Ellingsen (2003). Sites are partitioned into `n_subareas`
spatial subareas; for each number of subareas, the expected total
richness of random combinations is set against their combined
convex-hull area; an asymptotic model is fitted to that curve and
extended to a target area.

``` r

area_fit <- extrapolateArea(pa, coords, n_subareas = 8,
                            model = "michaelis-menten", R = 100,
                            seed = 1, progress = FALSE)
area_fit
#> Area Extrapolation (Ugland T-S curve)
#> -------------------------------------- 
#> Model:               michaelis-menten
#> Subareas:            8
#> Observed:            50 species over area 8597
#> Asymptote:           50.5 species  (95% CI 50.3 - 50.7)
#> Predicted at area 1.719e+04: 50.3 species  (95% CI 50.2 - 50.4)
```

The observed area is the convex hull of the sampled points, and the
target area defaults to twice that. The interval is a site bootstrap,
recentred on the point estimate to remove the downward bias that
resampling sites with replacement would otherwise introduce.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the T-S curve, and [`predict()`](https://rdrr.io/r/stats/predict.html)
reads the fitted curve at any area.

``` r

set.seed(5)
obs_area <- area_fit$observed_area
predict(area_fit, area = c(obs_area, 2 * obs_area),
        interval = "bootstrap")
#>        area      fit    lower    upper
#> 1  8597.114 50.11022 50.00507 50.19842
#> 2 17194.228 50.29954 50.16910 50.44906
```

As with extrapolation in sample count, the fitted ceiling depends on the
model and is most trustworthy for areas not far beyond the one sampled.

### Relating diversity to area

[dar()](https://gillescolling.com/spacc/reference/dar.md) relates Hill
numbers to the cumulative area of the accumulated sites (Ma 2018), so it
describes how diversity of every order scales across space; order 0
recovers the classical species-area relationship.
[`coef()`](https://rdrr.io/r/stats/coef.html) returns the intercept
\\c\\ and exponent \\z\\ of the power law \\D = c\\A^{z}\\ for each
order.

``` r

set.seed(6)
dar_result <- dar(species, coords, q = c(0, 1, 2), n_seeds = 20,
                  progress = FALSE)
coef(dar_result)
#>   metric        c          z
#> 1   q0.0 32.55674 0.05073873
#> 2   q1.0 14.48721 0.13277670
#> 3   q2.0  9.43848 0.17546234
```

[Relating diversity to
area](https://gillescolling.com/spacc/articles/area-relationships.md)
covers the area methods, the plot and how to read the exponents across
orders.

### Choosing the number of seeds

[`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md)
works on the mean curve, so the number of seeds averaged into it
matters. Each seed traces one accumulation order; more seeds smooth the
mean and tighten the band, which steadies the fit.

``` r

set.seed(7)
sapply(c(5, 20, 50), function(k) {
  s <- spacc(pa, coords, n_seeds = k, progress = FALSE)
  round(extrapolate(s, model = "michaelis-menten")$asymptote, 1)
})
#> [1] 51.1 51.0 50.8
```

The gain from 20 to 50 seeds is typically smaller than from 5 to 20, so
30 to 50 seeds give a stable mean. The number of accumulation points is
a second limit: the EVT mixture needs at least ten before it is fitted
at all, and on a 20-plot survey it should not be attempted. The model
itself is the third choice, and
[`compareModels()`](https://gillescolling.com/spacc/reference/compareModels.md)
makes it by ranking the whole set.

## The asymptotic models

Each model below writes \\S\\ for the cumulative species count and \\n\\
for sampling effort, the number of sites accumulated. In every model the
parameter \\a\\ is the asymptote, the richness the community would
reveal under unlimited sampling, so the deficit \\a - S\_{\text{obs}}\\
is the number of species the survey is predicted to have missed. Reading
the estimate from the same parameter keeps the interface uniform
whichever curve shape is chosen.

The **Michaelis-Menten** model, the hyperbolic curve of enzyme kinetics
applied to accumulation, rises steeply and decelerates smoothly:

\\S = \frac{a\\ n}{b + n},\\

where \\b\\ is the effort at which \\S\\ reaches \\a/2\\; a larger \\b\\
means a slower approach to the ceiling.

The **asymptotic exponential** approaches its ceiling at a constant
relative rate and has no inflection, which makes it the most
conservative of the single curves when the curve is already near
saturation:

\\S = a\bigl(1 - e^{-b n}\bigr),\\

with rate constant \\b \> 0\\ controlling how quickly the deficit \\a -
S\\ shrinks.

The **logistic** model is sigmoidal, with a slow initial phase that
suits curves that start gently before accelerating:

\\S = \frac{a}{1 + e^{-b (n - c)}},\\

where \\b\\ is the steepness of the rise and \\c\\ the effort at the
inflection point, where the curve is at half its ceiling.

The **Weibull** model can be concave or sigmoidal depending on its shape
parameter:

\\S = a\Bigl(1 - e^{-(n/b)^{c}}\Bigr),\\

with scale \\b\\ setting the effort axis and shape \\c\\ governing
curvature: \\c = 1\\ recovers the exponential, \\c \> 1\\ gives a
sigmoidal rise and \\c \< 1\\ a sharper early climb.

The **Lomolino** model (Lomolino 2000) is a sigmoid on a logarithmic
effort axis, designed for species-area data:

\\S = \frac{a}{1 + b^{\\\log(c / n)}},\\

where \\c\\ locates the curve along the log-transformed effort axis and
\\b\\ controls the slope of the rise in log space. Because effort enters
as \\\log(c/n)\\, the curve stretches the small-effort region and
compresses the large-effort tail, so it follows species-area data with a
long, slow approach to the plateau better than the curves written on a
linear effort axis.

The **EVT** mixture (Borda-de-Agua et al. 2025) combines two Weibull
components,

\\S = a\Bigl\[w\bigl(1 - e^{-(n/b_1)^{c_1}}\bigr) + (1 - w)\bigl(1 -
e^{-(n/b_2)^{c_2}}\bigr)\Bigr\],\\

where \\w \in (0,1)\\ is the mixing weight, \\b_1, b_2\\ the scales and
\\c_1, c_2\\ the shapes of the two components. Two components can
capture two phases of curvature, which lets the mixture follow a
triphasic curve that a single saturating curve flattens out.

The models differ in how much flexibility they spend. More free
parameters let a model follow the observed curve more closely, but the
extra freedom describes the sampled range and does not constrain the
ceiling beyond it. The asymptotic exponential, with two parameters and
no inflection, is the least flexible and so the most stable when
extrapolated, at the cost of forcing one particular approach to the
plateau. The Weibull and Lomolino forms add a third parameter that
adjusts curvature, which helps with unusual shapes but loosens the hold
on the asymptote.

[`nls()`](https://rdrr.io/r/stats/nls.html) solves the least-squares
problem iteratively from starting values.
[`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md)
starts the asymptote at 1.2 times the observed maximum, since the true
ceiling lies above what has been seen, and the half-saturation effort at
the point where the observed curve first crosses half its maximum.
Starts of this kind keep the solver in the basin of the correct
solution; poor starts are a common reason for non-convergence on awkward
curves.

## Model fitting and coverage extrapolation compared

spacc estimates the plateau along two routes.
[`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md)
fits a model shape;
[`extrapolateCoverage()`](https://gillescolling.com/spacc/reference/extrapolateCoverage.md)
([Standardising by sample
coverage](https://gillescolling.com/spacc/articles/coverage.md)) asks
what richness would be at a target sample completeness, using the
asymptotic estimators of Chao et al. (2014). The model route gives one
number with a confidence interval and makes model uncertainty explicit
in the AIC table. Its estimate is only as good as the model shape, and
an unsaturated curve leaves the ceiling underdetermined, so the
asymptotes can scatter widely even when every model fits the observed
range. Coverage extrapolation needs no shape assumption but relies on
singleton and doubleton counts, which are noisy in small samples. Using
both and checking that they roughly agree is more defensible than
trusting either alone.

The two routes also extrapolate against different axes. The fitted
models extrapolate against effort, so a prediction at 500 sites is a
statement about a survey five times the size of the one run. Coverage
extrapolation works against completeness, so a target of 99% coverage
describes a survey complete enough to leave 1% of abundance undetected,
however many sites that takes. The coverage target is bounded above by
1, which keeps the extrapolation step finite, while the effort axis has
no natural ceiling and allows predictions far past anything the data can
support. The coverage route therefore degrades more gracefully when
pushed, and the model route gives the more transparent single estimate
when the curve is near saturation. Model fitting needs the full
accumulation curve; coverage estimators need only the final abundance
vector and its rare-species counts.

## Practical guidance

- Fit the whole model set with
  [`compareModels()`](https://gillescolling.com/spacc/reference/compareModels.md)
  rather than committing to one form. Treat models within 2 delta-AIC
  units as tied and report the range of their asymptotes.

- Do not extrapolate past about twice the maximum observed effort, where
  models that fit the data equally well begin to diverge.

- Require at least 10 accumulation points before fitting any model, and
  keep the six-parameter EVT mixture for datasets with more than about
  30 points and a visibly multi-phase curve.

- Read the ratio of observed richness to the fitted asymptote that
  [`print()`](https://rdrr.io/r/base/print.html) shows. At 90% or more
  the extrapolation is a modest correction; below about 70% the survey
  is far from complete and the ceiling rests heavily on the model.

| Situation | Model | Why |
|----|----|----|
| Curve near saturation, simple shape | asymptotic exponential | fewest parameters, conservative ceiling |
| Smooth decelerating rise, no clear inflection | Michaelis-Menten | robust default, two parameters |
| Sigmoidal rise with a slow start | logistic | inflection point captures the lag |
| Flexible single-phase SAR | Weibull | shape parameter adapts curvature |
| Classic species-area data, long tail | Lomolino | log-axis sigmoid built for SARs |
| Large multi-scale data, triphasic curve | EVT mixture | two components bend the curve twice |

Below 10 accumulation points no model should be fitted. Between 10 and
30 points the two- and three-parameter single curves are usable but the
EVT mixture is not, and the asymptote interval should be reported in
full rather than as a point. Above 30 points with a visibly flattening
curve all six models are candidates and
[`compareModels()`](https://gillescolling.com/spacc/reference/compareModels.md)
can select among them.

When the observed curve is still rising steeply at the final site, the
asymptote is essentially unconstrained, the asymptotes of different
models diverge by large margins, and any point estimate is a guess. The
saturation summary from
[`summary()`](https://rdrr.io/r/base/summary.html) and the slope at the
end of the curve are then more informative than a fitted ceiling, and
the conclusion is that more sampling is needed before total richness can
be estimated. Heavily aggregated communities with many single-site
species are a second warning case, because the rare-species counts that
drive both the model deficit and the coverage estimators are then
dominated by sampling noise.

## References

- Borda-de-Agua, L., Whittaker, R.J., Cardoso, P., et al. (2025).
  Extreme value theory explains the topography and scaling of the
  species-area relationship. *Nature Communications*, 16, 5346.

- Chao, A., Gotelli, N.J., Hsieh, T.C., et al. (2014). Rarefaction and
  extrapolation with Hill numbers: a framework for sampling and
  estimation in species diversity studies. *Ecological Monographs*, 84,
  45-67.

- Lomolino, M.V. (2000). Ecology’s most general, yet protean pattern:
  the species-area relationship. *Journal of Biogeography*, 27, 17-26.

- Ma, Z. (2018). Generalizing the species-area relationship with
  diversity-area relationships. *Ecology and Evolution*, 8, 8645-8655.

- Ugland, K.I., Gray, J.S. & Ellingsen, K.E. (2003). The
  species-accumulation curve and estimation of species richness.
  *Journal of Animal Ecology*, 72, 888-897.
