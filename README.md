
# spacc <img src="man/figures/logo.svg" align="right" height="139" alt="spacc logo" />

*Species accumulation curves in spatial, random or any other order*

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/spacc)](https://CRAN.R-project.org/package=spacc)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/grand-total/spacc)](https://cran.r-project.org/package=spacc)
[![Monthly
downloads](https://cranlogs.r-pkg.org/badges/spacc)](https://cran.r-project.org/package=spacc)
[![R-CMD-check](https://github.com/gcol33/spacc/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/gcol33/spacc/actions/workflows/R-CMD-check.yml)
[![Codecov test
coverage](https://codecov.io/gh/gcol33/spacc/graph/badge.svg)](https://app.codecov.io/gh/gcol33/spacc)
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

<p align="center">

<img src="man/figures/spacc-hero.svg" alt="49 sampling sites on distance rings round a red focal point, inside a rectangle that cuts the rings off, coloured from dark to light blue by their distance from that point. On the right, two mean species accumulation curves from spacc(): the spatial curve over 50 focal points, walking out from each point to its nearest sites, reaches 90% of the 40 species after 37 sites and all of them after 48; the random-order curve reaches 90% after 27 sites and all after 49." width="100%">
</p>

spacc builds species accumulation curves for any order in which sampling
sites are added: at random (the classical curve), outward from a
starting point in a survey region, in the order of the data, or in an
order you supply.

The classical curve of `specaccum()` in
[vegan](https://vegandevs.github.io/vegan/) adds sites in random order,
without using their spatial arrangement. spacc computes this curve with
`method = "random"`. For a spatial curve it samples a focal point in
continuous space, ranks every site by its distance from that point and
counts the new species along the ranking, and repeats this from many
focal points in C++ with RcppParallel. The confidence ribbon of a
spatial curve then shows how richness depends on where the expansion
begins. The curves of all orders share the same summary, plot,
extrapolation and comparison functions, so you can judge how much the
spatial arrangement of your sites matters.

spacc supports:

- **Seven accumulation orders.** The classical random order, the data
  order, fixed-focus nearest neighbours, nearest-centroid expansion, a
  nearest-neighbour walk, and distance-weighted and direction-weighted
  growth, chosen through `method`. The `order` argument takes your own
  site orders.
- **Classical expected curves.**
  [`mao_tau()`](https://gillescolling.com/spacc/reference/mao_tau.html)
  and
  [`coleman()`](https://gillescolling.com/spacc/reference/coleman.html)
  compute the expected curve from closed formulas instead of repeated
  random orders, and
  [`rarefy()`](https://gillescolling.com/spacc/reference/rarefy.html)
  rarefies to equal numbers of individuals.
- **Diversity beyond richness.** Hill numbers, beta diversity with
  turnover and nestedness, coverage-based rarefaction, and phylogenetic
  and functional diversity accumulate along the same orders;
  [`spaccHill()`](https://gillescolling.com/spacc/reference/spaccHill.html)
  is the entry point.
- **Geographic coordinates.** `distance = "haversine"` works on
  longitude and latitude with no projection step, and an sf polygon
  through `focal_domain` restricts the focal points to a known study
  boundary.
- **Large site sets.** Above 500 sites the nearest-neighbour walk
  switches from a distance matrix to a ball tree that drops visited
  sites as the walk proceeds, and the centroid walk recomputes only the
  distances that the centroid’s movement could have made the smallest,
  for Euclidean and haversine distances alike ([How spatial accumulation
  works](https://gillescolling.com/spacc/articles/theory.html#the-two-tier-traversal-backend)).
- **Fitting and comparing curves.**
  [`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.html)
  fits asymptotic richness models, including Michaelis-Menten, Lomolino,
  Weibull, logistic and extreme value models, and `compare()` tests two
  curves by permutation, bootstrap or area under the curve.

Existing curves from `vegan::specaccum()` enter through `as_spacc()`, so
they share the plotting and comparison methods. Each method follows a
published definition, listed with its reference in the DESCRIPTION and
in [How spatial accumulation
works](https://gillescolling.com/spacc/articles/theory.html), and a
methods section can cite those papers for the estimators and spacc for
the site ordering.

## Installation

Install the released version from CRAN. Windows and macOS get a binary
that needs no build tools:

``` r
install.packages("spacc")
```

The development version compiles C++ code. Install the build tools for
your operating system first:

| Operating system | Build tools |
|----|----|
| Windows | [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version |
| macOS | Run `xcode-select --install` in Terminal |
| Debian / Ubuntu | Install `r-base-dev` |

Check that R can find the compiler:

``` r
pkgbuild::has_build_tools(debug = TRUE)
```

Then install spacc from GitHub:

``` r
# install.packages("pak")
pak::pak("gcol33/spacc")
```

The build needs GNU make and a C++17 compiler, which the build tools
above provide. RcppParallel brings its own threading library, so no
system libraries are needed.

## Usage

1.  Build an accumulation curve with `spacc()`, spatial by default, from
    a site-by-species matrix and the site coordinates.
2.  Build the random-order curve with `method = "random"` and test the
    difference with `compare()`.
3.  Fit an asymptote with `extrapolate()`, or follow other diversity
    measures with `spaccHill()` and `spaccBeta()`.

The input is a matrix or data frame with one row per site and one column
per species, with presence-absence or abundance values, and the site
coordinates as a data frame with columns `x` and `y` or an sf object of
points. Random order, the data order and your own orders need no
coordinates. Coordinates are planar by default; `distance = "haversine"`
reads the two columns as longitude and latitude in degrees.

In the example below, each of 40 species occurs around its own position
along the x axis, so neighbouring sites share species:

``` r
library(spacc)

set.seed(1)
coords <- data.frame(x = runif(200), y = runif(200))
centres <- runif(40)
prob <- outer(coords$x, centres, function(x, m) exp(-(x - m)^2 / 0.02))
species <- matrix(rbinom(length(prob), 1, prob), nrow = 200)

sac <- spacc(species, coords)
plot(sac)
```

<img src="man/figures/README-spacc-1.png" alt="Species accumulation curve rising from about 10 species at one site to all 40 species at around 150 sites, with a green band showing the 95% interval of the curves from 50 focal points"  />

The line is the mean over 50 focal points, and the ribbon spans the 2.5%
and 97.5% quantiles of the curves from single focal points.

Adding the sites in random order reaches the species in fewer sites,
because each new site comes from anywhere in the region instead of the
already sampled neighbourhood:

``` r
sac_random <- spacc(species, coords, method = "random")
compare(sac, sac_random)
#> Comparison: sac vs sac_random 
#> ---------------------------------------- 
#> Method: permutation (n=999)
#> AUC difference: -1028.1 (p = 0.001**)
#> Saturation: sac at 90 sites, sac_random at 10 sites
#> 
#> sac_random saturates faster.
```

## Diversity beyond richness

Each diversity function carries the spatial ordering through to a
different measure. Per-site values come with `map = TRUE`, and `as_sf()`
turns them into an sf object for GIS:

``` r
hill <- spaccHill(species, coords, q = c(0, 1, 2), map = TRUE)
plot(hill, type = "map", q = 0)

beta <- spaccBeta(species, coords, index = "sorensen")
plot(beta, partition = TRUE)
```

[Accumulating Hill numbers and partitioning
diversity](https://gillescolling.com/spacc/articles/hill-numbers.html)
covers Hill numbers and the alpha, beta and gamma partition, and
[Accumulating phylogenetic and functional
diversity](https://gillescolling.com/spacc/articles/phylo-functional.html)
covers the phylogenetic and functional measures.

## Grouped and spatiotemporal accumulation

`groups` splits the species into groups, such as native and alien
species or families, and accumulates each under the same spatial site
order. `time` adds a temporal axis to the distance; the two weights
below set how much space and time each count:

``` r
sac_grouped <- spacc(species, coords, groups = status, seed = 42)
plot(sac_grouped, facet = TRUE)

sac_st <- spacc(species, coords, method = "nn_walk",
                time = site_years, w_space = 1, w_time = 0.5)
```

[Comparing curves between groups and
regions](https://gillescolling.com/spacc/articles/comparing-curves.html)
covers grouped curves and their comparison.

## Documentation

Start with [Getting started with
spacc](https://gillescolling.com/spacc/articles/spacc.html): one path
from a site-by-species matrix to spatial and random-order curves, their
comparison and extrapolation.

The [article index](https://gillescolling.com/spacc/articles/index.html)
groups the guides by task, and the first article of each group is the
one to read first:

- Building curves: [Preparing site-by-species
  data](https://gillescolling.com/spacc/articles/data-preparation.html),
  [Choosing an accumulation
  order](https://gillescolling.com/spacc/articles/accumulation-orders.html),
  [Comparing curves between groups and
  regions](https://gillescolling.com/spacc/articles/comparing-curves.html)
  and [Running on many
  sites](https://gillescolling.com/spacc/articles/large-data.html).
- Diversity: [Accumulating Hill numbers and partitioning
  diversity](https://gillescolling.com/spacc/articles/hill-numbers.html),
  [Accumulating beta
  diversity](https://gillescolling.com/spacc/articles/beta-diversity.html)
  and [Accumulating phylogenetic and functional
  diversity](https://gillescolling.com/spacc/articles/phylo-functional.html).
- Effort and completeness: [Rarefying to equal
  effort](https://gillescolling.com/spacc/articles/rarefaction.html),
  [Standardising by sample
  coverage](https://gillescolling.com/spacc/articles/coverage.html),
  [Estimating total
  richness](https://gillescolling.com/spacc/articles/richness-estimators.html)
  and [Extrapolating curves and predicting
  richness](https://gillescolling.com/spacc/articles/extrapolation.html).
- Spatial patterns: [Measuring distance decay and zeta
  diversity](https://gillescolling.com/spacc/articles/turnover.html),
  [Testing turnover against null
  models](https://gillescolling.com/spacc/articles/null-models.html),
  [Relating diversity to
  area](https://gillescolling.com/spacc/articles/area-relationships.html),
  [Mapping per-site metrics and
  wavefronts](https://gillescolling.com/spacc/articles/site-maps.html)
  and [Partitioning spatial
  structure](https://gillescolling.com/spacc/articles/spatial-structure.html).
- Background: [How spatial accumulation
  works](https://gillescolling.com/spacc/articles/theory.html) explains
  the expansion methods, distance metrics and nearest-neighbour
  backends.
- [Full reference](https://gillescolling.com/spacc/reference/): every
  function, grouped by task, each group linked to its article.

## Getting help

Questions and bug reports go to the [GitHub
issues](https://github.com/gcol33/spacc/issues). A bug report is easiest
to act on with a small reproducible example, for instance made with
[reprex](https://reprex.tidyverse.org/).

## Contributing

Pull requests are welcome; see the [contributing
guide](https://gillescolling.com/spacc/CONTRIBUTING.html).

## Support

> “Software is like sex: it’s better when it’s free.” — Linus Torvalds

I’m a PhD student who builds R packages in my free time because I
believe good tools should be free and open. I started these projects for
my own work and figured others might find them useful too.

If this package saved you some time, buying me a coffee is a nice way to
say thanks. It helps with my coffee addiction.

[![Buy Me A
Coffee](https://img.shields.io/badge/-Buy%20me%20a%20coffee-FFDD00?logo=buymeacoffee&logoColor=black)](https://buymeacoffee.com/gcol33)

## License

spacc is licensed under MIT.

## Citation

``` text
Colling G (2026). _spacc: Fast Spatial Species Accumulation Curves_.
doi:10.32614/CRAN.package.spacc
<https://doi.org/10.32614/CRAN.package.spacc>. R package version
1.0.0.9000, <https://gillescolling.com/spacc/>.
```

BibTeX:

``` bibtex
@Manual{colling2026spacc,
  title = {spacc: Fast Spatial Species Accumulation Curves},
  author = {Gilles Colling},
  year = {2026},
  note = {R package version 1.0.0.9000},
  url = {https://gillescolling.com/spacc/},
  doi = {10.32614/CRAN.package.spacc},
}
```

Download the citation as
[BibTeX](https://gillescolling.com/spacc/spacc.bib) or
[RIS](https://gillescolling.com/spacc/spacc.ris).
