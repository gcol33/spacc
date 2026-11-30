# How spatial accumulation works

A classical species accumulation curve adds sampling units in random
order and averages over many orders (Gotelli & Colwell 2001; Ugland et
al. 2003; Colwell et al. 2012). spacc computes this random-order curve,
and it can also add the units in spatial order, expanding outward from a
point. A spatial curve shows how richness grows with the surveyed area,
the relationship between species and area that goes back to Arrhenius
(1921) and that Scheiner (2003) divides into six types of curves. This
article defines the terms, states the accumulation problem formally,
derives each ordering rule, gives the distances the rules use, and
explains the nearest-neighbour backends and the confidence band. The
worked comparison of the rules on one dataset is in [Choosing an
accumulation
order](https://gillescolling.com/spacc/articles/accumulation-orders.md);
installation is in [Get
started](https://gillescolling.com/spacc/spacc.md).

``` r

library(spacc)
set.seed(1)
```

## Terminology

These terms recur throughout the package documentation.

**Site.** One sampling unit: a plot, quadrat, grid cell or locality. A
site has two coordinates and a row of species records.

**Occurrence matrix.** The input `x`: an \\n \times m\\ matrix of \\n\\
sites by \\m\\ species. Entries are presence-absence (\\0/1\\) or
abundance (counts). The accumulation algorithms reduce abundance to
presence-absence internally, since a curve counts whether a species is
new, not how many individuals it has.

**Coordinates.** The input `coords`: an \\n \times 2\\ table of
positions, supplied as a data frame with `x` and `y` columns, an `sf`
point layer, or a precomputed `spacc_dist` object.

**Ordering.** A permutation \\\pi = (\pi_1, \dots, \pi_n)\\ of the site
indices that fixes the sequence in which sites enter the curve. Every
accumulation method is a rule for producing an ordering.

**Accumulation curve.** The vector \\S(1), \dots, S(n)\\, where \\S(k)\\
is the number of distinct species recorded across the first \\k\\ sites
of an ordering. The curve is non-decreasing and ends at the total
species count.

**Focal point.** A continuous coordinate \\c^\*\\ that `knn` uses to
rank all sites.

**Starting site.** The first site \\\pi_1\\ of the traversal methods
(`kncn`, `nn_walk`, `gaussian`, `cone`).

**Neighbourhood.** The set of unvisited sites considered for the next
step. For nearest-neighbour expansion it is all unvisited sites; for the
cone method it is first restricted to a directional wedge.

**Focal-point band.** The set of curves obtained from many focal points
or starting sites. Its pointwise quantiles form the confidence band.

**Backend.** The method that answers nearest-neighbour queries: a scan
over precomputed distances or coordinates (exact), or a spatial index (a
ball tree).

## Fixed-focus accumulation, concretely

Take twenty sites and one focal point. The k-nearest-neighbour ordering
ranks every site by its distance from that point.

``` r

pts <- data.frame(
  x = c(1, 2, 1.5, 3, 3.5, 5, 5.5, 6, 2, 4,
        7, 7.5, 8, 1, 6.5, 4.5, 2.5, 8.5, 5, 3),
  y = c(1, 1.2, 2, 1, 2.5, 1, 2, 3, 3.5, 4,
        1.5, 3, 2, 4.5, 4, 3.5, 4.8, 4, 5, 5.5)
)
```

[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md) stores
the orderings it uses in `orders`, so the rule can be inspected
directly: `focal_points` fixes the focal point, and the first row of
`orders` is the ranking. Any species matrix with one row per site will
do for this purpose.

``` r

focus <- data.frame(x = 3, y = 2.5)
toy_species <- diag(nrow(pts))
ord <- spacc(toy_species, pts, method = "knn", focal_points = focus,
             progress = FALSE)$orders[1, ]
ord
#>  [1]  5  9  4  3  2 10 16 17  1  6  7 14 20  8 19 15 11 12 13 18
```

The numbers on the map give each site’s position in the ordering; they
grow outward from the focus, marked by a cross.

``` r

plot(pts$x, pts$y, pch = 19, col = "grey70", cex = 1.4,
     xlab = "x", ylab = "y", main = "Fixed-focus kNN ordering",
     ylim = c(1, 6))
points(focus$x, focus$y, pch = 4, col = "#C62828", cex = 2, lwd = 2)
text(pts$x, pts$y, labels = match(seq_len(nrow(pts)), ord), pos = 3)
```

![Twenty points numbered by increasing distance from one fixed focal
point marked with a cross; low numbers sit next to the cross and high
numbers at the edges.](theory_files/figure-html/toy-knn-plot-1.svg)

A different focal point gives a different ordering and a different
curve. [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md)
draws continuous focal points across the study area to represent that
variation.

## Problem formulation

**Input.** An occurrence matrix \\X \in \\0,1,2,\dots\\^{n \times m}\\
for \\n\\ sites and \\m\\ species, and coordinates \\c_1, \dots, c_n \in
\mathbb{R}^2\\. Let \\\mathrm{sp}(i) = \\\\ j : X\_{ij} \> 0 \\\\\\ be
the set of species present at site \\i\\.

**Ordering.** A method produces a permutation \\\pi\\ of \\\\1, \dots,
n\\\\. For the stochastic methods \\\pi\\ is a random variable whose
distribution depends on the seed and the rule.

**Accumulation function.** Given an ordering \\\pi\\, the curve is

\\ S\_\pi(k) \\=\\ \left\| \\ \bigcup\_{t=1}^{k} \mathrm{sp}(\pi_t) \\
\right\|, \qquad k = 1, \dots, n . \\

\\S\_\pi\\ is a step function: it rises by the number of species at
\\\pi_k\\ that were absent from the first \\k-1\\ sites, and never
falls. It reaches the total richness \\S\_\pi(n) = \|\bigcup_i
\mathrm{sp}(i)\|\\ whatever the ordering, so methods differ only in the
shape of the approach, not in the endpoint.

**Focal-point band.** Run the method from focal points or starting sites
\\b = 1, \dots, B\\, giving curves \\S^{(1)}, \dots, S^{(B)}\\, stacked
as the \\B \times n\\ matrix returned in `curves`. The summary at step
\\k\\ is the mean across seeds and the empirical quantiles

\\ \bar S(k) = \frac{1}{B} \sum\_{b=1}^{B} S^{(b)}(k), \qquad \hat
q\_\alpha(k) = \text{quantile}\_\alpha\\\left( S^{(1)}(k), \dots,
S^{(B)}(k) \right). \\

The \\2.5\\\\ and \\97.5\\\\ quantiles give the default band. The
interval comes from no parametric formula: it is the distribution of
richness-at-effort induced by varying the focal point.

## Ordering rules

The seven rules are fixed-focus expansion (`knn`), adaptive traversals
(`kncn`, `nn_walk`, `gaussian`), directional expansion (`cone`), and
geography-free baselines (`random`, `collector`).

### k-nearest neighbour (`knn`)

Draw a focal point \\c^\*\\ in continuous space and rank all sites by
distance from it:

\\ \pi \\=\\ \operatorname{argsort}\_j d(c^\*, c_j), \\

with ties broken by site index. This is the fixed-focus spatially
constrained rarefaction ordering of Chiarucci et al. (2009). By default,
focal points are drawn uniformly over the convex hull of the eligible
sites; for haversine distances the hull is taken in a local Lambert
azimuthal equal-area projection, so that equal areas get equal weight.
An `sf` polygon supplied through `focal_domain` represents a known
irregular boundary, including holes and disconnected parts. Exact
coordinates supplied through `focal_points` reproduce a specified
design.

The Rarefy package (Thouverai et al. 2026) implements the same traversal
with the observed plots as foci:
[`Rarefy::directionalSAC()`](https://rdrr.io/pkg/Rarefy/man/directionalSAC.html)
with the site distance matrix as gradient ranks the sites by distance
from each plot in turn and averages the collector curves, which is
`spacc(x, coords, method = "knn", focal_points = coords)`. On a 60-plot
simulated community the two agree to machine precision. The packages
differ in where the foci come from: Rarefy seeds at the plots, spacc by
default at points drawn over the study area, so a plot-seeded curve
weights the region by where plots happen to be. Rarefy curves can be
brought into spacc with
[`as_spacc()`](https://gillescolling.com/spacc/reference/as_spacc.md).

When `coords` is a `spacc_dist` object, the distance from a point
between the sites is not defined, and `knn` takes the plot-seeded form:
each focal point is a site, drawn with replacement, and the other sites
are ranked by their row of the matrix.

### Nearest-neighbour walk (`nn_walk`)

From the current site \\\pi_k\\, move to the closest unvisited site:

\\ \pi\_{k+1} \\=\\ \arg\min\_{j \\\notin\\ \\\pi_1,\dots,\pi_k\\}
d(\pi_k, j). \\

The reference point changes at every step. The traversal can follow a
chain through local clusters and cross a larger gap once a cluster is
exhausted.

### k-nearest centroid neighbour (`kncn`)

Track the centroid of the visited set and move to the unvisited site
closest to it:

\\ \bar c_k = \frac{1}{k} \sum\_{t=1}^{k} c\_{\pi_t}, \qquad \pi\_{k+1}
= \arg\min\_{j \\\notin\\ \\\pi_1,\dots,\pi_k\\} d(\bar c_k, c_j) . \\

Because the reference point is the centroid of all selected sites rather
than the last one, the visited set grows as a compact footprint. The
centroid is the arithmetic mean of the coordinates, also for longitude
and latitude.

A distance matrix has no centroid. For any point \\c\\ and the centroid
\\\bar c_k\\ of \\c\_{\pi_1}, \dots, c\_{\pi_k}\\ in the plane,

\\ \sum\_{t=1}^{k} \lVert c - c\_{\pi_t} \rVert^2 \\=\\ k \\ \lVert c -
\bar c_k \rVert^2 + \sum\_{t=1}^{k} \lVert c\_{\pi_t} - \bar c_k
\rVert^2 , \\

and the last sum does not depend on \\c\\, so the site nearest the
centroid is the site with the smallest sum of squared distances to the
visited sites. With a `spacc_dist` object `kncn` uses that form,

\\ \pi\_{k+1} = \arg\min\_{j \\\notin\\ \\\pi_1,\dots,\pi_k\\}
\sum\_{t=1}^{k} d(\pi_t, j)^2 , \\

which gives the same orders as the centroid rule for Euclidean distances
and is defined for any matrix.

### Gaussian-weighted walk (`gaussian`)

A probabilistic nearest-neighbour walk. From the current site, draw the
next site at random with probability proportional to a Gaussian kernel
of distance:

\\ \Pr(\pi\_{k+1} = j) \\\propto\\ \exp\\\left( -\frac{d(\pi_k,
j)^2}{2\sigma^2} \right), \qquad j \notin \\\pi_1,\dots,\pi_k\\. \\

Nearby sites are favoured but not guaranteed, so the walk explores a
neighbourhood rather than always taking the single closest site. The
bandwidth \\\sigma\\ sets how sharp the preference is: small \\\sigma\\
approaches `nn_walk`, large \\\sigma\\ approaches `random`. By default
\\\sigma\\ is the median of the non-zero pairwise distances. When every
weight underflows to zero, the walk takes the nearest unvisited site,
the maximum of the weights.

### Directional cone (`cone`)

Draw a random direction \\\theta\\ for the starting site \\s\\. Sites
whose bearing from \\s\\ lies within the half-width `cone_width` of
\\\theta\\ are accumulated first, in order of distance; the remaining
sites follow, also by distance:

\\ \text{in-cone}(j) \iff \bigl\| \angle(c_j - c_s) - \theta \bigr\| \le
\texttt{cone\\width}. \\

The cone models a survey that advances along a bearing, such as a
transect up a valley or along a coastline. The default half-width is
\\\pi/4\\, a 90-degree wedge. With Euclidean distance the direction of a
site is the planar angle of \\c_j - c_s\\. With haversine distance it is
the initial bearing of the great circle from \\s\\ to \\j\\,

\\ \beta = \operatorname{atan2}\bigl(\sin\Delta\lambda \cos\varphi_j,\\
\cos\varphi_s \sin\varphi_j - \sin\varphi_s \cos\varphi_j
\cos\Delta\lambda\bigr), \\

measured clockwise from north, with \\\varphi\\ latitude and
\\\Delta\lambda\\ the difference in longitude. With a `spacc_dist`
object the distances come from the matrix and the directions from the
coordinates stored with it.

### Random order (`random`)

A uniform random permutation of the sites, independent of geography.
This is the classical accumulation curve and the null model the spatial
methods are measured against.

### Collector (`collector`)

The sites in the order they appear in the data, with no randomisation.
It produces a single curve, the collector’s curve of a survey carried
out in that order.

### The orderings side by side

[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md) draws
each ordering, and the `orders` element shows it. The same twenty points
ordered by four rules make the differences visible; colour runs from the
first site visited (dark) to the last (light).

``` r

first_order <- function(method, ...) {
  spacc(toy_species, pts, method = method, n_seeds = 1, progress = FALSE,
        ...)$orders[1, ]
}
orders <- list(
  kNN       = first_order("knn", focal_points = focus),
  nn_walk   = first_order("nn_walk", seed = 1),
  random    = first_order("random", seed = 1),
  collector = first_order("collector")
)
pal <- function(rank) grDevices::hcl.colors(length(rank) + 6, "Greens")[rank]
op <- par(mfrow = c(2, 2), mar = c(2, 2, 2, 1))
for (nm in names(orders)) {
  rank_k <- match(seq_len(nrow(pts)), orders[[nm]])
  plot(pts$x, pts$y, pch = 19, cex = 1.6, col = pal(rank_k),
       xlab = "", ylab = "", main = nm, axes = FALSE, ylim = c(1, 6))
  text(pts$x, pts$y, labels = rank_k, pos = 3, cex = 0.7)
  box()
}
```

![Four panels showing the same twenty points shaded by visiting order
under fixed-focus kNN, a nearest-neighbour walk, random and collector
rules. kNN shades outward from one point, the walk shades along a chain,
random has no pattern, collector follows the row
order.](theory_files/figure-html/method-schematic-1.svg)

``` r

par(op)
```

The `knn` panel expands around one point. The `nn_walk` panel follows
the current site from one neighbour to the next. The `random` panel has
no spatial pattern, and `collector` follows the row order.

## Distance metrics

The rules depend on a distance \\d(i, j)\\ between sites, set by the
`distance` argument.

**Euclidean.** For projected or arbitrary planar coordinates,

\\ d(i,j) = \sqrt{(x_i - x_j)^2 + (y_i - y_j)^2}. \\

**Haversine.** For geographic coordinates given as longitude (`x`) and
latitude (`y`) in degrees, the great-circle distance in kilometres,

\\ d(i,j) = 2R \\\arcsin\\\sqrt{ \sin^2\\\tfrac{\Delta\varphi}{2} +
\cos\varphi_i \cos\varphi_j \\ \sin^2\\\tfrac{\Delta\lambda}{2} }, \\

with \\\varphi\\ latitude, \\\lambda\\ longitude and \\R = 6371\\ km.
Haversine needs no projection step, so longitude-latitude data can be
used directly.

**Spatiotemporal.** When sites are sampled at different times, supply a
`time` vector, and the distance becomes a weighted sum of a spatial and
a temporal term:

\\ d(i,j) = w\_{\text{space}} \\ d\_{\text{space}}(i,j) +
w\_{\text{time}} \\ \|t_i - t_j\|. \\

The weights `w_space` and `w_time` trade geographic against temporal
proximity. With a `spacc_dist` input, \\d\_{\text{space}}\\ is that
matrix. The composite is used like a precomputed matrix (below): every
method that orders sites by distance reads it, `knn` takes sites as
focal points because a point between sites has no time, and `cone` reads
directions from the coordinates and distances from the composite.
`random` and `collector` never read a distance, so `time` is an error
with them. A spatial tree cannot index the composite, so this mode
always uses the exact backend.

**Precomputed.** A `spacc_dist` object from
[`distances()`](https://gillescolling.com/spacc/reference/distances.md)
supplies the matrix directly, and every method takes its distances from
it. `nn_walk` and `gaussian` are defined on pairwise distances as they
stand; `knn`, `kncn` and `cone` use the matrix forms given with each
rule above.

## From theory to implementation

The mathematical objects map onto arguments of
[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md).

| Concept | Argument | Effect |
|----|----|----|
| Ordering rule | `method` | Selects one of the seven rules |
| Distance \\d\\ | `distance` | `"euclidean"` or `"haversine"` |
| Number of focal points \\B\\ | `n_seeds` | Curves in the focal-point band |
| Focal definition | `focal_points`, `focal_domain` | Exact foci or polygonal domain for `knn` |
| Bandwidth \\\sigma\\ | `sigma` | Gaussian kernel width (default: median distance) |
| Cone half-width | `cone_width` | Angular wedge for `cone` (default \\\pi/4\\) |
| Temporal axis | `time`, `w_space`, `w_time` | Switches to the composite distance |
| Fixed ordering | `order` | Supplies \\\pi\\ directly, bypassing `method` |
| Species split | `groups` | One curve per group, same site ordering |
| Spatial support | `support`, `include_halo` | Starting points restricted to core sites |
| Query backend | `backend` | Nearest-neighbour engine for `nn_walk` and `kncn` |

A typical call states the rule, the metric and the number of seeds. The
example data have 120 sites in the unit square and 40 species, each
occurring with high probability within about 0.2 of its own centre.

``` r

coords <- data.frame(x = runif(120), y = runif(120))
species <- sapply(1:40, function(j) {
  cx <- runif(1)
  cy <- runif(1)
  rbinom(120, 1, exp(-20 * ((coords$x - cx)^2 + (coords$y - cy)^2)))
})
sac <- spacc(species, coords, method = "knn", n_seeds = 100,
             progress = FALSE, seed = 42)
sac
#> spacc: 120 sites, 40 species, 100 seeds (knn)
```

Supplying `order` brings an externally computed ordering, for example
one from a sampling design or a different package, into the same band
and plotting methods. Each ordering is treated like a seed, so a matrix
of orderings yields a band.

``` r

ord_mat <- t(replicate(20, sample(nrow(species))))
sac_user <- spacc(species, coords, order = ord_mat, progress = FALSE)
sac_user$n_seeds
#> [1] 20
```

## The two-tier traversal backend

The `nn_walk` and `kncn` traversals issue a nearest-neighbour query at
every step. Two backends answer them, and `backend = "auto"` chooses by
site count. Fixed-focus `knn` computes and sorts the distances from each
focal point directly and uses neither.

**Exact.** Answer each query by a scan over all unvisited sites. For
`nn_walk` the scan reads one row of the full \\n \times n\\ distance
matrix, built once: \\O(n^2)\\ memory and \\O(n)\\ per step, so a full
walk is \\O(n^2)\\. For `kncn` the scan computes the distance from the
centroid to each unvisited site from the coordinates, with \\O(n)\\
memory and the same \\O(n)\\ per step.

**Spatial tree.** Build a spatial index and query it, avoiding the
quadratic matrix. spacc uses a ball tree (Omohundro 1989): the sites are
split recursively into two halves, and each node stores a ball, a centre
site and a radius, that encloses its sites. A ball needs only the
triangle inequality, so the same tree serves Euclidean and great-circle
distance. A query descends towards the query point and skips every node
whose ball lies farther away than the best site found so far.

Each node also counts its unvisited sites, and a visited site is removed
by lowering the counts on its path to the root. A query skips nodes
whose count is zero. For `nn_walk` the query point is the last site
added, at the edge of the visited set. For `kncn` it is the centroid, in
the middle of the visited set; the nodes that lie wholly inside that set
are empty and skipped at once, but the query still works through every
node along the edge of the set, all at about the same distance from the
centroid. The build is \\O(n \log n)\\.

**Moving centroid.** `kncn` therefore does not query the tree. The
centroid of \\k\\ visited sites moves by \\1/(k+1)\\ of its distance to
the site added, so it moves little from one step to the next. Each
unvisited site \\j\\ keeps the distance \\d_j\\ it had from the centroid
when it was last evaluated, at which time the centroid had travelled a
path of length \\P_j\\. If the centroid has travelled \\P\\ by now, the
triangle inequality gives a current distance of at least \\d_j - (P -
P_j)\\. The sites wait in a heap ordered by \\d_j + P_j\\. A step
evaluates sites from the top of the heap until the best distance found
is below every remaining bound, so it returns the site an exhaustive
scan would return; at 50,000 uniformly scattered sites it evaluates
about 15 per step.

| Backend | Distance | Memory | Selected when |
|----|----|----|----|
| Exact | any | \\O(n^2)\\ for `nn_walk`, \\O(n)\\ for `kncn` | \\n \le 500\\ (auto), or a supplied matrix |
| Ball tree (`nn_walk`), centroid heap (`kncn`) | Euclidean or haversine | \\O(n)\\ | \\n \> 500\\ (auto) |

Run times of both backends are measured in [Running on many
sites](https://gillescolling.com/spacc/articles/large-data.md).

The two backends compute the same ordering rule and break ties in
distance by the lower site index, so they return the same orders; only
the speed differs.

``` r

e <- spacc(species, coords, method = "nn_walk", backend = "exact",
           n_seeds = 30, progress = FALSE, seed = 7)
k <- spacc(species, coords, method = "nn_walk", backend = "kdtree",
           n_seeds = 30, progress = FALSE, seed = 7)
identical(e$curves, k$curves)
#> [1] TRUE
```

The `gaussian` method always reads a distance matrix, and `cone` sorts
the distances from each starting site. A supplied `spacc_dist` object
and the spatiotemporal composite both take the exact backend.

## Focal points and uncertainty

A single spatial curve is one realisation.
[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md) repeats
the expansion from `n_seeds` focal points or starting sites and reads
the spread from the resulting band. Each ordering is independent, so
[RcppParallel](https://rcppcore.github.io/RcppParallel/) spreads them
over threads, and the quantiles at each step are taken after all curves
finish.

``` r

plot(sac)
```

![A spatial accumulation curve with a shaded band. The mean curve rises
and saturates; the band is widest in the early part of the curve, where
the choice of starting point matters
most.](theory_files/figure-html/seed-band-1.svg)

The band is widest early and narrows as the curves converge on the
shared endpoint: early focal locations rank different local communities
first, and the curves converge as most sites enter each ordering. More
focal points estimate this spatial distribution more precisely. The
chunk below draws the band twice from 20, 50 and 300 seeds, each time
with a different random seed, and reports the width of the band at step
10.

``` r

band_width <- function(n, s) {
  b <- spacc(species, coords, n_seeds = n, progress = FALSE, seed = s)
  unname(diff(quantile(b$curves[, 10], c(0.025, 0.975))))
}
sapply(c(seeds_20 = 20, seeds_50 = 50, seeds_300 = 300),
       function(n) c(run1 = band_width(n, 1), run2 = band_width(n, 2)))
#>      seeds_20 seeds_50 seeds_300
#> run1    9.575    7.550        11
#> run2   10.525    7.775        11
```

The two runs with 300 seeds agree. With 20 and 50 seeds the widths
differ between runs and fall short of the 300-seed width, because the
2.5% and 97.5% quantiles of so few curves are set by the two or three
most extreme ones. As a rule of thumb, at least 30 seeds give a usable
band, and 50 to 100 are worth it when the coefficient of variation at
the midpoint reported by
[`summary()`](https://rdrr.io/r/base/summary.html) exceeds about 20%.
With fewer than 20 seeds the 2.5% and 97.5% quantiles rest on too few
curves to be stable.

## Relationship to random-order curves

The classical accumulation curve of
[`vegan::specaccum()`](https://vegandevs.github.io/vegan/reference/specaccum.html)
adds sites in random or collector order and averages over permutations.
spacc reproduces that curve with `method = "random"` or
`method = "collector"` and adds the spatial methods, so the two can be
read against each other.
[`compare()`](https://gillescolling.com/spacc/reference/compare.md)
tests the gap between any two curves by permutation, bootstrap or area
under the curve; [Comparing curves between groups and
regions](https://gillescolling.com/spacc/articles/comparing-curves.md)
covers it.

The example data above have patchy species ranges, so the spatial and
the random curve separate:

``` r

sp <- spacc(species, coords, method = "knn",    n_seeds = 100,
            progress = FALSE, seed = 3)
rd <- spacc(species, coords, method = "random", n_seeds = 100,
            progress = FALSE, seed = 3)
plot(compare(sp, rd, n_perm = 199))
```

![Two accumulation curves on the same axes: the random-order curve rises
faster and the spatial kNN curve lags behind
it.](theory_files/figure-html/compare-random-1.svg)

When species are aggregated, the spatial curve lags the random curve:
neighbouring sites share species, so spreading outward discovers them
more slowly than mixing distant communities at every step. The size of
the gap measures spatial turnover. A spatial curve that tracks the
random one indicates a community with little spatial structure; a curve
that lags far behind indicates strong distance decay in composition
(Nekola & White 1999). An existing
[`vegan::specaccum()`](https://vegandevs.github.io/vegan/reference/specaccum.html)
result can be imported with
[`as_spacc()`](https://gillescolling.com/spacc/reference/as_spacc.md) to
use the same plotting and comparison methods.

## From curves to other diversity measures

The ordering rule fixes the sequence of sites; the other accumulation
functions reuse the same orderings and change the quantity accumulated
at each step.

- [`spaccHill()`](https://gillescolling.com/spacc/reference/spaccHill.md)
  accumulates Hill numbers of order \\q = 0, 1, 2\\ (richness, the
  exponential of Shannon entropy, the inverse Simpson index), counting
  effective species instead of raw species (Chao et al. 2014).
- [`spaccBeta()`](https://gillescolling.com/spacc/reference/spaccBeta.md)
  accumulates beta diversity and partitions it into turnover and
  nestedness.
- [`spaccCoverage()`](https://gillescolling.com/spacc/reference/spaccCoverage.md)
  tracks sample coverage, so curves can be standardised to a common
  completeness rather than a common site count.
- [`spaccPhylo()`](https://gillescolling.com/spacc/reference/spaccPhylo.md)
  and
  [`spaccFunc()`](https://gillescolling.com/spacc/reference/spaccFunc.md)
  accumulate phylogenetic and functional diversity along the same
  ordering.

Choosing `method` and `distance` configures the ordering once, and every
diversity measure inherits it. [Accumulating Hill numbers and
partitioning
diversity](https://gillescolling.com/spacc/articles/hill-numbers.md),
[Accumulating beta
diversity](https://gillescolling.com/spacc/articles/beta-diversity.md),
[Standardising by sample
coverage](https://gillescolling.com/spacc/articles/coverage.md) and
[Accumulating phylogenetic and functional
diversity](https://gillescolling.com/spacc/articles/phylo-functional.md)
cover each measure.

## Design notes

**Why several ordering rules?** Each rule represents a sampling model.
Fixed-focus `knn` represents spatially constrained rarefaction, `kncn`
centroid-based compact expansion, `nn_walk` a nearest-neighbour
traversal, and `cone` directional accumulation.

**Why percentile bands instead of a parametric interval?** The
uncertainty in a spatial curve is dominated by where the survey starts,
which has no closed-form distribution. Resampling the starting point and
reading off empirical quantiles measures that variability directly,
without assuming the curve follows a particular family.

**Why reduce abundance to presence-absence?** A species accumulation
curve counts first appearances. Whether a species has one individual or
a thousand at a site does not change whether it is new to the running
total, so the accumulation core works on presence-absence.
Abundance-aware questions are answered by the Hill and coverage
extensions, which keep the counts.

**Why a hard backend switch at 500 sites?** Below a few hundred sites
the scan over all unvisited sites is as fast as the tree or faster;
above that the per-query scan, and for `nn_walk` the memory of the
matrix, grow faster than a tree’s lookup. The threshold is a default
that `backend` overrides when a particular dataset or benchmark calls
for it.

## References

Arrhenius, O. (1921). Species and area. *Journal of Ecology*, 9, 95-99.

Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H.,
Colwell, R. K., & Ellison, A. M. (2014). Rarefaction and extrapolation
with Hill numbers: a framework for sampling and estimation in species
diversity studies. *Ecological Monographs*, 84, 45-67.
[doi:10.1890/13-0133.1](https://doi.org/10.1890/13-0133.1)

Chiarucci, A., Bacaro, G., Rocchini, D., Ricotta, C., Palmer, M. W., &
Scheiner, S. M. (2009). Spatially constrained rarefaction: incorporating
the autocorrelated structure of biological communities into sample-based
rarefaction. *Community Ecology*, 10, 209-214.

Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X.,
Chazdon, R. L., & Longino, J. T. (2012). Models and estimators linking
individual-based and sample-based rarefaction, extrapolation and
comparison of assemblages. *Journal of Plant Ecology*, 5, 3-21.

Gotelli, N. J., & Colwell, R. K. (2001). Quantifying biodiversity:
procedures and pitfalls in the measurement and comparison of species
richness. *Ecology Letters*, 4, 379-391.

Nekola, J. C., & White, P. S. (1999). The distance decay of similarity
in biogeography and ecology. *Journal of Biogeography*, 26, 867-878.

Omohundro, S. M. (1989). *Five balltree construction algorithms*.
Technical Report 89-063, International Computer Science Institute,
Berkeley.

Scheiner, S. M. (2003). Six types of species-area curves. *Global
Ecology and Biogeography*, 12, 441-447.

Thouverai, E., Pavoine, S., Tordoni, E., Chiarucci, A., Ricotta, C.,
Rocchini, D., & Bacaro, G. (2026). Rarefy: an R package for the
calculation of taxonomic, functional and phylogenetic sample-based
spatially explicit rarefaction curves. *Ecological Informatics*, 103803.
[doi:10.1016/j.ecoinf.2026.103803](https://doi.org/10.1016/j.ecoinf.2026.103803)

Ugland, K. I., Gray, J. S., & Ellingsen, K. E. (2003). The
species-accumulation curve and estimation of species richness. *Journal
of Animal Ecology*, 72, 888-897.
[doi:10.1046/j.1365-2656.2003.00748.x](https://doi.org/10.1046/j.1365-2656.2003.00748.x)
