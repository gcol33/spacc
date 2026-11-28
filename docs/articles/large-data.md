# Running on many sites

On a few hundred sites every accumulation rule runs in a fraction of a
second. On thousands of sites the run time and memory depend on three
choices: the backend that answers nearest-neighbour queries, whether a
distance matrix is precomputed, and the number of threads. This article
measures each choice on simulated surveys of 2,000 to 20,000 sites and
ends with settings for large runs. Installation is in [Get
started](https://gillescolling.com/spacc/spacc.md); the rules themselves
are described in [Choosing an accumulation
order](https://gillescolling.com/spacc/articles/accumulation-orders.md).

1.  **Check** which backend
    [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md)
    picks.

2.  **Time** the backends at increasing site counts.

3.  **Decide** whether a precomputed distance matrix helps.

4.  **Set** the number of threads.

``` r

library(spacc)
```

## Simulated surveys

The timings use surveys of `n` sites at random positions in a 100 by 100
square, with 200 species each present at a site with probability 0.05.
Run time depends on the number of sites, seeds and threads, and hardly
on the species pattern, so random presences are enough here.

``` r

sim_survey <- function(n, n_species = 200) {
  set.seed(n)
  list(coords = data.frame(x = runif(n, 0, 100), y = runif(n, 0, 100)),
       species = matrix(rbinom(n * n_species, 1, 0.05), n, n_species))
}
timed <- function(expr) unname(system.time(expr)["elapsed"])
```

The run times below were measured on the machine that built this page,
an Intel Core i9-14900K with 32 threads and 64 GB of memory, running
Windows and R 4.6.1. On another machine the absolute times change; the
ratios between backends are the part to read.

## Which backend spacc() picks

The rules `nn_walk` and `kncn` repeatedly ask which unvisited site is
nearest to a point. With `backend = "auto"`, the default,
[`spacc()`](https://gillescolling.com/spacc/reference/spacc.md) answers
these queries from a full distance matrix (the exact backend) for up to
500 sites and from a spatial tree above 500: a k-d tree for Euclidean
distances, a ball tree for haversine distances. The `backend` element of
the result records the choice.

``` r

small <- sim_survey(400)
large <- sim_survey(2000)
c(n400 = spacc(small$species, small$coords, method = "nn_walk",
               n_seeds = 10, progress = FALSE)$backend,
  n2000 = spacc(large$species, large$coords, method = "nn_walk",
                n_seeds = 10, progress = FALSE)$backend)
#>     n400    n2000 
#>  "exact" "kdtree"
```

The rule `knn` sorts the sites by distance from each focal point and
needs neither a matrix nor a tree; its backend reads `fixed_focus`.
`gaussian` always uses the distance matrix, and `cone`, `random` and
`collector` use neither.

Both backends follow the same rule, so they give the same orders up to
sites at exactly equal distance. With the same seed the orders here are
identical:

``` r

e <- spacc(large$species, large$coords, method = "nn_walk",
           backend = "exact", n_seeds = 20, seed = 1, progress = FALSE)
k <- spacc(large$species, large$coords, method = "nn_walk",
           backend = "kdtree", n_seeds = 20, seed = 1, progress = FALSE)
identical(e$orders, k$orders)
#> [1] TRUE
```

## Run times by backend

The chunk below times 50 seeds of each rule and backend at 2,000 and
5,000 sites, using all threads.

``` r

grid <- expand.grid(method = c("knn", "kncn", "nn_walk"),
                    backend = c("exact", "kdtree"), n = c(2000, 5000),
                    stringsAsFactors = FALSE)
grid <- grid[!(grid$method == "knn" & grid$backend == "kdtree"), ]
grid$seconds <- NA_real_
for (i in seq_len(nrow(grid))) {
  d <- sim_survey(grid$n[i])
  grid$seconds[i] <- timed(spacc(d$species, d$coords,
    method = grid$method[i], backend = grid$backend[i],
    n_seeds = 50, progress = FALSE))
}
```

| Method  | Backend     | 2,000 sites (s) | 5,000 sites (s) |
|:--------|:------------|----------------:|----------------:|
| knn     | fixed focus |            0.01 |            0.03 |
| kncn    | exact       |            0.03 |            0.11 |
| nn_walk | exact       |            0.06 |            0.75 |
| kncn    | kdtree      |            2.20 |           36.86 |
| nn_walk | kdtree      |            0.03 |            0.04 |

For `nn_walk` the tree is the faster backend, and the gap grows with the
number of sites, because the exact backend scans a full row of the
matrix at every step. For `kncn` the order is reversed: the exact
backend, which computes distances to the centroid from the coordinates
without a matrix, is faster at every size measured, by a factor of
several hundred at 5,000 sites on this machine. Since `auto` picks the
tree above 500 sites, pass `backend = "exact"` for `kncn` on large
surveys. `knn` is the fastest rule throughout.

At 20,000 sites the exact backend of `nn_walk` needs a matrix of 20,000
by 20,000 values, 3.2 GB, so it is left out here. The other fast paths:

``` r

big <- sim_survey(20000)
c(knn = timed(spacc(big$species, big$coords, method = "knn",
                    n_seeds = 50, progress = FALSE)),
  kncn_exact = timed(spacc(big$species, big$coords, method = "kncn",
                           backend = "exact", n_seeds = 50,
                           progress = FALSE)),
  nn_walk_tree = timed(spacc(big$species, big$coords, method = "nn_walk",
                             backend = "kdtree", n_seeds = 50,
                             progress = FALSE)))
#>          knn   kncn_exact nn_walk_tree 
#>         0.05         2.11         0.39
```

## Precomputing distances

[`distances()`](https://gillescolling.com/spacc/reference/distances.md)
computes the matrix once and returns a `spacc_dist` object that every
accumulation function accepts in place of coordinates. Its size grows
with the square of the number of sites: 8 bytes per pair.

``` r

d5 <- sim_survey(5000)
build_time <- timed(dm <- distances(d5$coords))
c(seconds = build_time, megabytes = round(object.size(dm) / 1e6))
#>   seconds megabytes 
#>      0.15    200.00
```

The matrix is used by `nn_walk` and `gaussian`; `knn`, `kncn` and `cone`
compute their orders from the coordinates stored in the object. A
supplied matrix always takes the exact backend, so for `nn_walk` above a
few thousand sites it is slower than the tree the coordinates would get:

``` r

c(matrix = timed(spacc(d5$species, dm, method = "nn_walk", n_seeds = 50,
                       progress = FALSE)),
  coords_tree = timed(spacc(d5$species, d5$coords, method = "nn_walk",
                            n_seeds = 50, progress = FALSE)))
#>      matrix coords_tree 
#>        0.66        0.05
```

What precomputing saves is the matrix build, which `gaussian` and the
exact backend of `nn_walk` otherwise repeat at every call; at 5,000
sites that build is the time printed above. `gaussian` itself scans all
unvisited sites at every step, draws from R’s random number generator
and runs on one thread:

``` r

d2 <- sim_survey(2000)
dm2 <- distances(d2$coords)
c(coords = timed(spacc(d2$species, d2$coords, method = "gaussian",
                       n_seeds = 50, progress = FALSE)),
  matrix = timed(spacc(d2$species, dm2, method = "gaussian",
                       n_seeds = 50, progress = FALSE)))
#> coords matrix 
#>  12.15  10.89
```

The two times agree: at 2,000 sites the matrix build is a small part of
a `gaussian` run. A precomputed matrix is also the way to bring in
distances that are not Euclidean or haversine, through the `fun`
argument of
[`distances()`](https://gillescolling.com/spacc/reference/distances.md)
or from an `sf` layer in longitude and latitude, which gives geodesic
distances in metres; of the ordering rules, only `nn_walk` and
`gaussian` read them.

## Threads

The seeds run independently, so they are spread over threads.
`n_cores = 1` (or `parallel = FALSE`) runs them one after another. Any
larger `n_cores` runs them on the
[RcppParallel](https://rcppcore.github.io/RcppParallel/) thread pool,
which uses all threads unless it is limited with
`RcppParallel::setThreadOptions(numThreads = ...)`. The default is
`detectCores() - 1`, which therefore uses the full pool.

``` r

th <- c(1, 4, 16)
secs <- sapply(th, function(t) {
  RcppParallel::setThreadOptions(numThreads = t)
  timed(spacc(d5$species, d5$coords, method = "nn_walk",
              backend = "exact", n_seeds = 64, n_cores = 2,
              progress = FALSE))
})
RcppParallel::setThreadOptions(numThreads = "auto")
setNames(round(secs, 2), paste(th, "threads"))
#>  1 threads  4 threads 16 threads 
#>       7.83       2.33       1.00
```

The run time falls with the number of threads, though by less than the
thread count. On a shared machine, limit the pool before a large run so
that other jobs keep their cores.

## Settings for large surveys

For surveys of thousands of sites, measured on the machine above:

- `knn` (fixed focus) needs no matrix and was the fastest rule at every
  size, under a tenth of a second for 50 seeds on 20,000 sites.
- `nn_walk` keeps `backend = "auto"`, which picks the tree above 500
  sites; do not pass a `spacc_dist` object for it on large surveys.
- `kncn` needs `backend = "exact"`, which uses no matrix and took about
  2 seconds for 50 seeds on 20,000 sites.
- `gaussian` holds the full matrix in memory and runs on one thread; its
  run time at 2,000 sites is in [Precomputing
  distances](#precomputing-distances).
- Each seed is an independent order, so the run time grows in proportion
  to `n_seeds`; the seed count needed for a stable band is discussed in
  [How spatial accumulation
  works](https://gillescolling.com/spacc/articles/theory.html#focal-points-and-uncertainty).
