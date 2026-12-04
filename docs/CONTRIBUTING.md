# Contributing to spacc

## Code of conduct

Participation in this project follows
[CODE_OF_CONDUCT.md](https://gillescolling.com/spacc/CODE_OF_CONDUCT.md).

## Setup

Clone the repository and install the development dependencies from R:

``` r

pak::pak(c("devtools", "testthat", "rcmdcheck", "roxygen2"))
devtools::install_deps(dependencies = TRUE)
```

## Testing

Run the test suite and package check before opening a pull request:

``` r

devtools::test()
devtools::check()
```

Changes to statistical methods need tests against independently
calculated reference values. Changes to estimators need
parameter-recovery or interval- coverage tests using simulated data with
known truth.

## Documentation

Document exported functions with roxygen2 and regenerate the package
files:

``` r

devtools::document()
```

Update the relevant vignette and `NEWS.md` when behavior visible to
users changes.

## Project organization

- `R/` contains the R interface and S3 methods.
- `src/` contains the compiled accumulation kernels.
- `tests/testthat/` contains unit, reference, recovery, and coverage
  tests.
- `vignettes/` contains worked documentation.
- `paper/` contains the manuscript and its figures.

## Adding an ordering rule

Every accumulation method is a rule for ordering sites, and every
accumulation function works on the matrix of orders it produces. A new
built-in rule needs three changes:

1.  Write the order generator in `src/core/accumulation_core.h`: a
    function that fills one order (a permutation of the sites) given a
    starting point. Read distances through the accessors (`SiteDistance`
    for coordinates, `DistanceRows` for a supplied matrix), so the rule
    works for both.
2.  Export it from `src/orders.cpp` through the `OrderWorker` template,
    which runs it in parallel over starting points, and add the new
    wrapper to
    [`utils::globalVariables()`](https://rdrr.io/r/utils/globalVariables.html)
    in `R/zzz.R`.
3.  Add its branch to `.accumulation_orders()` in `R/spatial-orders.R`.

Then run
[`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html),
[`devtools::document()`](https://devtools.r-lib.org/reference/document.html)
and the tests. Every accumulation function accepts the new method
without further changes.

## Adding a quantity

A quantity that needs no compiled code is an R function of the pooled
community, passed to
[`spaccDiversity()`](https://gillescolling.com/spacc/reference/spaccDiversity.md).
A compiled quantity is one struct with `scratch()` and `at_step()`
methods, run by `OrderMetricWorker` (`src/parallel_utils.h`), plus one
export. `at_step()` receives the nonzero entries of the site just added,
so each update costs the number of species in that site.

## Pull requests

1.  Create a focused branch.
2.  Add the implementation and tests in the same change.
3.  Run
    [`devtools::test()`](https://devtools.r-lib.org/reference/test.html)
    and
    [`devtools::check()`](https://devtools.r-lib.org/reference/check.html).
4.  Regenerate documentation when public interfaces change.
5.  Describe the behavior change and the evidence supporting it.

Contributions are licensed under the project license when merged.
