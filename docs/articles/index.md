# Articles

### Building curves

- [Preparing site-by-species
  data](https://gillescolling.com/spacc/articles/data-preparation.md):

  The input structures spacc() accepts, how to build them from
  long-format occurrence records with a keyed reshape, abundance against
  incidence, grouped inputs, and the errors malformed input gives.

- [Choosing an accumulation
  order](https://gillescolling.com/spacc/articles/accumulation-orders.md):

  Run the seven ordering rules of spacc() and user-supplied orders on
  one dataset, compare the curves and the routes they take, and choose a
  rule for a sampling question.

- [Comparing curves between groups and
  regions](https://gillescolling.com/spacc/articles/comparing-curves.md):

  Test two accumulation curves with compare(), split one survey into
  species groups along shared orders, run one curve per region with
  support, and combine result objects with c().

- [Running on many
  sites](https://gillescolling.com/spacc/articles/large-data.md):

  Choose the nearest-neighbour backend, decide when to precompute
  distances, and set the number of threads for surveys with thousands of
  sites, with run times measured on one machine.

### Diversity

- [Accumulating Hill numbers and partitioning
  diversity](https://gillescolling.com/spacc/articles/hill-numbers.md):

  Track richness, Shannon and Simpson diversity as sites are added,
  split regional diversity into local and turnover parts, and read
  dominance from diversity profiles.

- [Accumulating beta
  diversity](https://gillescolling.com/spacc/articles/beta-diversity.md):

  Split the change in composition along an accumulation curve into
  turnover and nestedness, count effectively distinct communities with
  Hill numbers, and repeat the partition in trait space or on a
  phylogeny.

- [Accumulating phylogenetic and functional
  diversity](https://gillescolling.com/spacc/articles/phylo-functional.md):

  Track phylogenetic and trait diversity of the accumulated community,
  Rao’s quadratic entropy, redundancy relative to species counts, and
  the diversity of interaction networks along spatial orders.

### Effort and completeness

- [Rarefying to equal
  effort](https://gillescolling.com/spacc/articles/rarefaction.md):

  Rarefy richness and Hill numbers to a common number of individuals or
  sites, analytically or by thinning spatially redundant sites.

- [Standardising by sample
  coverage](https://gillescolling.com/spacc/articles/coverage.md):

  Track sample coverage along a spatial accumulation and compare
  richness and Hill numbers at equal completeness, interpolated or
  extrapolated.

- [Estimating total
  richness](https://gillescolling.com/spacc/articles/richness-estimators.md):

  Estimate the number of species including the undetected ones with the
  Chao, ACE, jackknife, bootstrap and accumulation rate curve
  estimators, and profile sample completeness across Hill orders.

- [Extrapolating curves and predicting
  richness](https://gillescolling.com/spacc/articles/extrapolation.md):

  Fit asymptotic models to an accumulation curve, compare them by AIC,
  read off total richness with an interval, and predict richness at more
  sites or a larger area.

### Spatial patterns

- [Measuring distance decay and zeta
  diversity](https://gillescolling.com/spacc/articles/turnover.md):

  Fit pairwise dissimilarity against distance, count the species gained
  around focal points as the radius grows, and follow how the number of
  shared species falls as more sites are compared.

- [Testing turnover against null
  models](https://gillescolling.com/spacc/articles/null-models.md):

  Compare an observed accumulation curve with curves from randomised
  communities, read the standardised effect size along the curve, and
  see how the choice of null model changes the result.

- [Relating diversity to
  area](https://gillescolling.com/spacc/articles/area-relationships.md):

  Track endemic species as the sampled area grows, fit the
  diversity-area relationship, and separate the effects of fragmentation
  and survey effort from the effect of area.

- [Mapping per-site metrics and
  wavefronts](https://gillescolling.com/spacc/articles/site-maps.md):

  Run an accumulation from every site to map where species accumulate
  fastest, export the values to sf, and follow richness along an
  expanding radius.

- [Partitioning spatial
  structure](https://gillescolling.com/spacc/articles/spatial-structure.md):

  Build Moran eigenvector maps from site coordinates and split the
  variance of a per-site diversity metric into a spatial share and a
  residual, scale by scale.

### Background

- [How spatial accumulation
  works](https://gillescolling.com/spacc/articles/theory.md):

  The definitions behind spacc: the accumulation curve as a function of
  a site ordering, the seven ordering rules as formulas, the distance
  metrics, the nearest-neighbour backends, and how the spatial curve
  relates to the random-order one.
