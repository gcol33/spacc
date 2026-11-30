# Package index

## Building accumulation curves

Order the sites in space, at random, as in the data or as supplied, and
count species along each order, with distances computed once for reuse.
See [Choosing an accumulation
order](https://gillescolling.com/spacc/articles/accumulation-orders.md)
and [Running on many
sites](https://gillescolling.com/spacc/articles/large-data.md).

- [`spacc()`](https://gillescolling.com/spacc/reference/spacc.md) :
  Build species accumulation curves
- [`distances()`](https://gillescolling.com/spacc/reference/distances.md)
  : Compute a distance matrix between sites
- [`plot(`*`<spacc>`*`)`](https://gillescolling.com/spacc/reference/plot.spacc.md)
  : Plot spatial accumulation curves
- [`autoplot(`*`<spacc>`*`)`](https://gillescolling.com/spacc/reference/autoplot.spacc.md)
  : Plot spacc objects with ggplot2 autoplot()

## Comparing and combining curves

Test two curves against each other, merge curves into one grouped
object, and bring in curves computed elsewhere, such as by vegan. See
[Comparing curves between groups and
regions](https://gillescolling.com/spacc/articles/comparing-curves.md).

- [`compare()`](https://gillescolling.com/spacc/reference/compare.md) :
  Compare two accumulation curves
- [`c(`*`<spacc>`*`)`](https://gillescolling.com/spacc/reference/c.spacc.md)
  : Combine spacc objects
- [`c(`*`<spacc_hill>`*`)`](https://gillescolling.com/spacc/reference/c.spacc_hill.md)
  : Combine spacc_hill objects
- [`c(`*`<spacc_beta>`*`)`](https://gillescolling.com/spacc/reference/c.spacc_beta.md)
  : Combine spacc_beta objects
- [`c(`*`<spacc_coverage>`*`)`](https://gillescolling.com/spacc/reference/c.spacc_coverage.md)
  : Combine spacc_coverage objects
- [`as_spacc()`](https://gillescolling.com/spacc/reference/as_spacc.md)
  : Convert an accumulation curve from another package to a spacc object

## Hill numbers and diversity partitions

Accumulate Hill numbers along the spatial order and split diversity into
alpha, beta and gamma components. See [Accumulating Hill numbers and
partitioning
diversity](https://gillescolling.com/spacc/articles/hill-numbers.md).

- [`spaccHill()`](https://gillescolling.com/spacc/reference/spaccHill.md)
  : Accumulate Hill numbers along a spatial order
- [`spaccHillBeta()`](https://gillescolling.com/spacc/reference/spaccHillBeta.md)
  : Partition accumulated Hill numbers into alpha, beta and gamma
- [`alphaDiversity()`](https://gillescolling.com/spacc/reference/alphaDiversity.md)
  : Compute alpha diversity per site
- [`gammaDiversity()`](https://gillescolling.com/spacc/reference/gammaDiversity.md)
  : Compute regional (gamma) diversity
- [`diversityPartition()`](https://gillescolling.com/spacc/reference/diversityPartition.md)
  : Partition diversity into alpha, beta and gamma components
- [`diversityProfile()`](https://gillescolling.com/spacc/reference/diversityProfile.md)
  : Compute a diversity profile across orders q
- [`evenness()`](https://gillescolling.com/spacc/reference/evenness.md)
  : Compute evenness profiles across sites

## Beta diversity

Accumulate multisite beta diversity and its turnover and nestedness
parts. See [Accumulating beta
diversity](https://gillescolling.com/spacc/articles/beta-diversity.md).

- [`spaccBeta()`](https://gillescolling.com/spacc/reference/spaccBeta.md)
  : Accumulate beta diversity along a spatial order

## Phylogenetic, functional and custom diversity

Accumulate phylogenetic, functional and interaction diversity, their
redundancy, or any metric you supply. See [Accumulating phylogenetic and
functional
diversity](https://gillescolling.com/spacc/articles/phylo-functional.md).

- [`spaccPhylo()`](https://gillescolling.com/spacc/reference/spaccPhylo.md)
  : Accumulate phylogenetic diversity along a spatial order
- [`spaccFunc()`](https://gillescolling.com/spacc/reference/spaccFunc.md)
  : Accumulate functional diversity along a spatial order
- [`spaccRedundancy()`](https://gillescolling.com/spacc/reference/spaccRedundancy.md)
  : Accumulate phylogenetic or functional redundancy along a spatial
  order
- [`spaccNetwork()`](https://gillescolling.com/spacc/reference/spaccNetwork.md)
  : Accumulate interaction diversity along a spatial order
- [`spaccDiversity()`](https://gillescolling.com/spacc/reference/spaccDiversity.md)
  : Accumulate a custom diversity metric along a spatial order

## Rarefaction and expected curves

Rarefy to equal numbers of individuals or sites, and compute expected
curves from closed formulas instead of repeated orders. See [Rarefying
to equal
effort](https://gillescolling.com/spacc/articles/rarefaction.md).

- [`rarefy()`](https://gillescolling.com/spacc/reference/rarefy.md) :
  Rarefy Hill numbers by individuals
- [`analytical`](https://gillescolling.com/spacc/reference/analytical.md)
  : Compute expected accumulation curves analytically
- [`coleman()`](https://gillescolling.com/spacc/reference/coleman.md) :
  Compute the Coleman expected accumulation curve
- [`mao_tau()`](https://gillescolling.com/spacc/reference/mao_tau.md) :
  Compute the exact (Mao Tau) expected accumulation curve
- [`collector()`](https://gillescolling.com/spacc/reference/collector.md)
  : Compute the collector's curve in data order
- [`spatialRarefaction()`](https://gillescolling.com/spacc/reference/spatialRarefaction.md)
  : Rarefy with distance-weighted site sampling

## Sample coverage and completeness

Track sample coverage along the accumulation and compare diversity at
equal coverage. See [Standardising by sample
coverage](https://gillescolling.com/spacc/articles/coverage.md).

- [`spaccCoverage()`](https://gillescolling.com/spacc/reference/spaccCoverage.md)
  : Accumulate species with sample coverage tracking
- [`spaccHillCoverage()`](https://gillescolling.com/spacc/reference/spaccHillCoverage.md)
  : Accumulate Hill numbers at standardized coverage
- [`interpolateCoverage()`](https://gillescolling.com/spacc/reference/interpolateCoverage.md)
  : Interpolate richness at target coverage levels
- [`extrapolateCoverage()`](https://gillescolling.com/spacc/reference/extrapolateCoverage.md)
  : Extrapolate diversity beyond observed coverage
- [`completenessProfile()`](https://gillescolling.com/spacc/reference/completenessProfile.md)
  : Compute a sample completeness profile across diversity orders

## Richness estimators

Estimate the total number of species, including those not yet seen, from
abundance or incidence counts. See [Estimating total
richness](https://gillescolling.com/spacc/articles/richness-estimators.md).

- [`chao1()`](https://gillescolling.com/spacc/reference/chao1.md) :
  Estimate richness with Chao1
- [`chao2()`](https://gillescolling.com/spacc/reference/chao2.md) :
  Estimate richness with Chao2
- [`iChao1()`](https://gillescolling.com/spacc/reference/iChao1.md) :
  Estimate richness with the improved Chao1 (iChao1)
- [`iChao2()`](https://gillescolling.com/spacc/reference/iChao2.md) :
  Estimate richness with the improved Chao2 (iChao2)
- [`ace()`](https://gillescolling.com/spacc/reference/ace.md) : Estimate
  richness with the abundance-based coverage estimator (ACE)
- [`jackknife()`](https://gillescolling.com/spacc/reference/jackknife.md)
  : Estimate richness with the jackknife
- [`bootstrap_richness()`](https://gillescolling.com/spacc/reference/bootstrap_richness.md)
  : Estimate richness with the bootstrap estimator
- [`arc()`](https://gillescolling.com/spacc/reference/arc.md) : Estimate
  richness from the accumulation rate curve (ARC)

## Extrapolating curves

Fit asymptotic models to a curve, compare them, and predict richness at
other efforts or larger areas. See [Extrapolating curves and predicting
richness](https://gillescolling.com/spacc/articles/extrapolation.md).

- [`extrapolate()`](https://gillescolling.com/spacc/reference/extrapolate.md)
  : Extrapolate total species richness
- [`compareModels()`](https://gillescolling.com/spacc/reference/compareModels.md)
  : Compare asymptotic accumulation models
- [`confint(`*`<spacc_fit>`*`)`](https://gillescolling.com/spacc/reference/confint.spacc_fit.md)
  : Compute a confidence interval for an extrapolated asymptote
- [`predict(`*`<spacc_fit>`*`)`](https://gillescolling.com/spacc/reference/predict.spacc_fit.md)
  : Predict richness at a given sampling effort
- [`predict(`*`<spacc>`*`)`](https://gillescolling.com/spacc/reference/predict.spacc.md)
  : Predict richness from an empirical accumulation curve
- [`extrapolateArea()`](https://gillescolling.com/spacc/reference/extrapolateArea.md)
  : Extrapolate richness to a larger area (Ugland T-S curve)
- [`predict(`*`<spacc_area>`*`)`](https://gillescolling.com/spacc/reference/predict.spacc_area.md)
  : Predict richness at a given area

## Distance decay, zeta diversity and null models

Measure how similarity falls with distance and how many species groups
of sites share, and test observed values against randomised communities.
See [Measuring distance decay and zeta
diversity](https://gillescolling.com/spacc/articles/turnover.md) and
[Testing turnover against null
models](https://gillescolling.com/spacc/articles/null-models.md).

- [`distanceDecay()`](https://gillescolling.com/spacc/reference/distanceDecay.md)
  : Count species within growing distances of focal points
- [`betaDecay()`](https://gillescolling.com/spacc/reference/betaDecay.md)
  : Fit distance-decay models to pairwise beta dissimilarity
- [`zetaDiversity()`](https://gillescolling.com/spacc/reference/zetaDiversity.md)
  : Compute zeta diversity across orders k
- [`ses()`](https://gillescolling.com/spacc/reference/ses.md) : Compute
  standardized effect sizes (SES) against null models

## Diversity-area relationships and endemism

Relate diversity to cumulative area, correct for sampling effort and
fragmentation, and count endemic species. See [Relating diversity to
area](https://gillescolling.com/spacc/articles/area-relationships.md).

- [`dar()`](https://gillescolling.com/spacc/reference/dar.md) : Relate
  diversity to cumulative area (DAR)
- [`sesars()`](https://gillescolling.com/spacc/reference/sesars.md) :
  Fit the sampling-effort species-area relationship (SESARS)
- [`sfar()`](https://gillescolling.com/spacc/reference/sfar.md) : Fit
  the species-fragmented area relationship (SFAR)
- [`spaccEndemism()`](https://gillescolling.com/spacc/reference/spaccEndemism.md)
  : Accumulate endemic species along a spatial order

## Per-site maps and wavefronts

Compute a value for every site as starting point, export it to sf, and
accumulate within growing radii. See [Mapping per-site metrics and
wavefronts](https://gillescolling.com/spacc/articles/site-maps.md).

- [`spaccMetrics()`](https://gillescolling.com/spacc/reference/spaccMetrics.md)
  : Compute accumulation metrics for each site as starting point
- [`plot(`*`<spacc_metrics>`*`)`](https://gillescolling.com/spacc/reference/plot.spacc_metrics.md)
  : Plot per-site accumulation metrics
- [`as_sf()`](https://gillescolling.com/spacc/reference/as_sf.md) :
  Convert per-site results to an sf object
- [`spaccWavefront()`](https://gillescolling.com/spacc/reference/spaccWavefront.md)
  : Accumulate species within an expanding radius

## Spatial structure

Build spatial eigenvectors, split diversity variation into spatial and
non-spatial parts, and subsample sites to reduce spatial
autocorrelation. See [Partitioning spatial
structure](https://gillescolling.com/spacc/articles/spatial-structure.md).

- [`spatialEigenvectors()`](https://gillescolling.com/spacc/reference/spatialEigenvectors.md)
  : Compute spatial eigenvectors (PCNM/dbMEM)
- [`spatialPartition()`](https://gillescolling.com/spacc/reference/spatialPartition.md)
  : Partition diversity variation into spatial and non-spatial parts
- [`subsample()`](https://gillescolling.com/spacc/reference/subsample.md)
  : Subsample sites to reduce spatial autocorrelation
