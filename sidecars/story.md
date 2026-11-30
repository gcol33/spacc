# Story: spacc

## Claim
Species accumulation curves for any site order: random (the classical curve), data order, user-supplied, and spatial, where sites are added in order of distance from many focal points, in C++, with the spread across focal points as uncertainty.

## Audience
Community ecologists and biogeographers who know vegan::specaccum() and iNEXT-style diversity curves.

## Relation
- to: vegan::specaccum() (classical random-order curve); iNEXT family (Hill numbers, coverage)
- phrase: the classical curve of `specaccum()` in vegan adds sites in random order
- same: method = "random" gives the random-order curve; as_spacc() imports specaccum objects
- differs: adds spatial orders from continuous focal points; seven accumulation orders in all. The other diversity measures (Hill, beta, coverage, phylogenetic, functional) take spatial orders only
- home: vignettes/articles/theory.Rmd (Relationship to random-order curves)

## Arcs

### A1 Where you start changes the curve
- question: does the spatial arrangement of my sites change the accumulation curve?
- answer: fixed-focus expansion from many focal points, compared with random order via compare()
- evidence: vignettes/spacc.Rmd
- home: vignettes/spacc.Rmd; the orders in full in vignettes/articles/accumulation-orders.Rmd, grouped and regional comparisons in vignettes/articles/comparing-curves.Rmd
- also: README Usage

### A2 Diversity beyond richness
- question: can I accumulate Hill numbers, beta, phylogenetic or functional diversity spatially?
- answer: spaccHill(), spaccBeta(), spaccCoverage(), spaccPhylo(), spaccFunc(), partitions
- home: vignettes/articles/hill-numbers.Rmd (Hill numbers, partitions), vignettes/articles/beta-diversity.Rmd, vignettes/articles/phylo-functional.Rmd
- also: README

### A3 Extrapolation and total richness
- question: how many species are there beyond my sites?
- answer: extrapolate(), richness estimators
- home: vignettes/articles/extrapolation.Rmd, vignettes/articles/richness-estimators.Rmd
- also: README list

### A4 Scale
- question: does it handle many sites?
- answer: k-d tree (nanoflann) or ball tree above 500 sites, RcppParallel across focal points
- home: vignettes/articles/large-data.Rmd; the backend design in vignettes/articles/theory.Rmd (The two-tier traversal backend)
- also: README list

## Non-goals
None stated in the docs.

## Documents
- DESCRIPTION: claim, methods with references
- README / landing: claim, relation, first curve, comparison, routing by task group
- Get started (vignettes/spacc.Rmd): one path from matrix to curves, comparison, extrapolation
- Building curves (how-to): data-preparation, accumulation-orders, comparing-curves, large-data
- Diversity (how-to): hill-numbers, beta-diversity, phylo-functional
- Effort and completeness (how-to): rarefaction, coverage, richness-estimators, extrapolation
- Spatial patterns (how-to): turnover, null-models, area-relationships, site-maps, spatial-structure
- Background (explanation): theory ("How spatial accumulation works")
- All articles except Get started live in vignettes/articles/<slug>.Rmd (pkgdown only); the reference index groups help pages by the same tasks and links each group's article
- help pages: reference; operation titles in sentence case

## Open
- None.
