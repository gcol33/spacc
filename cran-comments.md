## R CMD check results

0 errors | 0 warnings | 0 notes

This release fixes several functions that returned wrong values (listed under
Bug fixes in NEWS.md, among them per-site maps, ses() p-values, phylogenetic
and functional beta partitioning, and the model selection in betaDecay()),
and speeds up the C++ backend. The bundled nanoflann library has been replaced
by the package's own ball tree, so its authors are no longer listed in
Authors@R and inst/COPYRIGHTS is removed.

## Test environments

- Windows 11 (local), R 4.6.0
- win-builder: R-devel
- GitHub Actions: Ubuntu (R-release, R-devel), macOS (R-release), Windows (R-release)

## Downstream dependencies

No reverse dependencies.
