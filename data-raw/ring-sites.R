# Sites on distance rings round a focal point, irregularly spaced: each ring
# gets about `fill` of the sites that would fit at `spacing`, and each site
# is the best of `n_cand` random angles, the one farthest from every site
# placed so far (Mitchell's best-candidate sampling along the rings).
# Used by data-raw/logo.R and data-raw/hero.R.
ring_sites <- function(focus, radii, spacing, fill = 0.75, n_cand = 12) {
  sites <- matrix(numeric(0), ncol = 2)
  for (r in radii) {
    for (i in seq_len(round(fill * 2 * pi * r / spacing))) {
      a <- runif(n_cand, 0, 2 * pi)
      cand <- cbind(focus[1] + r * cos(a), focus[2] + r * sin(a))
      if (nrow(sites) == 0) {
        best <- 1
      } else {
        gap <- apply(cand, 1, function(p) min((sites[, 1] - p[1])^2 + (sites[, 2] - p[2])^2))
        best <- which.max(gap)
      }
      sites <- rbind(sites, cand[best, ])
    }
  }
  sites
}
