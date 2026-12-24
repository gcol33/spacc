test_that("every species-matrix front door rejects missing values", {
  set.seed(1)
  x <- matrix(rpois(200, 2), 20, 10)
  x[3, 2] <- NA
  coords <- data.frame(x = runif(20), y = runif(20))

  calls <- list(
    function() spacc(x, coords, n_seeds = 2, progress = FALSE),
    function() spaccHill(x, coords, n_seeds = 2, progress = FALSE),
    function() spaccBeta(x, coords, n_seeds = 2, progress = FALSE),
    function() spaccCoverage(x, coords, n_seeds = 2, progress = FALSE),
    function() alphaDiversity(x),
    function() gammaDiversity(x),
    function() diversityPartition(x),
    function() chao1(x),
    function() chao2(x),
    function() ace(x),
    function() iChao1(x),
    function() iChao2(x),
    function() jackknife(x),
    function() bootstrap_richness(x),
    function() rarefy(x),
    function() mao_tau(x),
    function() coleman(x),
    function() collector(x)
  )
  for (f in calls) {
    expect_error(f(), "missing value")
  }
})
