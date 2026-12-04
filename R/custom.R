#' Accumulate a custom diversity metric along a site order
#'
#' Accumulate any user-supplied diversity index along a spatial ordering of
#' sites. At each accumulation step the cumulative community is passed to
#' `fun`, which returns a single number. This is the general escape hatch
#' behind the built-in metric functions: use it for indices that spacc does
#' not implement directly.
#'
#' @param x A site-by-species matrix (rows = sites, cols = species), abundance
#'   or presence/absence.
#' @param coords A data.frame with columns `x` and `y`, or a `spacc_dist` object.
#'   Not needed (`NULL`, the default) when the order reads no positions:
#'   `method = "random"`, `"collector"`, or `order`.
#' @param fun A function applied to the cumulative community at each step. It
#'   receives a named numeric vector of length `ncol(x)` (cumulative summed
#'   abundances, or 0/1 incidences when `incidence = TRUE`) plus any arguments
#'   passed through `...`, and must return a single numeric value.
#' @param ... Additional arguments passed to `fun`.
#' @param method Character. Accumulation method, one of those of [spacc()]:
#'   `"knn"` (default), `"kncn"`, `"nn_walk"`, `"random"`, `"gaussian"`,
#'   `"cone"` or `"collector"`.
#' @param order Optional site order(s) that replace `method`, as in [spacc()],
#'   for example the `orders` of a `spacc` object. Default `NULL`.
#' @param incidence Logical. If `TRUE`, `fun` receives 0/1 incidences instead
#'   of summed abundances. Default `FALSE`.
#' @param n_seeds Integer. Number of random starting points / orderings.
#'   Ignored for `"collector"` (a single data-order curve). Default 50.
#' @param distance Character. `"euclidean"` or `"haversine"`.
#' @param progress Logical. Show progress? Default `interactive()`, so on in an interactive session and off in scripts.
#' @param seed Integer. Random seed for reproducibility.
#' @param focal_points Optional focal points passed to the canonical `knn`
#'   ordering. See [spacc()].
#' @param focal_domain Optional polygonal focal domain passed to [spacc()].
#'
#' @return An object of class `spacc_diversity` that inherits from `spacc`, so
#'   the standard `summary()`, `plot()`, `as.data.frame()` and `predict()`
#'   methods apply. `curves` is an `n_seeds x n_sites` matrix of the metric
#'   along the accumulation.
#'
#' @details
#' The site ordering reuses the traversals of [spacc()], then evaluates `fun` on the accumulating community. Because the
#' index is an arbitrary R function, this trades the speed of the compiled
#' metrics for full flexibility.
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(40), y = runif(40))
#' species <- matrix(rpois(40 * 20, 2), nrow = 40)
#'
#' # Shannon entropy along the accumulation
#' shannon <- function(comm) {
#'   p <- comm[comm > 0] / sum(comm)
#'   -sum(p * log(p))
#' }
#' div <- spaccDiversity(species, coords, shannon, n_seeds = 20)
#' plot(div)
#' }
#'
#' @seealso [spaccHill()], [spaccPhylo()], [spaccFunc()] for built-in metrics.
#'
#' @aliases plot.spacc_diversity print.spacc_diversity
#' @export
spaccDiversity <- function(x, coords = NULL, fun, ...,
                           method = c("knn", "kncn", "nn_walk", "random", "gaussian", "cone", "collector"),
                           incidence = FALSE,
                           n_seeds = 50L,
                           distance = c("euclidean", "haversine"),
                           progress = interactive(),
                           seed = NULL,
                           focal_points = NULL,
                           focal_domain = NULL,
                           order = NULL) {

  method <- match.arg(method)
  distance <- match.arg(distance)
  stopifnot("fun must be a function" = is.function(fun))

  if (!is.null(seed)) set.seed(seed)

  x <- .as_species_matrix(x)
  site <- .resolve_sites(coords, nrow(x), method, order)
  coord_data <- site$coords

  stopifnot("n_seeds must be positive" = n_seeds > 0)

  n_sites <- nrow(x)
  n_species <- ncol(x)
  sp_names <- colnames(x)

  comm_mat <- if (incidence) (x > 0) * 1 else x
  storage.mode(comm_mat) <- "double"

  ordering <- .accumulation_orders(method, coord_data, n_seeds, distance,
                                   site$dist_mat, focal_points, focal_domain,
                                   order = order, n_sites = nrow(x))
  orders <- ordering$orders
  n_curves <- nrow(orders)

  if (progress) cli_info(sprintf("Running custom diversity accumulation (%s, %d ordering%s)",
                                  ordering$method, n_curves, if (n_curves == 1L) "" else "s"))

  curves <- matrix(NA_real_, nrow = n_curves, ncol = n_sites)
  for (s in seq_len(n_curves)) {
    ord <- orders[s, ]
    cum <- numeric(n_species)
    for (k in seq_len(n_sites)) {
      cum <- cum + comm_mat[ord[k], ]
      val <- fun(stats::setNames(cum, sp_names), ...)
      if (length(val) != 1L || !is.numeric(val)) {
        stop("`fun` must return a single numeric value", call. = FALSE)
      }
      curves[s, k] <- val
    }
  }

  if (progress) cli_success("Done")

  structure(
    list(
      curves = curves,
      orders = orders,
      coords = coord_data,
      n_seeds = n_curves,
      n_sites = n_sites,
      n_species = n_species,
      method = ordering$method,
      distance = distance,
      focal_points = ordering$focal_points,
      fun = fun,
      call = match.call()
    ),
    class = c("spacc_diversity", "spacc")
  )
}


#' @export
print.spacc_diversity <- function(x, ...) {
  cat(sprintf("spacc custom diversity: %d sites, %d species, %d seed%s (%s)\n",
              x$n_sites, x$n_species, x$n_seeds,
              if (x$n_seeds == 1L) "" else "s", x$method))
  invisible(x)
}


#' @export
plot.spacc_diversity <- function(x, ...,
                                 ylab = "Cumulative diversity",
                                 title = "Custom Diversity Accumulation") {
  check_suggests("ggplot2")
  # Reuse the spacc accumulation plot, relabelling for an arbitrary metric.
  plot.spacc(x, ...) + ggplot2::labs(y = ylab, title = title)
}
