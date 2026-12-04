#' Relate diversity to cumulative area (DAR)
#'
#' Diversity against cumulative area along a spatial accumulation, for Hill
#' numbers (Ma 2018) or for any curve spacc computes: species richness,
#' phylogenetic and functional metrics, redundancy.
#'
#' @param x A site-by-species matrix (abundance data recommended), or a
#'   curve object: `spacc`, `spacc_hill`, `spacc_phylo`, `spacc_func` or
#'   `spacc_redundancy`. A matrix is first passed to [spaccHill()] with `q`.
#' @param coords A data.frame with columns `x` and `y`, or a `spacc_dist`
#'   object (matrix input only).
#'   Not needed (`NULL`, the default) when the order reads no positions:
#'   `method = "random"`, `"collector"`, or `order`.
#' @param q Numeric vector. Diversity orders (matrix input only). Default
#'   `c(0, 1, 2)`.
#' @param n_seeds Integer. Number of random starting points. Default 50.
#' @param method Character. Accumulation method, one of those of [spacc()]:
#'   `"knn"` (default), `"kncn"`, `"nn_walk"`, `"random"`, `"gaussian"`,
#'   `"cone"` or `"collector"`.
#' @param order Optional site order(s) that replace `method`, as in [spacc()],
#'   for example the `orders` of a `spacc` object. Default `NULL`.
#' @param area_method Character. How to measure the area covered by the first
#'   k sites of an order: `"convex_hull"` (area of their convex hull, 0 until
#'   three sites span a polygon), `"voronoi"` (summed area of their Voronoi
#'   cells within the bounding box of all sites) or `"count"` (number of
#'   sites). Areas are in squared coordinate units. Default `"convex_hull"`.
#' @param distance Character. Distance method. Default `"euclidean"`.
#' @param parallel Logical. Use parallel processing? Default `TRUE`.
#' @param n_cores Integer. Number of cores.
#' @param progress Logical. Show progress? Default `interactive()`, so on in an interactive session and off in scripts.
#' @param seed Integer. Random seed.
#' @param focal_points Optional focal points for `method = "knn"`. See [spacc()].
#' @param focal_domain Optional polygonal focal domain. See [spacc()].
#' @param ... Arguments passed to methods.
#'
#' @return An object of class `spacc_dar` containing:
#'   \item{curves}{Named list of diversity curves (n_seeds x n_sites), one per
#'     metric or order}
#'   \item{metric}{Names of the curves}
#'   \item{area}{Matrix of cumulative areas (n_seeds x n_sites)}
#'   \item{power_law}{Data frame with the power-law fit \eqn{D = c A^z} of
#'     each mean curve (`metric`, `c`, `z`)}
#'   \item{q}{Diversity orders for Hill-number input, else `NULL`}
#'   \item{area_method}{Method used for area estimation}
#'   \item{source}{Class of the curve object the DAR was built from}
#'   \item{object}{That curve object}
#'
#' @details
#' The DAR (Ma, 2018) generalizes the SAR by replacing species richness (q=0)
#' with Hill numbers of any order. This reveals how different facets of
#' diversity scale with area:
#' - q=0 (richness) recovers the classic SAR
#' - q=1 (Shannon) shows how common species diversity scales
#' - q=2 (Simpson) shows how dominant species diversity scales
#'
#' The area is accumulated along the same site orders as the diversity curve,
#' so any curve object gives its own diversity-area relationship: functional
#' richness, dispersion and other facets can scale with area differently from
#' richness (Dias et al. 2025). The power-law exponent `z` is the slope of
#' log mean diversity against log mean area over the steps where both are
#' positive.
#'
#' @references
#' Ma, Z.S. (2018). DAR (diversity-area relationship): extending classic SAR
#' for biodiversity and biogeography analyses. Ecology and Evolution, 8,
#' 10023-10038.
#'
#' Arrhenius, O. (1921). Species and area. Journal of Ecology, 9, 95-99.
#'
#' Dias, R.A., Bastazini, V.A.G., Gianuca, A.T. & Matthews, T.J. (2025). The
#' spatial scaling of multiple dimensions of functional diversity in habitat
#' islands. Functional Ecology. \doi{10.1111/1365-2435.70158}
#'
#' @seealso [spaccHill()], [spaccFunc()], [spaccPhylo()], [extrapolate()]
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(50), y = runif(50))
#' species <- matrix(rpois(50 * 30, 2), nrow = 50)
#'
#' d <- dar(species, coords, q = c(0, 1, 2))
#' plot(d)
#'
#' traits <- matrix(rnorm(30 * 2), nrow = 30)
#' func <- spaccFunc(species, coords, traits, metric = c("fdis", "fric"))
#' dar(func)
#' }
#'
#' @aliases as.data.frame.spacc_dar plot.spacc_dar print.spacc_dar summary.spacc_dar
#' @export
dar <- function(x, ...) UseMethod("dar")


#' @rdname dar
#' @export
dar.default <- function(x,
                        coords = NULL,
                        q = c(0, 1, 2),
                        n_seeds = 50L,
                        method = "knn",
                        area_method = c("convex_hull", "voronoi", "count"),
                        distance = c("euclidean", "haversine"),
                        parallel = TRUE,
                        n_cores = NULL,
                        progress = interactive(),
                        seed = NULL,
                        focal_points = NULL,
                        focal_domain = NULL,
                        order = NULL,
                        ...) {
  area_method <- match.arg(area_method)
  distance <- match.arg(distance)
  hill_obj <- spaccHill(x, coords, q = q, n_seeds = n_seeds,
                        method = method, distance = distance,
                        parallel = parallel, n_cores = n_cores,
                        progress = progress, seed = seed,
                        focal_points = focal_points,
                        focal_domain = focal_domain, order = order)
  dar(hill_obj, area_method = area_method)
}


#' @rdname dar
#' @export
dar.spacc <- function(x, area_method = c("convex_hull", "voronoi", "count"), ...) {
  if (is_grouped(x)) stop("dar() needs an ungrouped spacc object", call. = FALSE)
  .dar_build(x, list(richness = x$curves), match.arg(area_method))
}


#' @rdname dar
#' @export
dar.spacc_hill <- function(x, area_method = c("convex_hull", "voronoi", "count"), ...) {
  .dar_build(x, x$curves, match.arg(area_method), q = x$q)
}


#' @rdname dar
#' @export
dar.spacc_phylo <- function(x, area_method = c("convex_hull", "voronoi", "count"), ...) {
  .dar_build(x, x$curves, match.arg(area_method))
}


#' @rdname dar
#' @export
dar.spacc_func <- function(x, area_method = c("convex_hull", "voronoi", "count"), ...) {
  .dar_build(x, x$curves, match.arg(area_method))
}


#' @rdname dar
#' @export
dar.spacc_redundancy <- function(x, area_method = c("convex_hull", "voronoi", "count"), ...) {
  .dar_build(x, x$curves, match.arg(area_method), q = x$q)
}


# Cumulative area of the first k sites along each order (n_orders x n_sites).
.cumulative_area <- function(coords, orders, area_method) {
  if (area_method == "count") {
    return(matrix(rep(seq_len(ncol(orders)), each = nrow(orders)), nrow = nrow(orders)))
  }
  cpp_area_along_orders(as.numeric(coords$x), as.numeric(coords$y), orders - 1L, area_method)
}


# Power-law fit D = c A^z to a mean diversity curve against mean area.
.power_law <- function(area, diversity) {
  keep <- is.finite(area) & is.finite(diversity) & area > 0 & diversity > 0
  if (sum(keep) < 3) return(c(c = NA_real_, z = NA_real_))
  fit <- stats::lm(log(diversity[keep]) ~ log(area[keep]))
  c(c = exp(unname(stats::coef(fit)[1])), z = unname(stats::coef(fit)[2]))
}


.dar_build <- function(obj, curves, area_method, q = NULL) {
  if (is.null(obj$orders)) {
    stop("This object carries no site orders; recompute it with the current spacc",
         call. = FALSE)
  }
  if (is.null(obj$coords) && area_method != "count") {
    stop(sprintf(paste0(
      "area_method = \"%s\" needs site coordinates, which this object does not ",
      "carry; use \"count\" or recompute it with `coords`."), area_method),
      call. = FALSE)
  }
  area <- .cumulative_area(obj$coords, obj$orders, area_method)
  mean_area <- colMeans(area)
  fits <- lapply(curves, function(m) .power_law(mean_area, colMeans(m)))
  power_law <- data.frame(metric = names(curves),
                          c = vapply(fits, function(f) f[["c"]], numeric(1)),
                          z = vapply(fits, function(f) f[["z"]], numeric(1)),
                          row.names = NULL)
  structure(
    list(
      curves = curves,
      metric = names(curves),
      area = area,
      power_law = power_law,
      q = q,
      area_method = area_method,
      source = class(obj)[1],
      object = obj,
      coords = obj$coords,
      n_seeds = nrow(area),
      n_sites = ncol(area),
      method = obj$method
    ),
    class = "spacc_dar"
  )
}


#' @export
print.spacc_dar <- function(x, ...) {
  cat(sprintf("spacc DAR: %d sites, %d seeds (from %s)\n", x$n_sites, x$n_seeds, x$source))
  if (!is.null(x$q)) cat(sprintf("q: %s\n", paste(x$q, collapse = ", ")))
  cat(sprintf("Area method: %s\n", x$area_method))
  cat("Power law D = c * A^z:\n")
  for (i in seq_len(nrow(x$power_law))) {
    cat(sprintf("  %s: z = %.3f\n", x$power_law$metric[i], x$power_law$z[i]))
  }
  invisible(x)
}


#' @export
coef.spacc_dar <- function(object, ...) object$power_law


#' @export
summary.spacc_dar <- function(object, ci_level = 0.95, sd = FALSE, ...) {
  key <- if (!is.null(object$q)) "q" else "metric"
  values <- if (!is.null(object$q)) object$q else object$metric
  summ <- .curve_frame(object$curves, key, values, ci_level, sd = sd)
  names(summ)[names(summ) == "mean"] <- "mean_diversity"
  summ$mean_area <- rep(colMeans(object$area), length(object$curves))
  cols <- c(key, "sites", "mean_area", "mean_diversity", "lower", "upper", if (sd) "sd")
  summ[, cols]
}


#' @export
plot.spacc_dar <- function(x, log_scale = FALSE, ci = TRUE, ci_alpha = 0.2, ...) {
  summ <- summary(x)
  if (!is.null(x$q)) {
    summ$label <- .q_label(summ$q)
    legend <- "Order"
  } else {
    summ$label <- factor(summ$metric, levels = x$metric)
    legend <- "Metric"
  }
  if (log_scale) summ <- summ[summ$mean_area > 0 & summ$mean_diversity > 0, ]

  p <- .plot_curves_by(summ, "label", legend,
                       x = "mean_area", y = "mean_diversity",
                       xlab = "Cumulative area", ylab = "Diversity",
                       title = "Diversity-Area Relationship (DAR)",
                       ci = ci, ci_alpha = ci_alpha)

  if (log_scale) {
    p <- p + ggplot2::scale_x_log10() + ggplot2::scale_y_log10()
  }

  p
}


# ============================================================================
# Accumulation steps as observations
# ============================================================================

# One row per seed and accumulation step of an ungrouped spacc object: the
# number of sites accumulated (the area proxy) and their richness. Rows run
# seed by seed, each seed in step order.
.order_steps <- function(object, caller) {
  if (!inherits(object, "spacc")) {
    stop("object must be a spacc object", call. = FALSE)
  }
  if (is_grouped(object)) {
    stop(sprintf("%s() needs an ungrouped spacc object", caller), call. = FALSE)
  }
  if (is.null(object$orders) || !identical(dim(object$orders), dim(object$curves))) {
    stop("This object carries no site orders; recompute it with the current spacc",
         call. = FALSE)
  }
  n_seeds <- nrow(object$orders)
  n_sites <- ncol(object$orders)
  data.frame(
    seed = rep(seq_len(n_seeds), each = n_sites),
    area = rep(seq_len(n_sites), times = n_seeds),
    richness = as.vector(t(object$curves))
  )
}


# Observed and fitted richness averaged over seeds at each number of sites.
.plot_step_fit <- function(x, fitted, line_colour, title, subtitle) {
  check_suggests("ggplot2")

  df <- x$data
  df$predicted <- fitted
  df <- stats::aggregate(cbind(richness, predicted) ~ area, data = df, FUN = mean)

  ggplot2::ggplot(df, ggplot2::aes(x = area)) +
    ggplot2::geom_point(ggplot2::aes(y = richness), color = "#2E7D32", alpha = 0.5) +
    ggplot2::geom_line(ggplot2::aes(y = predicted), color = line_colour, linewidth = 1) +
    ggplot2::labs(
      x = "Cumulative sites (area proxy)",
      y = "Species richness",
      title = title,
      subtitle = subtitle
    ) +
    spacc_theme()
}


# ============================================================================
# SESARS: Sampling Effort Species-Area Relationship
# ============================================================================

#' Fit the sampling-effort species-area relationship (SESARS)
#'
#' Model the joint effect of sampling effort and area on species richness.
#' Corrects for unequal survey intensity across sites, common in atlas data
#' and citizen science datasets.
#'
#' @param object An ungrouped `spacc` object.
#' @param effort Numeric vector. Sampling effort per site (e.g., hours, visits,
#'   trap-nights), in the row order of the species matrix. Must have length
#'   equal to number of sites.
#' @param model Character. SESARS model:
#'   - `"power"` (default): S = c * A^z * E^w (multiplicative power law)
#'   - `"additive"`: S = c + z * log(A) + w * log(E)
#' @param ... Additional arguments passed to [stats::lm()].
#'
#' @return An object of class `spacc_sesars` containing:
#'   \item{model}{Model type}
#'   \item{fit}{Fitted model object}
#'   \item{coef}{Model coefficients}
#'   \item{data}{Data frame used for fitting, one row per seed and
#'     accumulation step: `seed`, `area` (number of sites accumulated),
#'     `richness` and `effort` (summed effort of those sites)}
#'   \item{r_squared}{Coefficient of determination of the fit}
#'
#' @details
#' Standard SARs assume complete sampling within each area unit. SESARS
#' incorporates sampling effort (E) alongside area (A), so that the area
#' exponent is estimated net of unequal survey intensity. The power model is
#' the log-log model \eqn{\log S = \log c + z \log A + w \log E} of Azovsky
#' (2011, eq. 6); de la Sancha & Boyle (2019) compare it with the semi-log
#' form fitted by `model = "additive"`.
#'
#' Every accumulation step of every seed is one observation: the richness of
#' the first k sites of that site order, their number as the area proxy, and
#' the summed effort of exactly those k sites. Orders that reach the same
#' number of sites through differently surveyed sites separate the effort
#' effect from the area effect. When effort varies little between sites,
#' cumulative effort is nearly proportional to the number of sites, the two
#' predictors are collinear and their exponents cannot be estimated
#' independently (Azovsky 2011); `cor(log(fit$data$area),
#' log(fit$data$effort))` shows how close a dataset is to that case.
#'
#' @references
#' Azovsky, A.I. (2011). Species-area and species-sampling effort
#' relationships: disentangling the effects. Ecography, 34, 18-30.
#' \doi{10.1111/j.1600-0587.2010.06288.x}
#'
#' de la Sancha, N.U. & Boyle, S.A. (2019). Predictive sampling effort and
#' species-area relationship models for estimating richness in fragmented
#' landscapes. PLOS ONE, 14, e0226529. \doi{10.1371/journal.pone.0226529}
#'
#' @seealso [extrapolate()], [spacc()]
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(50), y = runif(50))
#' species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
#' sac <- spacc(species, coords)
#' effort <- rpois(50, 10) + 1
#' ses <- sesars(sac, effort, model = "power")
#' print(ses)
#' }
#'
#' @aliases plot.spacc_sesars print.spacc_sesars summary.spacc_sesars
#' @export
sesars <- function(object, effort, model = c("power", "additive"), ...) {
  model <- match.arg(model)
  df <- .order_steps(object, "sesars")
  stopifnot("effort must be numeric" = is.numeric(effort))
  stopifnot("effort length must match sites" = length(effort) == object$n_sites)

  # cumulative effort of the sites in the order they are accumulated
  df$effort <- as.vector(apply(object$orders, 1, function(visit_order) {
    cumsum(effort[visit_order])
  }))

  df <- df[df$area > 0 & df$effort > 0 & df$richness > 0, ]

  if (model == "power") {
    fit <- stats::lm(log(richness) ~ log(area) + log(effort), data = df, ...)
    coefs <- stats::coef(fit)
    names(coefs) <- c("log_c", "z", "w")
  } else {
    fit <- stats::lm(richness ~ log(area) + log(effort), data = df, ...)
    coefs <- stats::coef(fit)
    names(coefs) <- c("c", "z", "w")
  }

  structure(
    list(
      model = model,
      fit = fit,
      coef = coefs,
      data = df,
      r_squared = summary(fit)$r.squared,
      effort = effort,
      n_sites = object$n_sites
    ),
    class = "spacc_sesars"
  )
}


#' @export
print.spacc_sesars <- function(x, ...) {
  cat("SESARS: Sampling Effort Species-Area Relationship\n")
  cat(strrep("-", 48), "\n")
  cat(sprintf("Model: %s\n", x$model))
  cat(sprintf("R-squared: %.3f\n", x$r_squared))
  cat("\nCoefficients:\n")
  print(round(x$coef, 4))
  if (x$model == "power") {
    cat(sprintf("\nInterpretation: S = %.2f * A^%.3f * E^%.3f\n",
                exp(x$coef["log_c"]), x$coef["z"], x$coef["w"]))
  }
  invisible(x)
}


#' @export
summary.spacc_sesars <- function(object, ...) {
  summary(object$fit)
}


#' @export
plot.spacc_sesars <- function(x, ...) {
  fitted <- stats::fitted(x$fit)
  if (x$model == "power") fitted <- exp(fitted)
  .plot_step_fit(x, fitted, "#FF9800",
                 title = "SESARS: Effort-Corrected Species-Area Relationship",
                 subtitle = sprintf("Model: %s, R2 = %.3f", x$model, x$r_squared))
}


# ============================================================================
# SFAR: Species-Fragmented Area Relationship
# ============================================================================

#' Fit the species-fragmented area relationship (SFAR)
#'
#' Separate the effect of habitat fragmentation from the effect of habitat
#' area on species richness. Extends the power-law SAR with the
#' metapopulation capacity of the fragmented landscape (Hanski et al. 2013).
#'
#' @param object An ungrouped `spacc` object.
#' @param patches Factor or integer vector assigning each site to a habitat
#'   fragment (patch), in the row order of the species matrix. Must have
#'   length equal to the number of sites.
#' @param dispersal Positive number, required. Average dispersal distance of
#'   the species, \eqn{1/\alpha} of the dispersal kernel, in the units of the
#'   coordinates (kilometres for `distance = "haversine"`). It has no default
#'   because it is a property of the taxon: Hanski et al. (2013, p. 12717)
#'   take 300 m for forest birds from independent empirical data, and Hanski
#'   & Ovaskainen (2000, p. 758) take \eqn{\alpha = 1} km\eqn{^{-1}} for the
#'   Glanville fritillary from mark-release-recapture studies. The capacity,
#'   and with it `b`, changes with this value.
#' @param scaling Numeric vector of length 2. Exponents \eqn{x} and \eqn{y}
#'   that scale the effect of fragment area in the metapopulation capacity.
#'   The default `c(1.5, 1)` is the pair Hanski et al. (2013, pp. 12718-12719)
#'   use for birds and mammals; their simulations use `c(2, 1)`.
#' @param ... Additional arguments passed to [stats::lm()].
#'
#' @return An object of class `spacc_sfar` containing:
#'   \item{fit}{Fitted model object}
#'   \item{coef}{Coefficients: `log_c` (log intercept), `z` (area exponent),
#'     `b` (fragmentation coefficient)}
#'   \item{data}{Data frame used for fitting, one row per seed and
#'     accumulation step with at least two fragments: `seed`, `area` (number
#'     of sites accumulated), `richness`, `n_fragments` (fragments those
#'     sites lie in) and `capacity` (their metapopulation capacity)}
#'   \item{n_patches}{Number of habitat fragments}
#'   \item{dispersal, scaling}{Kernel parameters used}
#'   \item{r_squared}{Coefficient of determination of the fit}
#'
#' @details
#' The SFAR multiplies the species number that the power-law SAR predicts
#' for contiguous habitat by the fraction of species expected to persist at
#' the given degree of fragmentation (Hanski et al. 2013, eqs. 1 and 2):
#' \deqn{S = c A^z \exp(-b / \lambda), \qquad
#'       \log S = \log c + z \log A - b \lambda^{-1}}
#' where \eqn{A} is the total habitat area and \eqn{\lambda} the
#' metapopulation capacity of the landscape. A positive `b` means that
#' fragmentation reduces richness beyond what the area alone predicts.
#'
#' The metapopulation capacity is the leading eigenvalue of the matrix with
#' elements \eqn{m_{ii} = 0} and
#' \eqn{m_{ij} = A_i^x A_j^y f(d_{ij})}, where \eqn{A_i} is the area of
#' fragment \eqn{i}, \eqn{d_{ij}} the distance between the centroids of
#' fragments \eqn{i} and \eqn{j}, and
#' \eqn{f(d) = \max(\exp(-\alpha d), 0.01)} the dispersal kernel. It grows
#' with the pooled area and falls as the habitat is split into smaller and
#' more distant fragments.
#'
#' Every accumulation step of every seed is one landscape: the first k sites
#' of that site order. Its area is k (sites as the area proxy), its
#' fragments are the patches those sites lie in, the area of a fragment is
#' the number of accumulated sites in it and its centroid their mean
#' position. A landscape of one fragment has \eqn{\lambda = 0} under this
#' definition, since the matrix has no off-diagonal element; such steps are
#' left out of the fit.
#'
#' @references
#' Hanski, I., Zurita, G.A., Bellocq, M.I. & Rybicki, J. (2013).
#' Species-fragmented area relationship. Proceedings of the National Academy
#' of Sciences, 110, 12715-12720. \doi{10.1073/pnas.1311491110}
#'
#' Hanski, I. & Ovaskainen, O. (2000). The metapopulation capacity of a
#' fragmented landscape. Nature, 404, 755-758. \doi{10.1038/35008063}
#'
#' Rybicki, J. & Hanski, I. (2013). Species-area relationships and extinctions
#' caused by habitat loss and fragmentation. Ecology Letters, 16, 27-38.
#' \doi{10.1111/ele.12065}
#'
#' @seealso [extrapolate()], [sesars()]
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(50), y = runif(50))
#' species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
#' sac <- spacc(species, coords)
#' patches <- kmeans(coords, centers = 5)$cluster
#' sfar_result <- sfar(sac, patches, dispersal = 0.1)
#' print(sfar_result)
#' }
#'
#' @aliases plot.spacc_sfar print.spacc_sfar summary.spacc_sfar
#' @export
sfar <- function(object, patches, dispersal, scaling = c(1.5, 1), ...) {
  if (missing(dispersal)) {
    stop("sfar() needs `dispersal`, the average dispersal distance of the ",
         "species in the units of the coordinates; it is a property of the ",
         "taxon and has no default.", call. = FALSE)
  }
  df <- .order_steps(object, "sfar")
  stopifnot("patches must match number of sites" = length(patches) == object$n_sites)
  stopifnot("scaling must be two numbers (x, y)" = is.numeric(scaling) && length(scaling) == 2)
  if (is.null(object$coords)) {
    stop("sfar() needs site coordinates to place the fragment centroids", call. = FALSE)
  }

  patch <- as.integer(as.factor(patches))
  n_patches <- max(patch)
  if (n_patches < 2L) {
    stop("sfar() needs at least two fragments", call. = FALSE)
  }
  x <- as.numeric(object$coords$x)
  y <- as.numeric(object$coords$y)
  distance <- object$distance %||% "euclidean"

  stopifnot("dispersal must be a positive number" =
              is.numeric(dispersal) && length(dispersal) == 1 && dispersal > 0)

  landscape <- lapply(seq_len(nrow(object$orders)), function(s) {
    .fragments_along_order(object$orders[s, ], patch, x, y, dispersal, scaling,
                           distance)
  })
  df$n_fragments <- unlist(lapply(landscape, `[[`, "n_fragments"))
  df$capacity <- unlist(lapply(landscape, `[[`, "capacity"))

  df <- df[df$richness > 0 & df$capacity > 0, ]
  if (nrow(df) < 4L) {
    stop("Too few accumulation steps with at least two fragments to fit the SFAR",
         call. = FALSE)
  }

  fit <- stats::lm(log(richness) ~ log(area) + I(1 / capacity), data = df, ...)
  coefs <- stats::coef(fit)
  names(coefs) <- c("log_c", "z", "b")
  coefs["b"] <- -coefs["b"]

  structure(
    list(
      fit = fit,
      coef = coefs,
      data = df,
      n_patches = n_patches,
      dispersal = dispersal,
      scaling = scaling,
      r_squared = summary(fit)$r.squared,
      n_sites = object$n_sites
    ),
    class = "spacc_sfar"
  )
}


# Metapopulation capacity of a set of fragments (Hanski et al. 2013): leading
# eigenvalue of m_ij = A_i^x A_j^y f(d_ij) with m_ii = 0 and the exponential
# dispersal kernel f(d) = max(exp(-d / dispersal), 0.01) on the distances
# between fragment centroids. A single fragment has capacity 0.
.metapop_capacity <- function(area, cx, cy, dispersal, scaling, distance) {
  if (length(area) < 2L) return(0)
  d <- cpp_distance_matrix(cx, cy, distance)
  m <- outer(area^scaling[1], area^scaling[2]) * pmax(exp(-d / dispersal), 0.01)
  diag(m) <- 0
  max(Re(eigen(m, only.values = TRUE)$values))
}


# Fragment count and metapopulation capacity of the first k sites of one
# order, for every k. Fragment area is the number of accumulated sites in the
# patch, the fragment centroid their mean position.
.fragments_along_order <- function(visit_order, patch, x, y, dispersal, scaling,
                                   distance) {
  n_patches <- max(patch)
  n_in <- numeric(n_patches)
  sum_x <- numeric(n_patches)
  sum_y <- numeric(n_patches)
  n_fragments <- integer(length(visit_order))
  capacity <- numeric(length(visit_order))

  for (k in seq_along(visit_order)) {
    site <- visit_order[k]
    p <- patch[site]
    n_in[p] <- n_in[p] + 1
    sum_x[p] <- sum_x[p] + x[site]
    sum_y[p] <- sum_y[p] + y[site]

    present <- which(n_in > 0)
    n_fragments[k] <- length(present)
    capacity[k] <- .metapop_capacity(n_in[present],
                                     sum_x[present] / n_in[present],
                                     sum_y[present] / n_in[present],
                                     dispersal, scaling, distance)
  }
  list(n_fragments = n_fragments, capacity = capacity)
}


#' @export
print.spacc_sfar <- function(x, ...) {
  b <- unname(x$coef["b"])
  cat("SFAR: Species-Fragmented Area Relationship\n")
  cat(strrep("-", 44), "\n")
  cat(sprintf("Fragments: %d\n", x$n_patches))
  cat(sprintf("Dispersal distance: %s\n", format(x$dispersal, digits = 4)))
  cat(sprintf("R-squared: %.3f\n", x$r_squared))
  cat(sprintf("\nModel: S = %.2f * A^%.3f * exp(%s / lambda)\n",
              exp(x$coef["log_c"]), x$coef["z"], format(-b, digits = 4)))
  cat(sprintf("Fragmentation effect (b): %s\n", format(b, digits = 4)))
  if (b > 0) {
    cat("  Fragmentation reduces richness beyond area loss\n")
  } else {
    cat("  No additional fragmentation penalty detected\n")
  }
  invisible(x)
}


#' @export
summary.spacc_sfar <- function(object, ...) {
  summary(object$fit)
}


#' @export
plot.spacc_sfar <- function(x, ...) {
  .plot_step_fit(x, exp(stats::fitted(x$fit)), "#C62828",
                 title = "Species-Fragmented Area Relationship (SFAR)",
                 subtitle = sprintf("z = %.3f, b = %s, %d fragments",
                                    x$coef["z"], format(unname(x$coef["b"]), digits = 4),
                                    x$n_patches))
}


# ============================================================================
# ENDEMISM-AREA RELATIONSHIP
# ============================================================================

#' Accumulate endemic species along a site order
#'
#' Compute the number of endemic species (species found only within the
#' accumulated area) as sites are added. Complements the standard
#' SAC by tracking species unique to each spatial extent.
#'
#' @param x A site-by-species matrix (presence/absence or abundance).
#' @param coords A data.frame with columns `x` and `y`, or a `spacc_dist` object.
#'   Not needed (`NULL`, the default) when the order reads no positions:
#'   `method = "random"`, `"collector"`, or `order`.
#' @param n_seeds Integer. Number of random starting points. Default 50.
#' @param method Character. Accumulation method, one of those of [spacc()]:
#'   `"knn"` (default), `"kncn"`, `"nn_walk"`, `"random"`, `"gaussian"`,
#'   `"cone"` or `"collector"`.
#' @param order Optional site order(s) that replace `method`, as in [spacc()],
#'   for example the `orders` of a `spacc` object. Default `NULL`.
#' @param distance Character. Distance method: `"euclidean"` or `"haversine"`.
#' @param parallel Logical. Use parallel processing? Default `TRUE`.
#' @param n_cores Integer. Number of cores.
#' @param map Logical. If `TRUE`, compute the endemism richness of each site
#'   (Kier et al. 2009; see Details) and store it in a `site_values`
#'   data.frame, enabling `plot(type = "map")` and [as_sf()]. Default `FALSE`.
#' @param progress Logical. Show progress? Default `interactive()`, so on in an interactive session and off in scripts.
#' @param seed Integer. Random seed.
#' @param focal_points Optional focal points for `method = "knn"`. See [spacc()].
#' @param focal_domain Optional polygonal focal domain. See [spacc()].
#'
#' @return An object of class `spacc_endemism` containing:
#'   \item{richness}{Matrix of cumulative richness (n_seeds x n_sites)}
#'   \item{endemism}{Matrix of endemic species count (n_seeds x n_sites)}
#'   \item{site_values}{Per-site data.frame (if `map = TRUE`) with `site_id`,
#'     `x`, `y`, `endemism` (endemism richness in range equivalents) and
#'     `endemism_prop` (its share of the total over all sites)}
#'   \item{coords, n_seeds, n_sites, method}{Parameters used}
#'
#' @details
#' At each accumulation step k, an endemic species is one that is present
#' in the accumulated sites (1..k) but absent from all remaining unvisited
#' sites (k+1..n). This tracks how many species are unique to the area
#' sampled so far.
#'
#' The endemism curve typically starts low (few endemics at small areas),
#' increases as the region grows, and eventually equals total richness when
#' all sites are included.
#'
#' The per-site map (`map = TRUE`) uses the endemism richness of Kier et al.
#' (2009) with the site as mapping unit. Each species carries one range
#' equivalent, spread equally over the sites it occupies, and the endemism
#' richness of a site is the sum of the fractions it holds:
#' \deqn{ER_i = \sum_{s \in i} \frac{1}{t_s}}
#' where \eqn{t_s} is the number of sites species \eqn{s} occupies. A species
#' found at one site only contributes 1 to that site; a species found at ten
#' sites contributes 0.1 to each. The values sum to the total number of
#' species over all sites, so `endemism_prop`, the endemism richness divided
#' by total richness, is the share of the region's species a site accounts
#' for. The map does not depend on the accumulation method.
#'
#' @references
#' Kier, G., Kreft, H., Lee, T.M., et al. (2009). A global assessment of
#' endemism and species richness across island and mainland regions.
#' Proceedings of the National Academy of Sciences, 106, 9322-9327.
#'
#' May, F., Gerstner, K., McGlinn, D.J., et al. (2018). mobsim: an R package
#' for the simulation and measurement of biodiversity across spatial scales.
#' Methods in Ecology and Evolution, 9, 1401-1408.
#'
#' @seealso [spacc()], [spaccHill()]
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(50), y = runif(50))
#' species <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
#'
#' end <- spaccEndemism(species, coords, n_seeds = 30)
#' plot(end)
#' }
#'
#' @aliases as.data.frame.spacc_endemism plot.spacc_endemism print.spacc_endemism summary.spacc_endemism
#' @export
spaccEndemism <- function(x,
                           coords = NULL,
                           n_seeds = 50L,
                           method = c("knn", "kncn", "nn_walk", "random", "gaussian", "cone", "collector"),
                           distance = c("euclidean", "haversine"),
                           map = FALSE,
                           parallel = TRUE,
                           n_cores = NULL,
                           progress = interactive(),
                           seed = NULL,
                           focal_points = NULL,
                           focal_domain = NULL,
                           order = NULL) {

  method <- match.arg(method)
  distance <- match.arg(distance)
  if (!is.null(seed)) set.seed(seed)

  n_cores <- resolve_cores(n_cores, parallel)

  x <- .as_species_matrix(x)
  species_pa <- (x > 0) * 1L
  storage.mode(species_pa) <- "integer"

  site <- .resolve_sites(coords, nrow(x), method, order)
  coord_data <- site$coords

  n_sites <- nrow(species_pa)
  n_species <- ncol(species_pa)
  ordering <- .accumulation_orders(method, coord_data, n_seeds, distance,
                                   site$dist_mat, focal_points, focal_domain,
                                   n_cores = n_cores, order = order,
                                   n_sites = nrow(x))
  n_seeds <- ordering$n_seeds

  # A species is endemic to the accumulated area once all of its occurrences
  # have been visited.
  total_occ <- colSums(species_pa)
  endemism_along <- function(visit_order) {
    accumulated <- integer(n_species)
    out <- matrix(0L, 2L, n_sites)
    for (k in seq_len(n_sites)) {
      accumulated <- accumulated + species_pa[visit_order[k], ]
      out[1L, k] <- sum(accumulated > 0)
      out[2L, k] <- sum(accumulated > 0 & accumulated == total_occ)
    }
    out
  }

  if (progress) cli_info(sprintf("Computing endemism accumulation (%d seeds)", n_seeds))

  richness_mat <- matrix(0L, n_seeds, n_sites)
  endemism_mat <- matrix(0L, n_seeds, n_sites)
  for (s in seq_len(n_seeds)) {
    along <- endemism_along(ordering$orders[s, ])
    richness_mat[s, ] <- along[1L, ]
    endemism_mat[s, ] <- along[2L, ]
  }

  site_values <- NULL
  if (map && is.null(coord_data)) {
    stop("`map = TRUE` needs `coords`, the positions the map is drawn at.", call. = FALSE)
  }
  if (map) {
    # Endemism richness: every species spreads one range equivalent equally
    # over the sites it occupies.
    occupied <- total_occ > 0
    site_endemism <- as.vector(species_pa[, occupied, drop = FALSE] %*%
                                 (1 / total_occ[occupied]))
    site_values <- data.frame(
      site_id = seq_len(n_sites),
      x = coord_data$x,
      y = coord_data$y,
      endemism = site_endemism,
      endemism_prop = site_endemism / sum(occupied)
    )
  }

  if (progress) cli_success("Done")

  structure(
    list(
      richness = richness_mat,
      endemism = endemism_mat,
      site_values = site_values,
      coords = coord_data,
      n_seeds = n_seeds,
      n_sites = n_sites,
      n_species = ncol(species_pa),
      method = ordering$method,
      distance = distance,
      focal_points = ordering$focal_points,
      call = match.call()
    ),
    class = "spacc_endemism"
  )
}


#' @export
print.spacc_endemism <- function(x, ...) {
  final_end <- mean(x$endemism[, x$n_sites])
  .print_curves(x, "spacc endemism",
                sprintf("Final mean endemism: %.1f species (%.0f%% of total)",
                        final_end, 100 * final_end / x$n_species))
}


#' @export
summary.spacc_endemism <- function(object, ci_level = 0.95, ...) {
  endemism <- .curve_stats(object$endemism, ci_level)
  mean_richness <- colMeans(object$richness)
  data.frame(
    sites = seq_len(object$n_sites),
    mean_richness = mean_richness,
    mean_endemism = endemism$mean,
    endemism_lower = endemism$lower,
    endemism_upper = endemism$upper,
    endemism_proportion = endemism$mean / pmax(mean_richness, 1)
  )
}


#' @export
plot.spacc_endemism <- function(x, type = c("curve", "map"),
                                 ci = TRUE, ci_alpha = 0.2, show_richness = TRUE,
                                 metric = c("endemism", "endemism_prop"),
                                 point_size = 3, palette = "viridis", ...) {
  type <- match.arg(type)

  if (type == "map") {
    metric <- match.arg(metric)
    return(.plot_site_map(x, metric,
                          title = sprintf("Per-site %s", gsub("_", " ", metric)),
                          subtitle = sprintf("%d sites", x$n_sites),
                          point_size = point_size, palette = palette))
  }

  check_suggests("ggplot2")

  summ <- summary(x)

  df <- data.frame(
    sites = rep(summ$sites, 2),
    value = c(summ$mean_richness, summ$mean_endemism),
    type = rep(c("Total richness", "Endemic species"), each = nrow(summ))
  )

  if (ci) {
    df$lower <- c(rep(NA, nrow(summ)), summ$endemism_lower)
    df$upper <- c(rep(NA, nrow(summ)), summ$endemism_upper)
  }

  if (!show_richness) {
    df <- df[df$type == "Endemic species", ]
  }

  df$type <- factor(df$type, levels = c("Total richness", "Endemic species"))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = sites, y = value, color = type))

  if (ci && any(!is.na(df$lower))) {
    p <- p + ggplot2::geom_ribbon(
      data = df[df$type == "Endemic species" & !is.na(df$lower), ],
      ggplot2::aes(ymin = lower, ymax = upper, fill = type),
      alpha = ci_alpha, color = NA
    )
  }

  p +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_color_manual(values = c("Total richness" = "#2E7D32",
                                            "Endemic species" = "#C62828")) +
    ggplot2::scale_fill_manual(values = c("Endemic species" = "#C62828"),
                               guide = "none") +
    ggplot2::labs(
      x = "Sites accumulated",
      y = "Species count",
      color = NULL, fill = NULL,
      title = "Endemism Accumulation"
    ) +
    spacc_theme() +
    ggplot2::theme(legend.position = "bottom")
}


#' @export
as_sf.spacc_endemism <- function(x, crs = NULL) .as_sf_site_values(x, crs)
