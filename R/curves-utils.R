# Shared helpers for the accumulation-curve classes.
#
# A curve object stores one or more seeds x steps matrices. These helpers turn
# such matrices into per-step summaries, long data frames, prints, plots and
# sf objects, so each class only states what is specific to it (which
# matrices, which key column, which labels).


# Resolve the `coords` argument of a front door: a data frame with x and y, an
# sf point layer, or a spacc_dist object carrying its own coordinates and
# distance matrix. Returns list(coords, dist_mat, crs).
#
# With `n_sites`, the positions must be those of that many sites. With
# `placed`, the sites are ordered by their positions, so every position (or
# distance) must be known: a missing one has no place in any order, and under
# `distance = "haversine"` the coordinates must be longitudes and latitudes.
.resolve_coords <- function(coords, distance, n_sites = NULL, placed = TRUE) {
  site <- if (inherits(coords, "spacc_dist")) {
    list(coords = attr(coords, "coords"), dist_mat = as.matrix(coords), crs = NULL)
  } else if (inherits(coords, "sf")) {
    check_suggests("sf")
    mat <- sf::st_coordinates(coords)
    list(coords = data.frame(x = mat[, 1], y = mat[, 2]), dist_mat = NULL,
         crs = sf::st_crs(coords))
  } else {
    stopifnot("coords must have x and y columns" = all(c("x", "y") %in% names(coords)))
    list(coords = coords, dist_mat = NULL, crs = NULL)
  }
  if (!is.null(n_sites)) {
    n_located <- if (is.null(site$coords)) nrow(site$dist_mat) else nrow(site$coords)
    stopifnot("x and coords must have same number of rows" = n_sites == n_located)
  }
  if (placed) .check_positions(site$coords, site$dist_mat, distance)
  site
}


# Stop when a site has no usable position: a missing or infinite coordinate,
# a coordinate that is no longitude or latitude under haversine distance, or
# a missing distance in a supplied distance matrix.
.check_positions <- function(coords, dist_mat, distance) {
  if (!is.null(dist_mat)) {
    if (anyNA(dist_mat)) {
      stop(sprintf(paste0(
        "The distance matrix has missing values (NA) for %d site%s. Drop the ",
        "sites without a position before computing the distances."),
        sum(rowSums(is.na(dist_mat)) > 0),
        if (sum(rowSums(is.na(dist_mat)) > 0) == 1L) "" else "s"), call. = FALSE)
    }
    return(invisible())
  }
  if (!is.numeric(coords$x) || !is.numeric(coords$y)) return(invisible())
  unplaced <- sum(!(is.finite(coords$x) & is.finite(coords$y)))
  if (unplaced > 0) {
    stop(sprintf(paste0(
      "`coords` has missing or infinite coordinates for %d site%s. Drop these ",
      "sites from `x` and `coords`, or use an order that reads no positions ",
      "(%s or `order`)."),
      unplaced, if (unplaced == 1L) "" else "s",
      paste0("method = \"", .unplaced_methods, "\"", collapse = ", ")), call. = FALSE)
  }
  if (distance == "haversine") .check_lonlat(coords$x, coords$y)
  invisible()
}


# Stop when x and y cannot be longitude and latitude in degrees: a latitude
# beyond the poles, or a longitude more than one turn from the prime meridian
# (longitudes may run from -180 to 180 or from 0 to 360). Projected
# coordinates passed with haversine distance are caught here.
.check_lonlat <- function(x, y, what = "`coords`") {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  if (any(abs(y) > 90)) {
    stop(sprintf(paste0(
      "Haversine distance reads `y` of %s as latitude in degrees, and %d ",
      "value%s lie%s outside [-90, 90]. Put longitude in `x` and latitude in ",
      "`y`, or use distance = \"euclidean\" for projected coordinates."),
      what, sum(abs(y) > 90), if (sum(abs(y) > 90) == 1L) "" else "s",
      if (sum(abs(y) > 90) == 1L) "s" else ""), call. = FALSE)
  }
  if (any(abs(x) > 360)) {
    stop(sprintf(paste0(
      "Haversine distance reads `x` of %s as longitude in degrees, and %d ",
      "value%s lie%s outside [-360, 360]. Use distance = \"euclidean\" for ",
      "projected coordinates."),
      what, sum(abs(x) > 360), if (sum(abs(x) > 360) == 1L) "" else "s",
      if (sum(abs(x) > 360) == 1L) "s" else ""), call. = FALSE)
  }
  invisible()
}


# The number of orders to draw, as an integer: one whole number of at least 1.
.check_n_seeds <- function(n_seeds) {
  if (!is.numeric(n_seeds) || length(n_seeds) != 1L || !is.finite(n_seeds) ||
      n_seeds != round(n_seeds) || n_seeds < 1 || n_seeds > .Machine$integer.max) {
    stop("`n_seeds` must be a single positive whole number.", call. = FALSE)
  }
  as.integer(n_seeds)
}


# Abundances that an estimator counts as individuals (singletons, doubletons)
# must be whole numbers; returns the matrix in integer storage.
.as_count_matrix <- function(x, what) {
  if (any(x != round(x))) {
    stop(sprintf(paste0(
      "%s counts individuals and needs integer abundances; %d value%s of `x` ",
      "%s no whole number%s."), what, sum(x != round(x)),
      if (sum(x != round(x)) == 1L) "" else "s",
      if (sum(x != round(x)) == 1L) "is" else "are",
      if (sum(x != round(x)) == 1L) "" else "s"), call. = FALSE)
  }
  storage.mode(x) <- "integer"
  x
}


# Methods that order sites without reading where they are.
.unplaced_methods <- c("random", "collector")

# `.resolve_coords()` for an accumulation over `n_sites` sites: checks that the
# positions match the sites, and lets `coords` be NULL when the order comes
# from `order` or a method that reads no positions.
.resolve_sites <- function(coords, n_sites, method, distance, order = NULL) {
  if (is.null(coords)) {
    if (is.null(order) && !method %in% .unplaced_methods) {
      stop(sprintf(paste0(
        "method = \"%s\" needs `coords`. Without site positions, use %s or `order`."),
        method, paste0("method = \"", .unplaced_methods, "\"", collapse = ", ")),
        call. = FALSE)
    }
    return(list(coords = NULL, dist_mat = NULL, crs = NULL))
  }
  .resolve_coords(coords, distance, n_sites = n_sites,
                  placed = is.null(order) && !method %in% .unplaced_methods)
}


# Row of each value of `site` among the sites of `coords`: matched to
# coords$site if present, otherwise to non-default row names of coords,
# otherwise taken as row numbers.
.match_sites <- function(site, coords, n_sites, what) {
  site_ids <- if (is.data.frame(coords) && "site" %in% names(coords)) {
    coords$site
  } else if (is.data.frame(coords) && !is.null(rownames(coords)) &&
             !identical(rownames(coords), as.character(seq_len(nrow(coords))))) {
    rownames(coords)
  } else {
    seq_len(n_sites)
  }
  row <- match(as.character(site), as.character(site_ids))
  if (anyNA(row)) {
    stop(sprintf("Sites in %s not found in coords: %s", what,
                 paste(utils::head(unique(site[is.na(row)]), 5), collapse = ", ")),
         call. = FALSE)
  }
  row
}


# Per-step mean, quantile band and (optionally) sd of a seeds x steps matrix.
# The band covers the seeds where the step is defined; the mean is NA when any
# seed is NA, and a step undefined for every seed is NA throughout.
.curve_stats <- function(mat, ci_level = 0.95, sd = FALSE) {
  alpha <- (1 - ci_level) / 2
  band <- function(p) apply(mat, 2, function(v) {
    if (all(is.na(v))) NA_real_ else stats::quantile(v, probs = p, names = FALSE, na.rm = TRUE)
  })
  out <- data.frame(
    mean = colMeans(mat),
    lower = band(alpha),
    upper = band(1 - alpha)
  )
  if (sd) out$sd <- apply(mat, 2, stats::sd)
  rownames(out) <- NULL
  out
}


# Long data frame over a list of curve matrices, one block per element, keyed
# by `key` = `values[i]`: columns key, sites, mean, lower, upper[, sd].
.curve_frame <- function(curves, key, values, ci_level = 0.95, sd = FALSE) {
  blocks <- lapply(seq_along(curves), function(i) {
    stats <- .curve_stats(curves[[i]], ci_level, sd)
    block <- data.frame(values[i], seq_len(nrow(stats)))
    names(block) <- c(key, "sites")
    cbind(block, stats)
  })
  do.call(rbind, blocks)
}


# Header line shared by the curve classes, followed by any extra lines.
.print_curves <- function(x, label, ...) {
  cat(sprintf("%s: %d sites, %d species, %d seeds\n",
              label, x$n_sites, x$n_species, x$n_seeds))
  for (line in c(...)) cat(line, "\n", sep = "")
  invisible(x)
}


# Factor of "q = <value>" labels in increasing q.
.q_label <- function(q) {
  factor(paste0("q = ", q), levels = paste0("q = ", sort(unique(q))))
}


# One line per level of `group`, with a quantile ribbon per level.
.plot_curves_by <- function(summ, group, group_label, xlab, ylab, title,
                            ci = TRUE, ci_alpha = 0.2, x = "sites", y = "mean",
                            lower = "lower", upper = "upper") {
  check_suggests("ggplot2")
  p <- ggplot2::ggplot(summ, ggplot2::aes(x = .data[[x]], y = .data[[y]],
                                          color = .data[[group]]))
  if (ci) {
    p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[[lower]], ymax = .data[[upper]], fill = .data[[group]]),
      alpha = ci_alpha, color = NA
    )
  }
  p +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::labs(x = xlab, y = ylab, color = group_label, fill = group_label,
                  title = title) +
    spacc_theme() +
    ggplot2::theme(legend.position = "bottom")
}


# Single mean curve with a quantile ribbon.
.plot_curve <- function(summ, xlab, ylab, title, subtitle = NULL,
                        ci = TRUE, ci_alpha = 0.3, x = "sites", y = "mean",
                        lower = "lower", upper = "upper") {
  check_suggests("ggplot2")
  p <- ggplot2::ggplot(summ, ggplot2::aes(x = .data[[x]], y = .data[[y]]))
  if (ci) {
    p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[[lower]], ymax = .data[[upper]]),
      alpha = ci_alpha, fill = "#4CAF50"
    )
  }
  p +
    ggplot2::geom_line(linewidth = 1, color = "#2E7D32") +
    ggplot2::labs(x = xlab, y = ylab, title = title, subtitle = subtitle) +
    spacc_theme()
}


# Constructor that produces each class with per-site map values (map = TRUE).
.map_constructor <- c(
  spacc_hill = "spaccHill",
  spacc_phylo = "spaccPhylo",
  spacc_func = "spaccFunc",
  spacc_beta = "spaccBeta",
  spacc_coverage = "spaccCoverage",
  spacc_endemism = "spaccEndemism"
)

.site_values_or_stop <- function(x) {
  if (is.null(x$site_values)) {
    constructor <- .map_constructor[class(x)[1]]
    stop(sprintf("No map data. Rerun %s() with map = TRUE.", constructor), call. = FALSE)
  }
  x$site_values
}

# Spatial map of one per-site column of `x$site_values`.
.plot_site_map <- function(x, column, title, subtitle, point_size, palette) {
  site_values <- .site_values_or_stop(x)
  if (!column %in% names(site_values)) {
    stop(sprintf("'%s' not found in site_values. Available: %s", column,
                 paste(setdiff(names(site_values), c("site_id", "x", "y")), collapse = ", ")),
         call. = FALSE)
  }
  plot_spatial_map(site_values, column, title = title, subtitle = subtitle,
                   point_size = point_size, palette = palette)
}

# as_sf() for every class whose per-site values live in `x$site_values`.
.as_sf_site_values <- function(x, crs = NULL) {
  as_sf_from_df(.site_values_or_stop(x), crs = crs)
}


# Stack the seed matrices named in `fields` across objects (lists of matrices
# are stacked element-wise) and add up the seeds. Used by the c() methods.
.stack_seeds <- function(objects, fields) {
  base <- objects[[1]]
  for (obj in objects[-1]) {
    if (obj$n_sites != base$n_sites) {
      stop("All objects must have the same number of sites")
    }
  }
  for (field in fields) {
    if (is.list(base[[field]])) {
      stacked <- lapply(seq_along(base[[field]]), function(i) {
        do.call(rbind, lapply(objects, function(obj) obj[[field]][[i]]))
      })
      names(stacked) <- names(base[[field]])
      base[[field]] <- stacked
    } else {
      base[[field]] <- do.call(rbind, lapply(objects, `[[`, field))
    }
  }
  base$n_seeds <- sum(vapply(objects, function(obj) obj$n_seeds, numeric(1)))
  base
}
