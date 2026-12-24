#' Compare two accumulation curves
#'
#' Test whether two species accumulation curves differ significantly.
#'
#' @param x An ungrouped `spacc` object.
#' @param y An ungrouped `spacc` object.
#' @param method Character. Comparison method: `"permutation"` (default),
#'   `"bootstrap"`, or `"auc"` (area under curve difference, no test). See
#'   Details.
#' @param normalize Logical. If `TRUE`, each seed's curve is divided by its
#'   final value before computing AUC, so that curves are compared on a
#'   \[0, 1\] scale (proportion of total species). This compares the **shape**
#'   of accumulation rather than absolute species counts. Default `FALSE`.
#' @param n_perm Integer. Number of permutations/bootstrap replicates. Default 999.
#' @param seed Integer or `NULL`. Seed of the random number generator for the
#'   permutations or bootstrap replicates; `NULL` uses the current state.
#' @param ... Additional arguments passed to comparison methods.
#'
#' @return An object of class `spacc_comp` containing:
#'   \item{x_name, y_name}{Names of compared objects}
#'   \item{auc_diff}{Difference in area under curve}
#'   \item{p_value}{Two-sided p-value of the permutation or bootstrap test;
#'     `NA` for `method = "auc"`}
#'   \item{auc_diff_ci}{For `method = "bootstrap"`, the 95% percentile
#'     bootstrap interval of the area difference; `NULL` otherwise}
#'   \item{saturation_diff}{Difference in saturation points}
#'   \item{method}{Comparison method used}
#'   \item{normalized}{Whether curves were normalized before comparison}
#'
#' @details
#' The area under the mean curve is the mean over seeds of each seed's own
#' area, so both tests compare the mean per-seed area of the two objects.
#'
#' `"permutation"` shuffles the seeds between the two objects and recomputes
#' the area difference `n_perm` times. It tests whether the two sets of
#' curves come from the same distribution.
#'
#' `"bootstrap"` is the bootstrap test of equal means of Efron and Tibshirani
#' (1993, Algorithm 16.2, p. 224), which does not assume that the two objects
#' have the same variance between seeds. The per-seed areas of each object are
#' shifted to the mean of the combined areas, so that the null hypothesis
#' holds, and resampled with replacement within each object `n_perm` times.
#' The statistic is the area difference divided by its standard error,
#' `sqrt(var_x / n_x + var_y / n_y)` (their Eq. 16.5). Efron and Tibshirani
#' count the replicates at or above the observed statistic, a one-sided test
#' (Eq. 16.7); `compare()` counts them in absolute value, so the test is
#' two-sided like the permutation test. It needs at least two seeds in each
#' object.
#'
#' Both p-values are two-sided and computed as `(1 + b) / (n_perm + 1)`, where
#' `b` counts the replicates whose statistic is at least as large in absolute
#' value as the observed one (Davison and Hinkley 1997, Eqs. 4.11 and 4.13,
#' pp. 141 and 148; Phipson and Smyth 2010, Sections 4 and 5). The smallest
#' possible value is `1 / (n_perm + 1)`.
#'
#' @examples
#' \donttest{
#' coords <- data.frame(x = runif(50), y = runif(50))
#' sp_a <- matrix(rbinom(50 * 30, 1, 0.3), nrow = 50)
#' sp_b <- matrix(rbinom(50 * 30, 1, 0.5), nrow = 50)
#'
#' sac_a <- spacc(sp_a, coords, n_seeds = 10)
#' sac_b <- spacc(sp_b, coords, n_seeds = 10)
#' comp <- compare(sac_a, sac_b)
#' print(comp)
#' }
#'
#' @references
#' Colwell, R.K., Mao, C.X. & Chang, J. (2004). Interpolating, extrapolating,
#' and comparing incidence-based species accumulation curves. Ecology, 85,
#' 2717-2727.
#'
#' Gotelli, N.J. & Colwell, R.K. (2011). Estimating species richness. In:
#' Biological Diversity: Frontiers in Measurement and Assessment, pp. 39-54.
#' Oxford University Press.
#'
#' Efron, B. & Tibshirani, R.J. (1993). An Introduction to the Bootstrap.
#' Chapman & Hall, New York.
#'
#' Davison, A.C. & Hinkley, D.V. (1997). Bootstrap Methods and their
#' Application. Cambridge University Press.
#'
#' Phipson, B. & Smyth, G.K. (2010). Permutation p-values should never be
#' zero: calculating exact p-values when permutations are randomly drawn.
#' Statistical Applications in Genetics and Molecular Biology, 9, Article 39.
#' \doi{10.2202/1544-6115.1585}
#'
#' @aliases as.data.frame.spacc_comp plot.spacc_comp print.spacc_comp print.summary.spacc_comp summary.spacc_comp
#' @export
compare <- function(x, y, method = c("permutation", "bootstrap", "auc"),
                    normalize = FALSE, n_perm = 999L, seed = NULL, ...) {

  method <- match.arg(method)
  if (!is.null(seed)) set.seed(seed)

  stopifnot(
    "x must be a spacc object" = inherits(x, "spacc"),
    "y must be a spacc object" = inherits(y, "spacc")
  )
  .require_ungrouped(x, "compare", arg = "x")
  .require_ungrouped(y, "compare", arg = "y")
  stopifnot("x and y must have same number of sites" = x$n_sites == y$n_sites)

  # Get names from call
  x_name <- deparse(substitute(x))
  y_name <- deparse(substitute(y))

  # Normalize: divide each seed's curve by its final value -> [0, 1]
  curves_x <- x$curves
  curves_y <- y$curves
  if (normalize) {
    row_max_x <- curves_x[, ncol(curves_x)]
    row_max_y <- curves_y[, ncol(curves_y)]
    row_max_x[row_max_x == 0] <- 1
    row_max_y[row_max_y == 0] <- 1
    curves_x <- curves_x / row_max_x
    curves_y <- curves_y / row_max_y
  }

  # Area under each seed's curve; the area under the mean curve is their mean
  area_x <- rowSums(curves_x)
  area_y <- rowSums(curves_y)
  auc_x <- mean(area_x)
  auc_y <- mean(area_y)
  auc_diff <- auc_x - auc_y

  # Compute summary stats for saturation
  summ_x <- summary(x)
  summ_y <- summary(y)
  sat_diff <- summ_x$saturation_point - summ_y$saturation_point

  auc_diff_ci <- NULL
  if (method == "permutation") {
    all_areas <- c(area_x, area_y)
    n_x <- length(area_x)
    n_total <- length(all_areas)

    null_diffs <- vapply(seq_len(n_perm), function(i) {
      perm_idx <- sample(n_total)
      mean(all_areas[perm_idx[1:n_x]]) - mean(all_areas[perm_idx[(n_x + 1):n_total]])
    }, numeric(1))

    p_value <- .resampling_p_value(null_diffs, auc_diff)
  } else if (method == "bootstrap") {
    n_x <- length(area_x)
    n_y <- length(area_y)
    if (n_x < 2L || n_y < 2L) {
      stop("The bootstrap test needs at least two seeds in each object.",
           call. = FALSE)
    }

    boot <- .bootstrap_mean_test(area_x, area_y, n_perm)
    p_value <- .resampling_p_value(boot$t, boot$observed)
    auc_diff_ci <- stats::quantile(boot$difference, c(0.025, 0.975), names = FALSE)
  } else {
    # Simple AUC comparison, no p-value
    p_value <- NA
  }

  structure(
    list(
      x_name = x_name,
      y_name = y_name,
      x = x,
      y = y,
      auc_x = auc_x,
      auc_y = auc_y,
      auc_diff = auc_diff,
      saturation_x = summ_x$saturation_point,
      saturation_y = summ_y$saturation_point,
      saturation_diff = sat_diff,
      p_value = p_value,
      auc_diff_ci = auc_diff_ci,
      n_perm = n_perm,
      method = method,
      normalized = normalize
    ),
    class = "spacc_comp"
  )
}


# Bootstrap test of equal means (Efron & Tibshirani 1993, Algorithm 16.2,
# p. 224): both samples are shifted to the mean of the combined sample, each
# is resampled with replacement on its own, and the statistic (16.5) is
# evaluated on every replicate (16.6). `difference` holds the mean differences
# of replicates drawn from the unshifted samples, for a percentile interval.
.bootstrap_mean_test <- function(x, y, n_boot) {
  combined_mean <- mean(c(x, y))
  null_x <- x - mean(x) + combined_mean
  null_y <- y - mean(y) + combined_mean

  difference <- numeric(n_boot)
  t_boot <- numeric(n_boot)
  for (i in seq_len(n_boot)) {
    idx_x <- sample.int(length(x), replace = TRUE)
    idx_y <- sample.int(length(y), replace = TRUE)
    difference[i] <- mean(x[idx_x]) - mean(y[idx_y])
    t_boot[i] <- .welch_statistic(null_x[idx_x], null_y[idx_y])
  }
  list(t = t_boot, observed = .welch_statistic(x, y), difference = difference)
}


# Difference in means over its standard error with separate variances. When
# neither sample varies the statistic is 0 for equal means and infinite
# otherwise.
.welch_statistic <- function(a, b) {
  difference <- mean(a) - mean(b)
  se <- sqrt(stats::var(a) / length(a) + stats::var(b) / length(b))
  negligible <- 1e-12 * max(abs(mean(a)), abs(mean(b)), 1)
  if (se > negligible) return(difference / se)
  if (abs(difference) <= negligible) 0 else sign(difference) * Inf
}


# Two-sided Monte Carlo p-value: the observed statistic counts as one of the
# n + 1 values of the reference set, so the smallest value is 1 / (n + 1).
.resampling_p_value <- function(null_statistics, observed) {
  (1 + sum(abs(null_statistics) >= abs(observed))) / (length(null_statistics) + 1)
}


#' @export
print.spacc_comp <- function(x, ...) {
  cat(sprintf("spacc comparison: %s vs %s (%s)\n", x$x_name, x$y_name,
              .comp_method_label(x)))
  cat(sprintf("Area difference: %.1f%s\n", x$auc_diff, .comp_p_label(x)))
  invisible(x)
}


.comp_method_label <- function(x) {
  label <- switch(x$method,
    permutation = sprintf("permutation test, %d permutations", x$n_perm),
    bootstrap = sprintf("bootstrap test, %d replicates", x$n_perm),
    auc = "areas only")
  if (isTRUE(x$normalized)) paste0(label, ", normalized curves") else label
}


.comp_p_label <- function(x) {
  if (is.na(x$p_value)) return("")
  sprintf(", p = %.3f", x$p_value)
}


#' @export
summary.spacc_comp <- function(object, ...) {
  structure(object, class = c("summary.spacc_comp", class(object)))
}


#' @export
print.summary.spacc_comp <- function(x, ...) {
  cat(sprintf("spacc comparison: %s vs %s\n", x$x_name, x$y_name))
  cat(strrep("-", 40), "\n")
  cat(sprintf("Test:             %s\n", .comp_method_label(x)))
  cat(sprintf("Starting points:  %d (%s), %d (%s)\n", x$x$n_seeds, x$x_name,
              x$y$n_seeds, x$y_name))
  cat(sprintf("Mean area:        %.1f (%s), %.1f (%s)\n", x$auc_x, x$x_name,
              x$auc_y, x$y_name))
  cat(sprintf("Area difference:  %.1f\n", x$auc_diff))
  if (!is.null(x$auc_diff_ci)) {
    cat(sprintf("95%% bootstrap interval: %.1f to %.1f\n",
                x$auc_diff_ci[1], x$auc_diff_ci[2]))
  }
  if (!is.na(x$p_value)) {
    floor_p <- 1 / (x$n_perm + 1)
    cat(sprintf("p value:          %.4f%s\n", x$p_value,
                if (x$p_value <= floor_p + 1e-12) " (the smallest possible)" else ""))
  }
  cat(sprintf("90%% of final mean: %d sites (%s), %d sites (%s)\n",
              x$saturation_x, x$x_name, x$saturation_y, x$y_name))
  invisible(x)
}


#' @export
plot.spacc_comp <- function(x, ci = TRUE, ci_alpha = 0.2, ...) {
  check_suggests("ggplot2")

  grouped <- c(x$x, x$y)
  grouped$group_names <- c(x$x_name, x$y_name)
  names(grouped$curves) <- grouped$group_names
  names(grouped$n_species) <- grouped$group_names

  p <- plot(grouped, ci = ci, ci_alpha = ci_alpha, ...)

  # Add significance annotation
  if (!is.na(x$p_value)) {
    sig_text <- if (x$p_value < 0.001) "p < 0.001" else sprintf("p = %.3f", x$p_value)
    p <- p + ggplot2::annotate(
      "text", x = x$x$n_sites * 0.8, y = max(x$x$n_species, x$y$n_species) * 0.1,
      label = sig_text, size = 4.8
    )
  }

  p + ggplot2::labs(title = sprintf("Comparison: %s vs %s", x$x_name, x$y_name))
}
