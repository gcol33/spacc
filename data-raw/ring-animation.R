# SVG of the animated distance rings and sites: rings spread from the focal
# point and drift outward by one ring per cycle, so the loop closes on itself,
# and each site pulses as a ring passes over it. Under prefers-reduced-motion
# the rings stand still and the sites do not pulse. `prefix` goes before every
# class name.
# Used by data-raw/logo.R and data-raw/hero.R.

# Moving and still rings every `step` out to `far`. Over one period every ring
# grows by one step, so the last frame is the first; a ring's opacity falls
# with its radius, and is animated with it, so the fading also loops without a
# jump.
animated_rings <- function(focus, step, far, period, prefix = "") {
  n_rings <- ceiling(far / step) + 1
  op <- function(r) round(1 - 0.75 * pmin(r / far, 1), 3)
  k <- seq_len(n_rings) - 1
  moving <- sprintf(
    paste0('<circle cx="%.1f" cy="%.1f" r="%.1f" stroke-opacity="%s">',
           '<animate attributeName="r" from="%.1f" to="%.1f" dur="%gs" repeatCount="indefinite"/>',
           '<animate attributeName="stroke-opacity" from="%s" to="%s" dur="%gs" repeatCount="indefinite"/>',
           '</circle>'),
    focus[1], focus[2], k * step, op(k * step),
    k * step, (k + 1) * step, period,
    op(k * step), op((k + 1) * step), period)
  still <- sprintf('<circle cx="%.1f" cy="%.1f" r="%.1f" stroke-opacity="%s"/>',
                   focus[1], focus[2], k[-1] * step, op(k[-1] * step))
  c(sprintf('<g class="%1$srings %1$smoving">', prefix), moving, "</g>",
    sprintf('<g class="%1$srings %1$sstill">', prefix), still, "</g>")
}

# Sites at distance d from the focal point. A site's pulse peaks when a ring
# passes over it: the rings stand at radius step * (j + t / period), so the
# ring reaches distance d at t = period * (d / step mod 1), and the keyframes
# peak half-way.
animated_sites <- function(sites, d, fill, r, step, period, opacity = 1, prefix = "") {
  delay <- (0.5 - (d / step) %% 1) %% 1 * period
  sprintf(
    '<g opacity="%s"><circle class="%ssite" cx="%.1f" cy="%.1f" r="%g" fill="%s" style="animation-delay:-%.2fs"/></g>',
    opacity, prefix, sites[, 1], sites[, 2], r, fill, delay)
}

ring_css <- function(ring, ring_width, site_stroke, site_width, period,
                     pulse = 1.22, prefix = "") {
  sprintf('
.%7$srings { fill: none; stroke: %1$s; stroke-width: %2$g; }
.%7$ssite { stroke: %3$s; stroke-width: %4$g; transform-box: fill-box; transform-origin: center; animation: %7$spulse %5$gs ease-in-out infinite; }
@keyframes %7$spulse { 0%%, 100%% { transform: scale(1); } 50%% { transform: scale(%6$g); } }
.%7$sstill { display: none; }
@media (prefers-reduced-motion: reduce) { .%7$smoving { display: none; } .%7$sstill { display: inline; } .%7$ssite { animation: none; } }
', ring, ring_width, site_stroke, site_width, period, pulse, prefix)
}
