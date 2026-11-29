# Build the animated hex logo man/figures/logo.svg.
#
# Sampling sites spread evenly over a disk round a red focal point, coloured
# from dark to light blue by their rank in distance from it: the order in
# which spacc() adds them. Distance rings spread from the focal point and
# drift outward by one ring per cycle, so the loop closes on itself; each
# site pulses as a ring passes over it. The sites fade out above the name.
# Under prefers-reduced-motion the rings stand still and the sites do not
# pulse.
#
# Run from the package root:  Rscript data-raw/logo.R

out <- "man/figures/logo.svg"

col <- c(border = "#2B3A4A", paper = "#F5F6F8", ring = "#9AA6B3",
         focus = "#B5342B", name = "#2E6F9E")
ramp <- colorRampPalette(c("#173A57", "#2E6F9E", "#B9D1E6"))

# Hex geometry: pointy top, circumradius R, centred in a 520 x 600 viewBox.
W <- 520; H <- 600; R <- 300; cx <- W / 2; cy <- H / 2
hex_pts <- function(r) {
  a <- pi / 2 + (0:5) * pi / 3
  cbind(cx + r * cos(a), cy - r * sin(a))
}
pts_attr <- function(m) paste(sprintf("%.1f,%.1f", m[, 1], m[, 2]), collapse = " ")

# Sites: Mitchell's best-candidate sampling in a disk round the focal point,
# which spreads points evenly without a grid.
focus <- c(cx, 262)
disk_r <- 300
n_sites <- 110
set.seed(7)
draw <- function(k) {
  r <- disk_r * sqrt(runif(k)); a <- runif(k, 0, 2 * pi)
  cbind(focus[1] + r * cos(a), focus[2] + r * sin(a))
}
sites <- draw(1)
while (nrow(sites) < n_sites) {
  cand <- draw(30)
  gap <- apply(cand, 1, function(p) min((sites[, 1] - p[1])^2 + (sites[, 2] - p[2])^2))
  sites <- rbind(sites, cand[which.max(gap), ])
}
d <- sqrt((sites[, 1] - focus[1])^2 + (sites[, 2] - focus[2])^2)
dx <- abs(sites[, 1] - cx); dy <- abs(sites[, 2] - cy)
in_hex <- dx <= 0.866 * (R - 12) + 8 & dy + dx / sqrt(3) <= R - 12 + 8
keep <- d > 24 & in_hex
sites <- sites[keep, ]; d <- d[keep]

# Fade above the name: full opacity down to y 375, gone by y 425.
site_op <- round(pmin(1, pmax(0, (425 - sites[, 2]) / 50)), 2)
show <- site_op > 0
sites <- sites[show, ]; d <- d[show]; site_op <- site_op[show]
site_col <- ramp(length(d))[rank(d, ties.method = "first")]

# Rings every `step`. Over one period every ring grows by one step, so the
# last frame is the first; a ring's opacity falls with its radius, and is
# animated with it, so the fading also loops without a jump.
period <- 4
step <- 56
far <- max(sqrt((hex_pts(R)[, 1] - focus[1])^2 + (hex_pts(R)[, 2] - focus[2])^2))
n_rings <- ceiling(far / step) + 1
ring_op <- function(r) round(1 - 0.75 * pmin(r / far, 1), 3)
k <- seq_len(n_rings) - 1
moving <- sprintf(
  paste0('<circle cx="%.1f" cy="%.1f" r="%.1f" stroke-opacity="%s">',
         '<animate attributeName="r" from="%.1f" to="%.1f" dur="%gs" repeatCount="indefinite"/>',
         '<animate attributeName="stroke-opacity" from="%s" to="%s" dur="%gs" repeatCount="indefinite"/>',
         '</circle>'),
  focus[1], focus[2], k * step, ring_op(k * step),
  k * step, (k + 1) * step, period,
  ring_op(k * step), ring_op((k + 1) * step), period)
still <- sprintf('<circle cx="%.1f" cy="%.1f" r="%.1f" stroke-opacity="%s"/>',
                 focus[1], focus[2], k[-1] * step, ring_op(k[-1] * step))

# A site's pulse peaks when a ring passes over it: the rings stand at
# radius step * (j + t / period), so the ring reaches distance d at
# t = period * (d / step mod 1), and the keyframes peak half-way.
delay <- (0.5 - (d / step) %% 1) %% 1 * period
site_svg <- sprintf(
  '<g opacity="%s"><circle class="site" cx="%.1f" cy="%.1f" r="12" fill="%s" style="animation-delay:-%.2fs"/></g>',
  site_op, sites[, 1], sites[, 2], site_col, delay)

css <- sprintf('
.rings { fill: none; stroke: %1$s; stroke-width: 3.5; }
.site { stroke: %2$s; stroke-width: 3; transform-box: fill-box; transform-origin: center; animation: pulse %3$gs ease-in-out infinite; }
@keyframes pulse { 0%%, 100%% { transform: scale(1); } 50%% { transform: scale(1.22); } }
.still { display: none; }
@media (prefers-reduced-motion: reduce) { .moving { display: none; } .still { display: inline; } .site { animation: none; } }
', col[["ring"]], col[["paper"]], period)

svg <- c(
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="spacc logo">', W, H, W, H),
  "<title>spacc logo</title>",
  sprintf("<style>%s</style>", css),
  "<defs>",
  sprintf('<clipPath id="inner"><polygon points="%s"/></clipPath>', pts_attr(hex_pts(R - 12))),
  "</defs>",
  sprintf('<polygon points="%s" fill="%s"/>', pts_attr(hex_pts(R - 12)), col[["paper"]]),
  '<g clip-path="url(#inner)">',
  '<g class="rings moving">', moving, "</g>",
  '<g class="rings still">', still, "</g>",
  site_svg,
  sprintf('<circle cx="%.1f" cy="%.1f" r="16" fill="%s" stroke="%s" stroke-width="4"/>',
          focus[1], focus[2], col[["focus"]], col[["paper"]]),
  sprintf('<text x="%.1f" y="%d" text-anchor="middle" font-family="Georgia, \'Times New Roman\', serif" font-style="italic" font-weight="bold" font-size="78" fill="%s" stroke="%s" stroke-width="10" stroke-linejoin="round" paint-order="stroke">spacc</text>',
          cx, 488, col[["name"]], col[["paper"]]),
  "</g>",
  sprintf('<polygon points="%s" fill="none" stroke="%s" stroke-width="18" stroke-linejoin="round"/>', pts_attr(hex_pts(R - 9)), col[["border"]]),
  "</svg>"
)

svg_text <- paste(svg, collapse = "\n")
stopifnot(!grepl("Inf|NaN", svg_text))
writeLines(svg, out, useBytes = TRUE)
message(sprintf("%s: %.0f KB, %d sites, %d rings", out, file.size(out) / 1024, nrow(sites), n_rings))
