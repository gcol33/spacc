# Build the animated hex logo man/figures/logo.svg.
#
# Sampling sites on distance rings round a red focal point, coloured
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

# Sites on the distance rings round the focal point, irregularly spaced
# along them (data-raw/ring-sites.R), as in the README banner.
source("data-raw/ring-sites.R")
focus <- c(cx, 262)
step <- 56
set.seed(7)
sites <- ring_sites(focus, step * 1:8, spacing = step)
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

# Animated rings and sites (data-raw/ring-animation.R).
source("data-raw/ring-animation.R")
period <- 4
far <- max(sqrt((hex_pts(R)[, 1] - focus[1])^2 + (hex_pts(R)[, 2] - focus[2])^2))
ring_svg <- animated_rings(focus, step, far, period)
site_svg <- animated_sites(sites, d, site_col, r = 12, step, period, opacity = site_op)
css <- ring_css(ring = col[["ring"]], ring_width = 3.5, site_stroke = col[["paper"]],
                site_width = 3, period)

svg <- c(
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="spacc logo">', W, H, W, H),
  "<title>spacc logo</title>",
  sprintf("<style>%s</style>", css),
  "<defs>",
  sprintf('<clipPath id="inner"><polygon points="%s"/></clipPath>', pts_attr(hex_pts(R - 12))),
  "</defs>",
  sprintf('<polygon points="%s" fill="%s"/>', pts_attr(hex_pts(R - 12)), col[["paper"]]),
  '<g clip-path="url(#inner)">',
  ring_svg,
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
message(sprintf("%s: %.0f KB, %d sites", out, file.size(out) / 1024, nrow(sites)))
