# Build the animated hex logo man/figures/logo.svg.
#
# The 70 soil cores of the oribatid mite survey (vegan::mite.xy, a 10 x 2.6 m
# strip of Sphagnum peat; Borcard & Legendre 1994), with the strip lying
# horizontally across the hex and overfilling it at the sides. Distance rings
# one metre apart spread from a red focal point in the strip and drift
# outward by one ring per cycle, so the loop closes on itself; each core
# pulses as a ring passes over it. Under prefers-reduced-motion the rings
# stand still and the cores do not pulse.
#
# Run from the package root:  Rscript data-raw/logo.R
# Needs vegan only here; it is not a package dependency.

out <- "man/figures/logo.svg"

col <- c(border = "#2B3A4A", paper = "#F5F6F8", strip = "#E3E7EC",
         ring = "#9AA6B3", core = "#2E6F9E", focus = "#B5342B", name = "#2E6F9E")

data(mite.xy, package = "vegan", envir = environment())

# Hex geometry: pointy top, circumradius R, centred in a 520 x 600 viewBox.
W <- 520; H <- 600; R <- 300; cx <- W / 2; cy <- H / 2
hex_pts <- function(r) {
  a <- pi / 2 + (0:5) * pi / 3
  cbind(cx + r * cos(a), cy - r * sin(a))
}
pts_attr <- function(m) paste(sprintf("%.1f,%.1f", m[, 1], m[, 2]), collapse = " ")

# The strip: `unit` viewBox units per metre, its 10 m length along x, centred
# on the hex, its centre line at strip_y. The focal point sits in the strip
# at focus_m (metres along, across).
unit <- 62
strip_y <- 232
focus_m <- c(5.1, 1.3)
to_view <- function(along, across) cbind(cx + unit * (along - 5), strip_y + unit * (across - 1.3))
cores <- to_view(mite.xy$y, mite.xy$x)
strip <- to_view(c(-0.15, 10.15), c(-0.15, 2.75))
focus <- to_view(focus_m[1], focus_m[2])

# Rings every metre. Over one period every ring grows by one step, so the
# last frame is the first; a ring's opacity falls with its radius, and is
# animated with it, so the fading also loops without a jump.
period <- 4
step <- unit
far <- max(sqrt((hex_pts(R)[, 1] - focus[1])^2 + (hex_pts(R)[, 2] - focus[2])^2))
n_rings <- ceiling(far / step) + 1
ring_op <- function(r) round(1 - 0.65 * pmin(r / far, 1), 3)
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

# A core's pulse peaks when a ring passes over it: the rings stand at
# radius step * (j + t / period), so the ring reaches distance d at
# t = period * (d / step mod 1), and the keyframes peak half-way.
d <- sqrt((cores[, 1] - focus[1])^2 + (cores[, 2] - focus[2])^2)
delay <- (0.5 - (d / step) %% 1) %% 1 * period
core_svg <- sprintf('<circle class="core" cx="%.1f" cy="%.1f" r="11" style="animation-delay:-%.2fs"/>',
                    cores[, 1], cores[, 2], delay)

css <- sprintf('
.rings { fill: none; stroke: %1$s; stroke-width: 3; }
.core { fill: %2$s; stroke: %3$s; stroke-width: 3; transform-box: fill-box; transform-origin: center; animation: pulse %4$gs ease-in-out infinite; }
@keyframes pulse { 0%%, 100%% { transform: scale(1); opacity: 0.55; } 50%% { transform: scale(1.25); opacity: 1; } }
.still { display: none; }
@media (prefers-reduced-motion: reduce) { .moving { display: none; } .still { display: inline; } .core { animation: none; } }
', col[["ring"]], col[["core"]], col[["paper"]], period)

svg <- c(
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="spacc logo">', W, H, W, H),
  "<title>spacc logo</title>",
  sprintf("<style>%s</style>", css),
  "<defs>",
  sprintf('<clipPath id="inner"><polygon points="%s"/></clipPath>', pts_attr(hex_pts(R - 12))),
  "</defs>",
  sprintf('<polygon points="%s" fill="%s"/>', pts_attr(hex_pts(R - 12)), col[["paper"]]),
  '<g clip-path="url(#inner)">',
  sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="10" fill="%s"/>',
          strip[1, 1], strip[1, 2], diff(strip[, 1]), diff(strip[, 2]), col[["strip"]]),
  '<g class="rings moving">', moving, "</g>",
  '<g class="rings still">', still, "</g>",
  core_svg,
  sprintf('<circle cx="%.1f" cy="%.1f" r="14" fill="%s" stroke="%s" stroke-width="4"/>',
          focus[1], focus[2], col[["focus"]], col[["paper"]]),
  sprintf('<text x="%.1f" y="%d" text-anchor="middle" font-family="Georgia, \'Times New Roman\', serif" font-style="italic" font-weight="bold" font-size="78" fill="%s" stroke="%s" stroke-width="10" stroke-linejoin="round" paint-order="stroke">spacc</text>',
          cx, 472, col[["name"]], col[["paper"]]),
  "</g>",
  sprintf('<polygon points="%s" fill="none" stroke="%s" stroke-width="18" stroke-linejoin="round"/>', pts_attr(hex_pts(R - 9)), col[["border"]]),
  "</svg>"
)

svg_text <- paste(svg, collapse = "\n")
stopifnot(!grepl("Inf|NaN", svg_text))
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
writeLines(svg, out, useBytes = TRUE)
message(sprintf("%s: %.0f KB, %d rings", out, file.size(out) / 1024, n_rings))
