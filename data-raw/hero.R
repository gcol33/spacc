# Build the README banner man/figures/spacc-hero.svg.
#
# Sampling sites on the distance rings round a focal point, inside a
# rectangle that cuts the rings off, with species that each occur
# round their own centre, so neighbouring sites share species. On the left,
# the sites coloured by their rank in distance from a red focal point, with
# distance rings; on the right, the accumulation curves of spacc() with 50
# focal points against the random order, in a plot panel as tall as the map.
# The rings drift outward and each site pulses as a ring passes over it, as in
# the logo (data-raw/logo.R), which draws the same picture.
#
# Run from the package root:  Rscript data-raw/hero.R
# Needs ggplot2, svglite and xml2 only here.

suppressMessages(library(ggplot2))
pkgload::load_all(quiet = TRUE)

# The region: a rectangle; species centres are drawn uniformly in it.
set.seed(3)
# Square map of map_size inches.
map_size <- 4.2
curve_w <- 5.2
xlim <- c(-1.51, 1.51)
ylim <- xlim
half_w <- xlim[2] - 0.07
half_h <- ylim[2] - 0.07
draw <- function(k) cbind(runif(k, -half_w, half_w), runif(k, -half_h, half_h))

# Sites on the distance rings round the focal point, irregularly spaced
# along them (data-raw/ring-sites.R), inside the region.
source("data-raw/ring-sites.R")
focus <- c(-0.45, 0)
ring_step <- 0.36
ring_r <- seq(ring_step, 3, ring_step)
pts <- ring_sites(focus, ring_r, spacing = ring_step)
pts <- pts[abs(pts[, 1]) <= half_w & abs(pts[, 2]) <= half_h, ]
n_sites <- nrow(pts)
coords <- data.frame(x = pts[, 1], y = pts[, 2])

# Species: 40, each with a Gaussian occurrence probability round its centre,
# as wide as the ring spacing.
n_species <- 40
centres <- draw(n_species)
d2 <- outer(coords$x, centres[, 1], "-")^2 + outer(coords$y, centres[, 2], "-")^2
species <- matrix(rbinom(length(d2), 1, 0.9 * exp(-d2 / (2 * ring_step^2))), nrow = n_sites)
species <- species[, colSums(species) > 0]
n_species <- ncol(species)

sac <- spacc(species, coords, n_seeds = 50, seed = 1, progress = FALSE)
sac_random <- spacc(species, coords, method = "random", n_seeds = 50, seed = 1,
                    progress = FALSE)

blue <- "#2E6F9E"
red <- "#B5342B"
grey <- "#5C6166"
ink <- "#5C6166"
# The banner is about 360 px wide on a phone, 0.4 of its 900 units, so 24
# units show as about 10 px.
label_pt <- 24
mono <- "Consolas, 'SFMono-Regular', Menlo, monospace"

d <- sqrt((coords$x - focus[1])^2 + (coords$y - focus[2])^2)
coords$rank <- rank(d, ties.method = "first")

ramp <- colorRampPalette(c("#173A57", blue, "#B9D1E6"))(nrow(coords))

# The map in user units (72 per inch), y pointing down.
source("data-raw/ring-animation.R")
map_px <- 72 * map_size
scale_px <- map_px / diff(xlim)
to_px <- function(x, y) cbind((x - xlim[1]) * scale_px, (ylim[2] - y) * scale_px)
focus_px <- to_px(focus[1], focus[2])
corners <- as.matrix(expand.grid(c(0, map_px), c(0, map_px)))
far <- max(sqrt((corners[, 1] - focus_px[1])^2 + (corners[, 2] - focus_px[2])^2))
period <- 4
step_px <- ring_step * scale_px
by_rank <- order(-coords$rank)
paper <- "#F5F6F8"
map_body <- paste(c(
  sprintf("<style>%s</style>",
          ring_css(ring = "#9AA6B3", ring_width = 1.5, site_stroke = paper,
                   site_width = 1, period, pulse = 1.45, prefix = "hero-")),
  sprintf('<rect width="%.1f" height="%.1f" fill="%s"/>', map_px, map_px, paper),
  animated_rings(focus_px, step_px, far, period, prefix = "hero-"),
  animated_sites(to_px(coords$x, coords$y)[by_rank, ], d[by_rank] * scale_px,
                 ramp[coords$rank[by_rank]], r = 4.8, step_px, period, prefix = "hero-"),
  sprintf('<circle cx="%.1f" cy="%.1f" r="6.5" fill="%s" stroke="%s" stroke-width="1.5"/>',
          focus_px[1], focus_px[2], red, paper)), collapse = "\n")
map_svg <- list(body = map_body, viewbox = sprintf("0 0 %.1f %.1f", map_px, map_px))

curve_band <- function(obj, label) {
  st <- .curve_stats(obj$curves)
  data.frame(sites = seq_len(ncol(obj$curves)), mean = st$mean,
             lower = st$lower, upper = st$upper, order = label)
}
bands <- rbind(curve_band(sac, "spatial"), curve_band(sac_random, "random"))
cols <- c(spatial = blue, random = grey)

spatial_mean <- bands$mean[bands$order == "spatial"]
random_mean <- bands$mean[bands$order == "random"]
rnd_x <- round(0.34 * n_sites)
lab_x <- round(0.42 * n_sites)
labels <- data.frame(
  sites = c(lab_x + 1, 0.06 * n_sites),
  species = c(spatial_mean[lab_x] - 0.14 * n_species, random_mean[rnd_x] + 0.17 * n_species),
  order = c("spatial", "random"), text = c("spatial walk", "random
order"))

curves <- ggplot(bands, aes(sites)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = order), alpha = 0.18) +
  geom_line(aes(y = mean, colour = order), linewidth = 1.1) +
  geom_text(data = labels, aes(sites, species, label = text, colour = order),
            hjust = 0, size = label_pt / .pt, lineheight = 0.9, fontface = "bold") +
  scale_colour_manual(values = cols, guide = "none") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_x_continuous(breaks = c(1, seq(20, 100, 20)), expand = expansion(c(0, 0.02))) +
  scale_y_continuous(breaks = seq(0, n_species, 10), limits = c(0, 1.15 * n_species),
                     expand = expansion(c(0, 0))) +
  labs(x = "sites added", y = "species") +
  theme_minimal(base_size = 17) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.line = element_line(colour = "#C3CAD2", linewidth = 0.5),
        axis.title = element_text(colour = ink, size = label_pt),
        axis.text = element_blank(),
        plot.margin = margin(0, 6, 6, 6))

# Renders a plot with svglite and returns its children for nesting.
svg_body <- function(p, width, height) {
  path <- tempfile(fileext = ".svg")
  ggsave(path, p, device = svglite::svglite, width = width, height = height,
         bg = "transparent", fix_text_size = FALSE,
         system_fonts = list(sans = "Arial"))
  on.exit(unlink(path))
  doc <- xml2::read_xml(path)
  list(body = paste(as.character(xml2::xml_children(doc)), collapse = "\n"),
       viewbox = xml2::xml_attr(doc, "viewBox"))
}
nest <- function(part, x, y, w, h) sprintf(
  '<svg x="%.1f" y="%.1f" width="%.1f" height="%.1f" viewBox="%s">%s</svg>',
  x, y, w, h, part$viewbox, part$body)

# The curve plot is as tall as the map plus what stands below its panel (the
# axis title and margin), so the panel itself is as tall as the map.
below_panel <- function(p) {
  path <- tempfile(fileext = ".svg")
  svglite::svglite(path, width = 5, height = 5, system_fonts = list(sans = "Arial"))
  on.exit({ dev.off(); unlink(path) })
  heights <- ggplotGrob(p)$heights
  sum(grid::convertHeight(heights[grid::unitType(heights) != "null"], "in", valueOnly = TRUE))
}
curve_h <- map_size + below_panel(curves)
curve_svg <- svg_body(curves, curve_w, curve_h)

# Frame in user units.
W <- 900
pad <- 10.8
H <- ceiling(72 * curve_h + 2 * pad)
map_x <- 18
curve_x <- W - 72 * curve_w - pad

label_x <- (map_x + map_px + curve_x) / 2
label_y <- pad + map_px / 2 - 8
arrow_y <- label_y + 24

# Sites at which a mean curve first reaches the given share of the species.
reach <- function(obj, share) which(colMeans(obj$curves) >= share * n_species)[1]
all_sp <- c(reach(sac, 1 - 1e-9), reach(sac_random, 1 - 1e-9))
all_sp[is.na(all_sp)] <- n_sites
alt <- paste0(
  sprintf("%d sampling sites on distance rings round a red focal point, inside a rectangle that cuts the rings off, coloured from dark to light blue ", n_sites),
  "by their distance from that point. ",
  sprintf("On the right, two mean species accumulation curves from spacc(): the spatial curve over 50 focal points, "),
  sprintf("walking out from each point to its nearest sites, reaches 90%% of the %d species ", n_species),
  sprintf("after %d sites and all of them after %d; the random-order curve reaches 90%% after %d sites ",
          reach(sac, 0.9), all_sp[1], reach(sac_random, 0.9)),
  sprintf("and all after %d.", all_sp[2]))

svg <- paste0(
  '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" ',
  sprintf('viewBox="0 0 %d %d" width="%d" height="%d" role="img" ', W, H, W, H),
  sprintf('aria-label="%s">', alt),
  sprintf('<marker id="head" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="%s"/></marker>', ink),
  sprintf('<rect width="%d" height="%d" fill="#FFFFFF"/>', W, H),
  nest(map_svg, map_x, pad, map_px, map_px),
  nest(curve_svg, curve_x, pad, 72 * curve_w, 72 * curve_h),
  sprintf('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="%s" font-size="26" font-weight="bold" fill="%s">spacc()</text>',
          label_x, label_y, mono, ink),
  sprintf('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="2.5" marker-end="url(#head)"/>',
          label_x - 52, arrow_y, label_x + 52, arrow_y, ink),
  '</svg>')
svg <- gsub("font-family: \"Arial\";",
            "font-family: \"Segoe UI\", Helvetica, Arial, sans-serif;", svg, fixed = TRUE)

stopifnot(!grepl("Inf|NaN", svg))
writeLines(svg, "man/figures/spacc-hero.svg", useBytes = TRUE)
message(sprintf("%.0f KB\nALT: %s", file.size("man/figures/spacc-hero.svg") / 1024, alt))
