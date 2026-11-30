# Build the README banner man/figures/spacc-hero.svg.
#
# Sampling sites on the distance rings round a focal point, inside a disk
# cut off at the top and bottom of the panel, with species that each occur
# round their own centre, so neighbouring sites share species. On the left,
# the sites coloured by their rank in distance from a red focal point, with
# distance rings; on the right, the accumulation curves of spacc() with 50
# focal points against the random order. The logo (data-raw/logo.R) draws
# the same picture.
#
# Run from the package root:  Rscript data-raw/hero.R
# Needs ggplot2, svglite and xml2 only here.

suppressMessages(library(ggplot2))
pkgload::load_all(quiet = TRUE)

# The region: the disk of radius disk_r cut to |y| <= band_h, the panel's
# top and bottom; species centres are drawn uniformly in it.
set.seed(3)
# Map panel as tall as the curve panel: the x range fixes the y range.
map_w <- 5.0
curve_w <- 4.9
curve_h <- 4.2
xlim <- c(-1.8, 1.8)
ylim <- c(-1, 1) * diff(xlim) * curve_h / map_w / 2
disk_r <- 1.75
band_h <- ylim[2] - 0.07
draw <- function(k) {
  p <- matrix(numeric(0), ncol = 2)
  while (nrow(p) < k) {
    q <- cbind(runif(4 * k, -disk_r, disk_r), runif(4 * k, -band_h, band_h))
    p <- rbind(p, q[rowSums(q^2) <= disk_r^2, , drop = FALSE])
  }
  p[seq_len(k), , drop = FALSE]
}
# Sites on the distance rings round the focal point, irregularly spaced
# along them (data-raw/ring-sites.R), inside the region.
source("data-raw/ring-sites.R")
focus <- c(-0.6, 0)
ring_step <- 0.3
ring_r <- seq(ring_step, 3, ring_step)
pts <- ring_sites(focus, ring_r, spacing = ring_step)
pts <- pts[abs(pts[, 2]) <= band_h & rowSums(pts^2) <= disk_r^2, ]
n_sites <- nrow(pts)
coords <- data.frame(x = pts[, 1], y = pts[, 2])

# Species: 40, each with a Gaussian occurrence probability round its centre.
n_species <- 40
centres <- draw(n_species)
d2 <- outer(coords$x, centres[, 1], "-")^2 + outer(coords$y, centres[, 2], "-")^2
species <- matrix(rbinom(length(d2), 1, 0.9 * exp(-d2 / (2 * 0.3^2))), nrow = n_sites)
species <- species[, colSums(species) > 0]
n_species <- ncol(species)

sac <- spacc(species, coords, n_seeds = 50, seed = 1, progress = FALSE)
sac_random <- spacc(species, coords, method = "random", n_seeds = 50, seed = 1,
                    progress = FALSE)

blue <- "#2E6F9E"
red <- "#B5342B"
grey <- "#5C6166"
ink <- "#5C6166"
mono <- "Consolas, 'SFMono-Regular', Menlo, monospace"

d <- sqrt((coords$x - focus[1])^2 + (coords$y - focus[2])^2)
coords$rank <- rank(d, ties.method = "first")

theta <- seq(0, 2 * pi, length.out = 181)
rings <- do.call(rbind, lapply(ring_r[ring_r <= max(d) + 1e-9], function(r) data.frame(
  r = r, x = focus[1] + r * cos(theta), y = focus[2] + r * sin(theta))))
# Rings stop at the region's edge (NA breaks the path).
rings$x[rings$x^2 + rings$y^2 > (disk_r + 0.07)^2] <- NA
# The region's outline, padded by the point radius and cut by the panel
# edges: right arc, left arc.
br <- disk_r + 0.07; bh <- ylim[2]; a <- asin(bh / br)
arc <- function(from, to) {
  t <- seq(from, to, length.out = 40)
  data.frame(x = br * cos(t), y = br * sin(t))
}
band <- rbind(arc(-a, a), arc(pi - a, pi + a))

ramp <- colorRampPalette(c("#173A57", blue, "#B9D1E6"))(nrow(coords))

map <- ggplot() +
  geom_polygon(data = band, aes(x, y), fill = "#F5F6F8", colour = NA) +
  geom_path(data = rings, aes(x, y, group = r), colour = "#C3CAD2",
            linewidth = 0.45) +
  geom_point(data = coords[order(-coords$rank), ], aes(x, y, fill = rank),
             shape = 21, size = 3.8, colour = "white", stroke = 0.5) +
  annotate("point", x = focus[1], y = focus[2], shape = 21, size = 5,
           fill = red, colour = "white", stroke = 0.9) +
  scale_fill_gradientn(colours = ramp, guide = "none") +
  coord_equal(xlim = xlim, ylim = ylim, expand = FALSE) +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

curve_band <- function(obj, label) {
  st <- .curve_stats(obj$curves)
  data.frame(sites = seq_len(ncol(obj$curves)), mean = st$mean,
             lower = st$lower, upper = st$upper, order = label)
}
bands <- rbind(curve_band(sac, "spatial"), curve_band(sac_random, "random"))
cols <- c(spatial = blue, random = grey)

spatial_mean <- bands$mean[bands$order == "spatial"]
random_mean <- bands$mean[bands$order == "random"]
rnd_x <- round(0.5 * n_sites)
lab_x <- round(0.42 * n_sites)
labels <- data.frame(
  sites = c(lab_x, 0.05 * n_sites),
  species = c(spatial_mean[lab_x] - 0.1 * n_species, random_mean[rnd_x] + 0.03 * n_species),
  order = c("spatial", "random"), text = c("spatial walk", "random order"))

curves <- ggplot(bands, aes(sites)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = order), alpha = 0.18) +
  geom_line(aes(y = mean, colour = order), linewidth = 1.1) +
  geom_text(data = labels, aes(sites, species, label = text, colour = order),
            hjust = 0, size = 6.4, fontface = "bold") +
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
        axis.title = element_text(colour = ink, size = 23),
        axis.text = element_blank(),
        plot.margin = margin(6, 6, 6, 6))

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

# Frame in user units (72 per inch, as svglite writes).
width_in <- 12.5
height_in <- 4.5
W <- 72 * width_in
H <- 72 * height_in

map_h <- map_w * diff(ylim) / diff(xlim)
map_svg <- svg_body(map, map_w, map_h)
curve_svg <- svg_body(curves, curve_w, curve_h)

map_x <- 0.25 * 72
map_y <- (H - 72 * map_h) / 2
curve_x <- W - 72 * curve_w - 0.15 * 72
curve_y <- (H - 72 * curve_h) / 2

label_x <- (map_x + 72 * map_w + curve_x) / 2
label_y <- H / 2 - 8
arrow_y <- label_y + 24

# Sites at which a mean curve first reaches the given share of the species.
reach <- function(obj, share) which(colMeans(obj$curves) >= share * n_species)[1]
all_sp <- c(reach(sac, 1 - 1e-9), reach(sac_random, 1 - 1e-9))
all_sp[is.na(all_sp)] <- n_sites
alt <- paste0(
  sprintf("%d sampling sites on distance rings round a red focal point, inside a disk cut off at the top and bottom, coloured from dark to light blue ", n_sites),
  "by their distance from that point. ",
  sprintf("On the right, the mean species accumulation curve over 50 focal points from spacc(), "),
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
  nest(map_svg, map_x, map_y, 72 * map_w, 72 * map_h),
  nest(curve_svg, curve_x, curve_y, 72 * curve_w, 72 * curve_h),
  sprintf('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="%s" font-size="30" font-weight="bold" fill="%s">spacc()</text>',
          label_x, label_y, mono, ink),
  sprintf('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="2.5" marker-end="url(#head)"/>',
          label_x - 55, arrow_y, label_x + 55, arrow_y, ink),
  '</svg>')
svg <- gsub("font-family: \"Arial\";",
            "font-family: \"Segoe UI\", Helvetica, Arial, sans-serif;", svg, fixed = TRUE)

stopifnot(!grepl("Inf|NaN", svg))
writeLines(svg, "man/figures/spacc-hero.svg", useBytes = TRUE)
message(sprintf("%.0f KB\nALT: %s", file.size("man/figures/spacc-hero.svg") / 1024, alt))
