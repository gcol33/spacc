# Build the README banner man/figures/spacc-hero.svg.
#
# The 70 soil cores of the oribatid mite survey (vegan::mite, a 10 x 2.6 m
# strip of Sphagnum peat, 35 species; Borcard & Legendre 1994), drawn with the
# strip lying horizontally. On the left, the cores of one focal point coloured
# by their rank in distance from it, with rings every metre; on the right, the
# accumulation curves of spacc() with 50 focal points against the random
# order.
#
# Run from the package root:  Rscript data-raw/hero.R
# Needs vegan, ggplot2, svglite and xml2 only here; vegan is not a dependency.

suppressMessages(library(ggplot2))
pkgload::load_all(quiet = TRUE)

data(mite, mite.xy, package = "vegan", envir = environment())
coords <- data.frame(x = mite.xy$y, y = mite.xy$x)

sac <- spacc(mite, coords, n_seeds = 50, seed = 1, progress = FALSE)
sac_random <- spacc(mite, coords, method = "random", n_seeds = 50, seed = 1,
                    progress = FALSE)

blue <- "#2E6F9E"
red <- "#B5342B"
grey <- "#5C6166"
ink <- "#5C6166"
mono <- "Consolas, 'SFMono-Regular', Menlo, monospace"

# The focal point drawn on the map: the one nearest the strip's centre line
# at a quarter of its length, so the rings spread over most of the strip.
fp <- sac$focal_points
pick <- which.min((fp$x - 2.6)^2 + (fp$y - 1.3)^2)
focus <- unlist(fp[pick, c("x", "y")])
d <- sqrt((coords$x - focus[1])^2 + (coords$y - focus[2])^2)
coords$rank <- rank(d, ties.method = "first")

pad <- 0.9
xlim <- c(0, 10) + c(-0.15, 0.15)
ylim <- c(0, 2.6) + c(-pad, pad)
ring_r <- seq_len(ceiling(max(abs(c(xlim - focus[1], ylim - focus[2]))) * sqrt(2)))
theta <- seq(0, 2 * pi, length.out = 181)
rings <- do.call(rbind, lapply(ring_r, function(r) data.frame(
  r = r, x = focus[1] + r * cos(theta), y = focus[2] + r * sin(theta))))

ramp <- colorRampPalette(c("#1B4566", blue, "#BCD2E4"))(nrow(coords))

map <- ggplot() +
  annotate("rect", xmin = 0, xmax = 10, ymin = 0, ymax = 2.6,
           fill = "#F5F6F8", colour = NA) +
  geom_path(data = rings, aes(x, y, group = r), colour = "#C3CAD2",
            linewidth = 0.45) +
  geom_point(data = coords[order(-coords$rank), ], aes(x, y, fill = rank),
             shape = 21, size = 3.8, colour = "white", stroke = 0.5) +
  annotate("point", x = focus[1], y = focus[2], shape = 21, size = 4.6,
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

labels <- data.frame(
  sites = c(30, 4), species = c(17, 38.5), order = c("spatial", "random"),
  text = c("spatial walk", "random order"))

curves <- ggplot(bands, aes(sites)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = order), alpha = 0.18) +
  geom_line(aes(y = mean, colour = order), linewidth = 1.1) +
  geom_text(data = labels, aes(sites, species, label = text, colour = order),
            hjust = 0, size = 5.6, fontface = "bold") +
  scale_colour_manual(values = cols, guide = "none") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_x_continuous(breaks = c(1, 20, 40, 60), expand = expansion(c(0, 0.02))) +
  scale_y_continuous(breaks = c(0, 10, 20, 30), limits = c(0, 40),
                     expand = expansion(c(0, 0))) +
  labs(x = "sites added", y = "species") +
  theme_minimal(base_size = 17) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E3E6EA", linewidth = 0.4),
        axis.title = element_text(colour = ink),
        axis.text = element_text(colour = ink),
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

map_w <- 5.6
map_h <- map_w * diff(ylim) / diff(xlim)
curve_w <- 4.9
curve_h <- 4.2
map_svg <- svg_body(map, map_w, map_h)
curve_svg <- svg_body(curves, curve_w, curve_h)

map_x <- 0.25 * 72
map_y <- (H - 72 * map_h) / 2
curve_x <- W - 72 * curve_w - 0.15 * 72
curve_y <- (H - 72 * curve_h) / 2

label_x <- (map_x + 72 * map_w + curve_x) / 2
label_y <- H / 2 - 8
arrow_y <- label_y + 24

alt <- paste(
  "The 70 soil cores of an oribatid mite survey in a 10 by 2.6 metre strip,",
  "coloured from dark to light blue by their distance from a red focal point,",
  "with distance rings every metre. On the right, the mean species",
  "accumulation curve over 50 focal points from spacc(), walking out",
  "from each point to its nearest cores, reaches all 35 species after 58 cores; the random-order",
  "curve reaches them after 31.")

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
message(sprintf("focal point %d at (%.2f, %.2f); %.0f KB", pick, focus[1], focus[2],
                file.size("man/figures/spacc-hero.svg") / 1024))
