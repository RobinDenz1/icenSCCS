
library(ggplot2)
library(hexSticker)

navy   <- "#1B2F4B"
orange <- "#F2A541"
cream  <- "#F7F3E8"
teal   <- "#5BC0BE"

palettes <- list(
  # Deep violet, coral window, mint interval
  violet = list(bg = "#2D1B4E", axis = "#F5EFFF", window = "#FF7F6B",
                event = "#7FDBCA", border = "#FF7F6B"),
  
  # Dark green, amber window, fresh green interval
  forest = list(bg = "#12372A", axis = "#F4F1DE", window = "#E9B44C",
                event = "#9EE493", border = "#E9B44C"),
  
  # Near-black blue, hot pink-red window, cyan interval
  neon   = list(bg = "#1A1A2E", axis = "#EAEAEA", window = "#E94560",
                event = "#4CC9F0", border = "#E94560"),
  
  # Light version, good for white READMEs and pkgdown
  light  = list(bg = "#FAF7F0", axis = "#1B2F4B", window = "#E4572E",
                event = "#2E86AB", border = "#1B2F4B")
)

pal <- palettes$light # switch here

navy <- pal$bg        # used for hex fill and the event dot fill
cream <- pal$axis     # time axis, ticks, package name
orange <- pal$window  # risk window
teal <- pal$event     # event interval

tick_x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9)

p <- ggplot() +
  # risk window (exposure period)
  annotate("rect", xmin = 4, xmax = 7, ymin = -0.55, ymax = 0.55,
           fill = orange, alpha = 0.9) +
  # time axis with arrowhead
  annotate("segment", x = 0, xend = 10.2, y = 0, yend = 0,
           colour = cream, linewidth = 0.6, lineend = "round",
           arrow = arrow(length = unit(0.06, "inches"), type = "closed")) +
  # small tick marks along the axis
  annotate("segment", x = tick_x, xend = tick_x, y = -0.15, yend = 0.15,
           colour = cream, linewidth = 0.5) +
  # interval-censored event: starts inside the risk window, ends after it
  annotate("segment", x = 6, xend = 8.5, y = 1.5, yend = 1.5,
           colour = teal, linewidth = 1) +
  annotate("segment", x = 6, xend = 6, y = 1.2, yend = 1.8,
           colour = teal, linewidth = 1, lineend = "round") +
  annotate("segment", x = 8.5, xend = 8.5, y = 1.2, yend = 1.8,
           colour = teal, linewidth = 1, lineend = "round") +
  # event time lies somewhere within the interval
  annotate("point", x = 7.5, y = 1.5, shape = 21, size = 1.2,
           fill = navy, colour = teal, stroke = 1.2) +
  coord_cartesian(xlim = c(-0.3, 10.8), ylim = c(-1.2, 2.1)) +
  theme_void() +
  theme_transparent()

sticker(
  p,
  package = "icenSCCS",
  p_size = 30,
  p_color = cream,
  p_y = 1.5,
  p_fontface = "bold",
  s_x = 1,
  s_y = 0.78,
  s_width = 1.55,
  s_height = 1.0,
  h_fill = navy,
  h_color = orange,
  h_size = 1.5,
  filename = "man/figures/logo.png",
  dpi = 600
)
