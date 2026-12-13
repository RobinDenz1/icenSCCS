
library(ggplot2)

setwd("Z:/Competing_risk/Diverses/SCCS_interval_cens/Plots")

plotdata <- data.frame(
  x = c(30, 10),
  xend = c(110, 50),
  y = c(1, 2),
  kind = c("Y(t)", "A(t)")
)

ggplot(NULL) +
  # main lines
  geom_hline(yintercept=c("A(t)", "Y(t)"), linetype="dashed") +
  geom_segment(data=plotdata, aes(x=x, xend=xend, y=kind, yend=kind),
               linewidth=1) +
  geom_segment(data=NULL, aes(x=c(30, 110), xend=c(30, 110),
                              y=2-0.05, yend=2+0.05),
               linewidth=1) +
  # other annotation
  annotate("text", x=30, y=1, label="Exposure Risk Period",
           vjust=1.5, family="serif", fontface="italic", size=4) +
  annotate("text", x=70, y=2, label="Interval-Censored Event",
           vjust=1.5, family="serif", fontface="italic", size=4) +
  # exposure point
  geom_point(data=NULL, aes(x=10, y="A(t)"), size=4) +
  # plot aesthetics
  theme_minimal() +
  scale_x_continuous(breaks=seq(0, 120, 20), limits=c(0, 120)) +
  labs(x="Time", y=NULL)
ggsave("sccs_int_cens_raw1.pdf", width=6, height=4)

ggplot(NULL) +
  annotate("rect", xmin=c(0, 50), xmax=c(10, 120), ymin=-Inf, ymax=Inf,
           fill="#80FF00", alpha=0.3) +
  annotate("rect", xmin=10, xmax=50, ymin=-Inf, ymax=Inf,
           fill="#FF0000", alpha=0.3) +
  # main lines
  geom_hline(yintercept=c("A(t)", "Y(t)"), linetype="dashed") +
  geom_segment(data=plotdata, aes(x=x, xend=xend, y=kind, yend=kind),
               linewidth=1) +
  geom_segment(data=NULL, aes(x=c(30, 110), xend=c(30, 110),
                              y=2-0.05, yend=2+0.05),
               linewidth=1) +
  # other annotation
  annotate("text", x=30, y=1, label="Exposure Risk Period",
           vjust=1.5, family="serif", fontface="italic", size=4) +
  annotate("text", x=70, y=2, label="Interval-Censored Event",
           vjust=1.5, family="serif", fontface="italic", size=4) +
  # exposure point
  geom_point(data=NULL, aes(x=10, y="A(t)"), size=4) +
  # plot aesthetics
  theme_minimal() +
  scale_x_continuous(breaks=seq(0, 120, 20), limits=c(0, 120)) +
  labs(x="Time", y=NULL)
ggsave("sccs_int_cens_raw2.pdf", width=6, height=4)

ggplot(NULL) +
  # background colors
  annotate("rect", xmin=c(0, 110), xmax=c(10, 120), ymin=-Inf, ymax=Inf,
           fill="#FF0000", alpha=0.3) +
  annotate("rect", xmin=10, xmax=30, ymin=-Inf, ymax=Inf,
           fill="#80FF00", alpha=0.3) +
  annotate("rect", xmin=30, xmax=50, ymin=-Inf, ymax=Inf,
           fill="#00FFFF", alpha=0.3) +
  annotate("rect", xmin=50, xmax=110, ymin=-Inf, ymax=Inf,
           fill="#8000FF", alpha=0.3) +
  # main lines
  geom_hline(yintercept=c("A(t)", "Y(t)"), linetype="dashed") +
  geom_segment(data=plotdata, aes(x=x, xend=xend, y=kind, yend=kind),
               linewidth=1) +
  geom_segment(data=NULL, aes(x=c(30, 110), xend=c(30, 110),
                              y=2-0.05, yend=2+0.05),
               linewidth=1) +
  # period notation
  annotate("text", x=c(5, 115), y=Inf, label=expression(d["0,0"]),
           vjust=1.5, family="serif", fontface="italic", size=5) +
  annotate("text", x=20, y=Inf, label=expression(d["1,0"]),
           vjust=1.5, family="serif", fontface="italic", size=5) +
  annotate("text", x=40, y=Inf, label=expression(d["1,1"]),
           vjust=1.5, family="serif", fontface="italic", size=5) +
  annotate("text", x=80, y=Inf, label=expression(d["0,1"]),
           vjust=1.5, family="serif", fontface="italic", size=5) +
  # other annotation
  annotate("text", x=30, y=1, label="Exposure Risk Period",
           vjust=1.5, family="serif", fontface="italic", size=4) +
  annotate("text", x=70, y=2, label="Interval-Censored Event",
           vjust=1.5, family="serif", fontface="italic", size=4) +
  # exposure point
  geom_point(data=NULL, aes(x=10, y="A(t)"), size=4) +
  # plot aesthetics
  theme_minimal() +
  scale_x_continuous(breaks=seq(0, 120, 20), limits=c(0, 120)) +
  labs(x="Time", y=NULL)
ggsave("sccs_int_cens.pdf", width=6, height=4)

#### simulation baseline hazards ####

time_grid <- seq(0, 1080, 0.1)
n_t <- length(time_grid)

plotdata <- data.frame(
  time = rep(time_grid, 4),
  kind = c(rep("Exposure", n_t), rep("Outcome", n_t*3)),
  type = c(rep("smooth", n_t), rep("constant", n_t),
           rep("piecewise", n_t), rep("smooth", n_t)),
  hazard = c(icenSCCS:::basehaz_exposure(time_grid),
             icenSCCS:::basehaz_constant(time_grid),
             icenSCCS:::basehaz_piecewise(time_grid),
             icenSCCS:::basehaz_smooth(time_grid))
)

# Consistent, colorblind-friendly palette
hazard_colors <- c(
  "constant"  = "#2878B5",  # blue
  "piecewise" = "#D97736",  # orange
  "smooth"    = "#26977A"   # teal
)

ggplot(plotdata, aes(x=time, y=hazard, color=type)) +
  geom_line(linewidth = 0.85, lineend = "round") +
  facet_wrap(~ kind, ncol=1, scales="free_y",
             labeller = as_labeller(c(
               Exposure = "Exposure baseline intensity",
               Outcome  = "Outcome baseline intensity"
             ))
  ) +
  scale_color_manual(
    values = hazard_colors,
    breaks = c("constant", "piecewise", "smooth"),
    labels = c(
      "Constant",
      "Piecewise constant",
      "Smooth"
    )
  ) +
  # Axis formatting
  scale_x_continuous(
    breaks = seq(0, 1080, by = 180),
    expand = expansion(mult = c(0.005, 0.015))
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      accuracy = 0.00001,
      trim = TRUE
    ),
    expand = expansion(mult = c(0.04, 0.10))
  ) +
  labs(
    x = "Time",
    y = "Baseline intensity",
    color = NULL,
    linetype = NULL
  ) +
  
  # Clean publication-style theme
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(
    # Facet strips
    strip.background = element_rect(
      fill = "#F0F3F5",
      color = NA
    ),
    strip.text = element_text(
      size = 12,
      face = "bold",
      color = "#263746",
      margin = margin(t = 9, b = 9)
    ),
    
    # Panel spacing
    panel.spacing = unit(1.3, "lines"),
    
    # Legend
    legend.position = "bottom",
    legend.justification = "center",
    legend.direction = "horizontal",
    legend.text = element_text(
      size = 10,
      color = "#34495E"
    ),
    legend.key.width = unit(1.5, "cm"),
    legend.key.height = unit(0.4, "cm"),
    
    # Margins
    plot.margin = margin(12, 16, 12, 12),
    
    # White background
    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  )
ggsave("sim_basehaz.pdf", width=7, height=5.5)
