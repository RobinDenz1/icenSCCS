
library(ggplot2)

## Generate data
time <- seq(0, 1000, by = 1)

# Smooth and constant hazards
df_continuous <- data.frame(
  time = time,
  constant = basehaz_constant(time) * 1e5,
  smooth = basehaz_smooth(time) * 1e5
)

# Piecewise-constant hazard: evaluate at interval boundaries
df_piecewise <- data.frame(
  time = seq(0, 1000, by = 100)
)
df_piecewise$hazard <- basehaz_piecewise(df_piecewise$time) * 1e5


## Plot
ggplot() +
  # Constant hazard
  geom_line(
    data = df_continuous,
    aes(x = time, y = constant, color = "Constant"),
    linewidth = 1.2,
    linetype = "dashed"
  ) +
  # Smooth hazard
  geom_line(
    data = df_continuous,
    aes(x = time, y = smooth, color = "Smooth"),
    linewidth = 1.4
  ) +
  # Piecewise-constant hazard
  geom_step(
    data = df_piecewise,
    aes(x = time, y = hazard, color = "Piecewise constant"),
    linewidth = 1.3,
    direction = "hv"
  ) +
  scale_color_manual(
    values = c(
      "Constant" = "#0072B2",
      "Smooth" = "#D55E00",
      "Piecewise constant" = "#009E73"
    ),
    breaks = c("Constant", "Smooth", "Piecewise constant")
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    limits = c(0, 1000),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, 2, by = 0.5),
    limits = c(0, 2.1),
    labels = scales::label_number(accuracy = 0.1),
    expand = c(0, 0)
  ) +
  labs(
    x = "Time",
    y = expression("Baseline hazard (" * 10^{-5} * " per time unit)"),
    color = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, color = "grey25"),
    legend.position = "bottom",
    legend.text = element_text(size = 13),
    legend.key.width = grid::unit(1.8, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(
      color = "grey88", linewidth = 0.4
    ),
    panel.grid.major.y = element_line(
      color = "grey88", linewidth = 0.4
    ),
    plot.margin = margin(10, 15, 10, 15)
  )
ggsave(
  "baseline_hazards.pdf",
  width = 10,
  height = 6,
  dpi = 300
)




