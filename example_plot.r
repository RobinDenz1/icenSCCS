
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

