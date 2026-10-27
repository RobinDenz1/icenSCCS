
library(simDAG)
library(data.table)
library(survival)
library(MatchTime)
library(SimEngine)
library(ggplot2)
library(beepr)
library(splines2)
library(icenSCCS)
library(splines)

#### simulation with varying n and RR
sim <- new_sim()

sim %<>% set_levels(
  rr = 2.5,
  n = 50000,
  method = c("icSCCS_c", "icSCCS_pc", "icSCCS_ms", "SCCS (exact)",
             "SCCS (midpoint)", "SCCS (random)"),
  basehaz = c("constant", "piecewise", "smooth")
)

sim %<>% set_script(function() {
  batch({
    ldata <- sim_example_data(n=L$n, rr=L$rr, basehaz=L$basehaz, risk_period=40,
                              cens_width=120)
  })
  
  if (L$method=="icSCCS_c") {
    out <- icen_sccs(
      exposures = ldata$exposures,
      events = ldata$events_cens,
      id = ".id",
      risk_period = 40,
      max_t = 1000,
      time = ".time",
      basehaz = "constant",
      conf_int = FALSE
    )
  } else if (L$method=="icSCCS_pc") {
    out <- icen_sccs(
      exposures = ldata$exposures,
      events = ldata$events_cens,
      id = ".id",
      risk_period = 40,
      max_t = 1000,
      time = ".time",
      basehaz = "piecewise",
      cuts = seq(0, 1000, 100),
      conf_int = FALSE
    )
  } else if (L$method=="icSCCS_ms") {
    out <- icen_sccs(
      exposures = ldata$exposures,
      events = ldata$events_cens,
      id = ".id",
      risk_period = 40,
      max_t = 1000,
      time = ".time",
      basehaz = "smooth",
      knots = seq(100, 900, 100),
      conf_int = FALSE
    )
  } else if (L$method=="SCCS (exact)") {
    beta <- estimate_sccs(data=ldata$full, spline=TRUE, cuts=seq(0, 1000, 50),
                          df=10)
    out <- list(beta=beta, SE=NA, CI_beta=c(lower=NA, upper=NA))
  } else if (L$method=="SCCS (midpoint)") {
    d_full <- impute_icens(ldata=ldata, risk_period=40, type="midpoint")
    beta <- estimate_sccs(data=d_full, spline=TRUE, cuts=seq(0, 1000, 50),
                          df=10)
    out <- list(beta=beta, SE=NA, CI_beta=c(lower=NA, upper=NA))
  } else if (L$method=="SCCS (random)") {
    d_full <- impute_icens(ldata=ldata, risk_period=40, type="random")
    beta <- estimate_sccs(data=d_full, spline=TRUE, cuts=seq(0, 1000, 50),
                          df=10)
    out <- list(beta=beta, SE=NA, CI_beta=c(lower=NA, upper=NA))
  }
  return(list("beta"=out$beta,
              "SE"=out$SE,
              "CI_beta_l"=out$CI_beta["lower"],
              "CI_beta_u"=out$CI_beta["upper"]))
})

sim %<>% set_config(
  num_sim = 1000,
  packages = c("data.table", "simDAG", "splines2", "icenSCCS", "MatchTime",
               "splines", "survival"),
  batch_levels = c("n", "log_rr", "basehaz"),
  parallel = TRUE,
  n_cores = 8,
  seed = 42
)

sim %<>% run()

beep()

sim$results <- within(sim$results, {
  log_bias <- log(rr) - beta;
  basehaz[basehaz=="constant"] <- "Constant Baseline Hazard";
  basehaz[basehaz=="piecewise"] <- "Piecewise Constant Baseline Hazard";
  basehaz[basehaz=="smooth"] <- "Smooth Baseline Hazard";
  method[method=="icSCCS_c"] <- "IC SCCS\n(const)";
  method[method=="icSCCS_ms"] <- "IC SCCS\n(spline)";
  method[method=="icSCCS_pc"] <- "IC SCCS\n(piecewise)";
  method[method=="SCCS (exact)"] <- "SCCS\n(exact)";
  method[method=="SCCS (midpoint)"] <- "SCCS\n(midpoint)";
  method[method=="SCCS (random)"] <- "SCCS\n(random)";
  method <- factor(method, levels=c("SCCS\n(exact)", "IC SCCS\n(const)",
                                    "IC SCCS\n(piecewise)",
                                    "IC SCCS\n(spline)", "SCCS\n(midpoint)",
                                    "SCCS\n(random)"))
})

# plot results
ggplot(sim$results, aes(x = method, y = log_bias, fill = method)) +
  geom_boxplot(width=0.7, linewidth=0.45, colour="grey25",
               outlier.size=0.8, outlier.alpha=0.6) +
  geom_hline(yintercept=0, linetype="dashed", linewidth=0.7, colour="grey35") +
  facet_wrap(~ basehaz, ncol=1) +
  scale_fill_viridis_d(option="H", begin=0.1, end=0.9) +
  labs(x=NULL, y=expression(beta - hat(beta))) +
  theme_minimal(base_size=16) +
  theme(
    axis.title.y = element_text(size = 15, margin = margin(r = 12)),
    axis.text.x = element_text(size = 12, colour = "grey20"),
    axis.text.y = element_text(size = 12, colour = "grey20"),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 14, face = "bold", colour = "grey20"),
    strip.background = element_rect(fill = "grey94", colour = NA),
    panel.spacing = grid::unit(1.2, "lines"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey87", linewidth = 0.4),
    legend.position = "none",
    plot.margin = margin(15, 20, 15, 15)
  )
ggsave("simulation_results.pdf", width=11, height=8, dpi=300)

#### simulation with growing censoring width

sim <- new_sim()

sim %<>% set_levels(
  log_rr = log(2.5),
  n = c(20000),
  cens_width = c(50, 100, 300, 500)
)

sim %<>% set_script(function() {
  batch({
    data <- create_data(n=L$n, log_rr=L$log_rr, tau=40)
    d_cens <- apply_interval_censoring(data=data, tau=40,
                                       cens_width=L$cens_width)
    d_times <- get_period_data(data=d_cens)
  })
  out <- with(d_times, fit_ic_sccs(a1y1, a0y1, a1y0, a0y0))
  return(out)
})

sim %<>% set_config(
  num_sim = 1000,
  packages = c("data.table", "simDAG", "MatchTime"),
  batch_levels = c("n", "log_rr", "cens_width"),
  parallel = TRUE,
  n_cores = 8,
  seed = 42
)

sim %<>% run()

# plot results
ggplot(sim$results, aes(x=factor(cens_width), y=log_rr - beta,
                        fill=factor(cens_width))) +
  geom_boxplot() +
  geom_hline(yintercept=0, linetype="dashed") +
  theme_minimal() +
  labs(x="Width of interval-censoring", y=expression(theta - hat(theta)))



