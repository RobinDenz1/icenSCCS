
library(simDAG)
library(data.table)
library(survival)
library(MatchTime)
library(SimEngine)
library(ggplot2)
library(beepr)
library(splines2)
library(icenSCCS)

#### simulation with varying n and RR
sim <- new_sim()

sim %<>% set_levels(
  #log_rr = log(c(0.5, 1, 1.5, 2.5, 5)),
  #n = c(5000, 10000, 20000)
  rr = 2.5,
  n = 50000,
  method = c("icSCCS_c", "icSCCS_pc", "icSCCS_ms"),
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
    # TODO: code using exact event times
  } else if (L$method=="SCCS (midpoint)") {
    # TODO: code using regular SCCS with midpoint imputation
  } else if (L$method=="SCCS (random)") {
    # TODO: code using regular SCCS with random imputation in interval
  }
  return(list("beta"=out$beta,
              "SE"=out$SE,
              "CI_beta_l"=out$CI_beta["lower"],
              "CI_beta_u"=out$CI_beta["upper"]))
})

sim %<>% set_config(
  num_sim = 1000,
  packages = c("data.table", "simDAG", "splines2", "icenSCCS"),
  batch_levels = c("n", "log_rr", "basehaz"),
  parallel = TRUE,
  n_cores = 8,
  seed = 42
)

sim %<>% run()

beep()

sim$results <- within(sim$results, {
  log_bias <- log(rr) - beta;
})

ggplot(sim$results, aes(x=method, y=log_bias, fill=method)) +
  geom_boxplot() +
  geom_hline(yintercept=0, linetype="dashed") +
  facet_wrap(~ basehaz) +
  theme_minimal() +
  labs(x=NULL, y=expression(beta - hat(beta))) +
  theme(legend.position="none")
ggsave("sim_results.pdf", width=8, height=5)

# plot results
ggplot(sim$results, aes(x=factor(n), y=log_rr - beta, fill=factor(n))) +
  geom_boxplot() +
  facet_wrap(~ exp(log_rr)) +
  theme_minimal() +
  labs(x="n", y=expression(theta - hat(theta)))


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



