
library(simDAG)
library(data.table)
library(survival)
library(MatchTime)
library(SimEngine)
library(ggplot2)
library(icenReg)
library(beepr)
library(splines2)

prob_Y <- function(data, log_rr) {
  base_p <- fcase(
    data$.time < 100, 0.00001,
    data$.time >= 100 & data$.time < 200, 0.001,
    data$.time >= 200 & data$.time < 300, 0.0000001,
    data$.time >= 300 & data$.time < 400, 0.0001,
    data$.time >= 400 & data$.time < 500, 0.00005,
    data$.time >= 500 & data$.time < 600, 0.0005,
    data$.time >= 600 & data$.time < 700, 0.000001,
    data$.time >= 700 & data$.time < 800, 0.00001,
    data$.time >= 800 & data$.time < 900, 0.0000001,
    data$.time >= 900, 0.0001
  )
  
  p <- base_p * 0.1 * 3^data$U * exp(log_rr)^data$A
  return(p)
}

## generates a single dataset
create_data <- function(n_sim, tau, log_rr, scenario=1) {

  # define DAG
  if (scenario==1) {
    dag <- empty_dag() +
      node("U", type="rnorm") +
      node_td("A", type="next_time", formula= ~ log(0.001) + U*log(2),
              link="log", event_duration=tau, immunity_duration=Inf) +
      node_td("Y", type="next_time",
              formula= ~ log(0.00001) + U*log(3) + A*eval(log_rr),
              link="log", event_duration=1, immunity_duration=Inf)
    
    data <- sim_discrete_event(dag, n_sim=n_sim, max_t=1000,
                               censor_at_max_t=TRUE, target_event="Y")
  } else if (scenario==2) {
    dag <- empty_dag() +
      node("U", type="rbernoulli") +
      node_td("A", type="next_time", formula= ~ log(0.001) + U*log(2),
              link="log", event_duration=tau, immunity_duration=Inf) +
      node_td("Y", type="next_time", prob_fun=prob_Y, distr_fun=rtexp,
              event_duration=1, immunity_duration=Inf, log_rr=log_rr)
    
    data <- sim_discrete_event(dag, n_sim=n_sim, max_t=1000,
                               censor_at_max_t=TRUE, target_event="Y",
                               redraw_at_t = seq(100, 900, 100))
  }
  
  return(data)
}

#### simulation with varying n and RR
sim <- new_sim()

sim %<>% set_levels(
  #log_rr = log(c(0.5, 1, 1.5, 2.5, 5)),
  #n = c(5000, 10000, 20000)
  log_rr = log(2.5),
  n = 20000,
  method = c("icSCCS", "icSCCS_pc", "icSCCS_ms"),
  scenario = c(1, 2)
)

sim %<>% set_script(function() {
  batch({
    data <- create_data(n=L$n, log_rr=L$log_rr, tau=40, scenario=L$scenario)
    ltimes <- extract_times(data)
    ltimes$d_events <- apply_interval_censoring(ltimes$d_events, cens_width=120)
  })
  
  # dataset required for piece-wise constant / spline based SCCS
  if (L$method %in% c("icSCCS_pc", "icSCCS_ms")) {
    d_full_cut <- get_full_start_stop(
      d_exposures = copy(ltimes$d_exposures),
      d_events = copy(ltimes$d_events),
      tau = 40,
      cuts = seq(0, 1000, 100)
    )
  }
  
  if (L$method=="icSCCS_pc") {
    d_periods <- get_period_data(d_full_cut)
    out <- fit_ic_sccs_pcbh(d_periods, K=10)$beta
  } else if (L$method=="icSCCS_ms") {
    d_mspline <- get_mspline_data(d_full_cut, knots=seq(100, 900, 100))
    out <- fit_ic_sccs_mspline(d_mspline)$beta
  } else if (L$method=="icSCCS") {
    d_full <- get_full_start_stop(
      d_exposures = copy(ltimes$d_exposures),
      d_events = copy(ltimes$d_events),
      tau = 40
    )
    d_periods <- get_period_data(d_full)
    out <- with(d_periods,
                fit_ic_sccs_const(d00=d00, d01=d01, d10=d10, d11=d11)$beta)
  } else if (L$method=="SCCS (exact)") {
    # TODO: code using exact event times
  } else if (L$method=="SCCS (midpoint)") {
    # TODO: code using regular SCCS with midpoint imputation
  } else if (L$method=="SCCS (random)") {
    # TODO: code using regular SCCS with random imputation in interval
  }
  return(list("beta"=out))
})

sim %<>% set_config(
  num_sim = 1000,
  packages = c("data.table", "simDAG", "MatchTime", "splines2"),
  batch_levels = c("n", "log_rr", "scenario"),
  parallel = TRUE,
  n_cores = 8,
  seed = 42
)

sim %<>% run()

beep()

sim$results <- within(sim$results, {
  log_bias <- log_rr - beta;
  scenario <- paste0("Scenario ", scenario);
})

ggplot(subset(sim$results, log_bias < 7),
       aes(x=method, y=log_bias, fill=method)) +
  geom_boxplot() +
  geom_hline(yintercept=0, linetype="dashed") +
  facet_wrap(~ scenario) +
  theme_minimal() +
  labs(x="Baseline hazard modelled", y=expression(theta - hat(theta))) +
  theme(legend.position="none")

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



