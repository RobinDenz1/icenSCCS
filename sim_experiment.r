
library(simDAG)
library(data.table)
library(survival)
library(MatchTime)
library(SimEngine)
library(ggplot2)
library(icenReg)

## generates a single dataset
create_data <- function(n_sim, tau, log_rr) {

  # define DAG
  dag <- empty_dag() +
    node("U", type="rnorm") +
    node_td("A", type="next_time", formula= ~ log(0.001) + U*log(2),
            link="log", event_duration=tau, immunity_duration=Inf) +
    node_td("Y", type="next_time",
            formula= ~ log(0.00001) + U*log(3) + A*eval(log_rr),
            link="log", event_duration=1, immunity_duration=Inf)

  # generate data
  data <- sim_discrete_event(dag, n_sim=n_sim, max_t=1000,
                             censor_at_max_t=TRUE, target_event="Y")
  return(data)
}

#### simulation with varying n and RR
sim <- new_sim()

sim %<>% set_levels(
  #log_rr = log(c(0.5, 1, 1.5, 2.5, 5)),
  #n = c(5000, 10000, 20000)
  log_rr = log(2.5),
  n = 20000,
  weights = c(TRUE, FALSE)
)

sim %<>% set_script(function() {
  batch({
    data <- create_data(n=L$n, log_rr=L$log_rr, tau=40)
    d_cens <- apply_interval_censoring(data=data, tau=40, cens_width=100)
    d_times <- get_period_data(data=d_cens, weighted=L$weights)
  })
  out <- with(d_times, fit_ic_sccs(a1y1, a0y1, a1y0, a0y0))
  return(out)
})

sim %<>% set_config(
  num_sim = 1000,
  packages = c("data.table", "simDAG", "MatchTime"),
  batch_levels = c("n", "log_rr", "weights"),
  parallel = TRUE,
  n_cores = 8,
  seed = 42
)

sim %<>% run()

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



