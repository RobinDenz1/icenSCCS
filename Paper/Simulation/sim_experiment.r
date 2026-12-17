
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

source("./Paper/Simulation/sim_helpers.r")

## main simulation function
run_simulation <- function(n_sim, n_repeats, irr, methods, basehaz,
                           risk_period, cens_width, cens_scenario, conf_int,
                           n_cores, seed) {
  
  # annoying needed fix, because otherwise run() fails
  # due to scoping issues
  global_funs <- ls(envir = .GlobalEnv)
  global_funs <- global_funs[
    vapply(global_funs, function(x) is.function(get(x, envir=.GlobalEnv)),
           logical(1))
  ]
  
  for (name in global_funs) {
    assign(name, get(name, envir=.GlobalEnv), envir=environment())
  }
  
  # run simulation
  sim <- new_sim()
  
  sim %<>% set_levels(
    irr = irr,
    n = n_sim,
    risk_period = risk_period,
    cens_width = cens_width,
    cens_scenario = cens_scenario,
    method = methods,
    basehaz = basehaz,
    conf_int = conf_int
  )
  
  sim %<>% set_script(function() {
    batch({
      ldata <- sim_example_data(n=L$n, irr=L$irr, basehaz=L$basehaz,
                                risk_period=L$risk_period,
                                cens_width=L$cens_width, max_t=1080,
                                keep_overlap_events=TRUE)
      
      if (L$cens_scenario!="S0") {
        
        # extract all cases
        d_cases <- unique(
          ldata$full[ldata$full$.id %in% ldata$events$.id, ][, c(".id", "U")]
        )
        
        # generate visits
        if (L$cens_scenario=="S1") {
          d_visits <- sim_visits(d_cases, max_t=1080, mean_gap=72)
        } else if (L$cens_scenario=="S2") {
          d_visits <- sim_visits(d_cases, max_t=1080, mean_gap=120,
                                 gamma_U=log(2))
        } else if (L$cens_scenario=="S3") {
          d_visits <- sim_visits(d_cases, max_t=1080, mean_gap=72,
                                 p_exp=0.8, d_exposures=ldata$exposures)
        } else if (L$cens_scenario=="S4a") {
          d_visits <- sim_visits(d_cases, max_t=1080, mean_gap=93.6,
                                 p_event=0.5, d_events=ldata$events)
        } else if (L$cens_scenario=="S4b") {
          d_visits <- sim_visits(d_cases, max_t=1080, mean_gap=133,
                                 p_event=1, d_events=ldata$events)
        }
        
        # apply visits to get interval-censored events
        ldata$events_cens <- visits_to_intervals(
          d_events = ldata$events,
          d_visits = d_visits,
          max_t = 1080
        )
      }
    })
    
    cuts_regular <- c(seq(0, 1080, 50), 1080)
    
    if (L$method=="icSCCS_c") {
      out <- icen_sccs(
        exposures = ldata$exposures,
        events = ldata$events_cens,
        id = ".id",
        risk_period = L$risk_period,
        obs_start = 0,
        obs_end = 1080,
        time = ".time",
        basehaz = "constant",
        conf_int = L$conf_int,
        maxit = 2000,
        reltol = 1e-12
      )
    } else if (L$method=="icSCCS_pc") {
      out <- icen_sccs(
        exposures = ldata$exposures,
        events = ldata$events_cens,
        id = ".id",
        risk_period = L$risk_period,
        obs_start = 0,
        obs_end = 1080,
        time = ".time",
        basehaz = "piecewise",
        cuts = c(seq(0, 1000, 100), 1080),
        conf_int = L$conf_int,
        maxit = 2000,
        reltol = 1e-12
      )
    } else if (L$method=="icSCCS_ms") {
      out <- icen_sccs(
        exposures = ldata$exposures,
        events = ldata$events_cens,
        id = ".id",
        risk_period = L$risk_period,
        obs_start = 0,
        obs_end = 1080,
        time = ".time",
        basehaz = "smooth",
        knots = seq(100, 1000, 100),
        conf_int = L$conf_int,
        maxit = 2000,
        reltol = 1e-12
      )
    } else if (L$method=="SCCS (exact)") {
      out <- estimate_sccs(data=ldata$full, spline=TRUE,
                           cuts=seq(0, 1100, 50), df=10, conf_int=L$conf_int)
    } else if (L$method=="SCCS (midpoint)") {
      d_full <- impute_icens(ldata=ldata, risk_period=L$risk_period,
                             type="midpoint", max_t=1080)
      out <- estimate_sccs(data=d_full, spline=TRUE,
                           cuts=cuts_regular,
                           df=10, conf_int=L$conf_int)
    } else if (L$method=="SCCS (random)") {
      d_full <- impute_icens(ldata=ldata, risk_period=L$risk_period,
                             type="random", max_t=1080)
      out <- estimate_sccs(data=d_full, spline=TRUE, cuts=cuts_regular,
                           df=10, conf_int=L$conf_int)
    } else if (L$method=="SCCS (left)") {
      d_full <- impute_icens(ldata=ldata, risk_period=L$risk_period,
                             type="start", max_t=1080)
      out <- estimate_sccs(data=d_full, spline=TRUE, cuts=cuts_regular,
                           df=10, conf_int=L$conf_int)
    } else if (L$method=="SCCS (right)") {
      d_full <- impute_icens(ldata=ldata, risk_period=L$risk_period,
                             type="stop", max_t=1080)
      out <- estimate_sccs(data=d_full, spline=TRUE, cuts=cuts_regular,
                           df=10, conf_int=L$conf_int)
    }
    
    if (L$conf_int) {
      out <- list("beta"=out$beta,
                  "se"=out$SE,
                  "ci_lower"=out$CI_beta["lower"],
                  "ci_upper"=out$CI_beta["upper"])
    } else {
      out <- list("beta"=out$beta)
    }
    
    return(out)
  })
  
  sim %<>% set_config(
    num_sim = n_repeats,
    packages = c("data.table", "simDAG", "splines2", "icenSCCS", "MatchTime",
                 "splines", "survival"),
    batch_levels = c("n", "irr", "basehaz", "cens_width", "risk_period",
                     "cens_scenario"),
    parallel = n_cores > 1,
    n_cores = n_cores,
    seed = seed
  )
  
  sim %<>% run()
  
  return(sim)
}

## run a single very large simulation to check expected number of
## individuals with events and individuals with exposure + event
get_expected_numbers <- function(n_sim, n_repeats, irr, basehaz, risk_period,
                                 max_t=1080) {
  
  out <- vector(mode="list", length=n_repeats)
  for (i in seq_len(n_repeats)) {
    
    ldata <- sim_example_data(n=n_sim, irr=irr, risk_period=risk_period,
                              basehaz=basehaz, max_t=max_t)
    
    n_with_event <- uniqueN(ldata$events$.id)
    n_with_exposure <- uniqueN(ldata$exposures$.id)
    n_with_event_and_exposure <- length(intersect(ldata$events$.id,
                                                  ldata$exposures$.id))
    n_events <- nrow(ldata$events)
    n_exposures <- nrow(ldata$exposures)
    
    out[[i]] <- data.table(
      n_with_event = n_with_event,
      n_with_exposure = n_with_exposure,
      n_with_event_and_exposure = n_with_event_and_exposure,
      n_events = n_events,
      n_exposures = n_exposures
    )
    print(i)
  }
  
  out <- rbindlist(out)
  
  return(out)
}

#### Main simulation scenarios ####

# simulation with varying baseline hazard and cens_width
sim1 <- run_simulation(
  n_sim = 50000,
  n_repeats = 1000,
  irr = 2.5,
  methods = c("icSCCS_c", "icSCCS_pc", "icSCCS_ms", "SCCS (exact)",
              "SCCS (midpoint)", "SCCS (random)", "SCCS (right)"),
  basehaz = c("constant", "piecewise", "smooth"),
  risk_period = 40,
  cens_scenario = "S0",
  cens_width = c(30, 90, 180),
  conf_int = TRUE,
  n_cores = 8,
  seed = 234
)
saveRDS(sim1$results, "./Paper/Simulation/Data/sim1.Rds")

# simulation with visit driven censoring
sim2 <- run_simulation(
  n_sim = 50000,
  n_repeats = 1000,
  irr = 2.5,
  methods = c("icSCCS_ms", "SCCS (exact)", "SCCS (midpoint)", "SCCS (random)",
              "SCCS (right)"),
  basehaz = "smooth",
  risk_period = 40,
  cens_scenario = c("S1", "S2", "S3", "S4a", "S4b"),
  cens_width = 90, # not actually used here
  conf_int = TRUE,
  n_cores = 8,
  seed = 2345
)
saveRDS(sim2$results, "./Paper/Simulation/Data/sim2.Rds")

# expected numbers
sim1_n <- get_expected_numbers(
  n_sim = 50000,
  n_repeats = 1000,
  irr = 2.5,
  basehaz = "smooth",
  risk_period = 40
)
saveRDS(sim1_n, "./Paper/Simulation/Data/sim1_n.Rds")

#### Additional simulations for the appendix ####

# simulation with varying baseline hazard and cens_width, but smaller n
sim1_n20000 <- run_simulation(
  n_sim = 20000,
  n_repeats = 1000,
  irr = 2.5,
  methods = c("icSCCS_c", "icSCCS_pc", "icSCCS_ms", "SCCS (exact)",
              "SCCS (midpoint)", "SCCS (random)", "SCCS (right)"),
  basehaz = c("constant", "piecewise", "smooth"),
  risk_period = 40,
  cens_scenario = "S0",
  cens_width = c(30, 90, 180),
  conf_int = TRUE,
  n_cores = 8,
  seed = 234
)
saveRDS(sim1_n20000$results, "./Paper/Simulation/Data/sim1_n20000.Rds")

# expected numbers
sim1_n20000_n <- get_expected_numbers(
  n_sim = 20000,
  n_repeats = 1000,
  irr = 2.5,
  basehaz = "smooth",
  risk_period = 40
)
saveRDS(sim1_n20000_n, "./Paper/Simulation/Data/sim1_n20000_n.Rds")

## same as main simulation, but without any effect (type-I error check)
sim1_irr1 <- run_simulation(
  n_sim = 50000,
  n_repeats = 1000,
  irr = 1,
  methods = c("icSCCS_c", "icSCCS_pc", "icSCCS_ms", "SCCS (exact)",
              "SCCS (midpoint)", "SCCS (random)", "SCCS (right)"),
  basehaz = c("constant", "piecewise", "smooth"),
  risk_period = 40,
  cens_scenario = "S0",
  cens_width = c(30, 90, 180),
  conf_int = TRUE,
  n_cores = 8,
  seed = 234
)
saveRDS(sim1_irr1$results, "./Paper/Simulation/Data/sim1_irr1.Rds")

# expected numbers
sim1_irr1_n <- get_expected_numbers(
  n_sim = 50000,
  n_repeats = 1000,
  irr = 1,
  basehaz = "smooth",
  risk_period = 40
)
saveRDS(sim1_irr1_n, "./Paper/Simulation/Data/sim1_irr1_n.Rds")
