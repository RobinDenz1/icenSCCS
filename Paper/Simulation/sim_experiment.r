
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
run_simulation <- function(n_sim, n_repeats, rr, methods, basehaz,
                           risk_period, cens_width, conf_int, n_cores, seed) {
  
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
    rr = rr,
    n = n_sim,
    risk_period = risk_period,
    cens_width = cens_width,
    method = methods,
    basehaz = basehaz,
    conf_int = conf_int
  )
  
  sim %<>% set_script(function() {
    batch({
      ldata <- sim_example_data(n=L$n, rr=L$rr, basehaz=L$basehaz,
                                risk_period=L$risk_period,
                                cens_width=L$cens_width, max_t=1080)
    })
    
    if (L$method=="icSCCS_c") {
      out <- icen_sccs(
        exposures = ldata$exposures,
        events = ldata$events_cens,
        id = ".id",
        risk_period = L$risk_period,
        max_t = 1080,
        time = ".time",
        basehaz = "constant",
        conf_int = L$conf_int
      )
    } else if (L$method=="icSCCS_pc") {
      out <- icen_sccs(
        exposures = ldata$exposures,
        events = ldata$events_cens,
        id = ".id",
        risk_period = L$risk_period,
        max_t = 1080,
        time = ".time",
        basehaz = "piecewise",
        cuts = c(seq(0, 1000, 100), 1080),
        conf_int = L$conf_int
      )
    } else if (L$method=="icSCCS_ms") {
      out <- icen_sccs(
        exposures = ldata$exposures,
        events = ldata$events_cens,
        id = ".id",
        risk_period = L$risk_period,
        max_t = 1080,
        time = ".time",
        basehaz = "smooth",
        knots = seq(100, 1000, 100),
        conf_int = L$conf_int
      )
    } else if (L$method=="SCCS (exact)") {
      out <- estimate_sccs(data=ldata$full, spline=TRUE,
                           cuts=seq(0, 1100, 50), df=10, conf_int=L$conf_int)
    } else if (L$method=="SCCS (midpoint)") {
      d_full <- impute_icens(ldata=ldata, risk_period=L$risk_period,
                             type="midpoint", max_t=1080)
      out <- estimate_sccs(data=d_full, spline=TRUE,
                           cuts=c(seq(0, 1080, 50), 1080),
                           df=10, conf_int=L$conf_int)
    } else if (L$method=="SCCS (random)") {
      d_full <- impute_icens(ldata=ldata, risk_period=L$risk_period,
                             type="random", max_t=1080)
      out <- estimate_sccs(data=d_full, spline=TRUE,
                           cuts=c(seq(0, 1080, 50), 1080),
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
    batch_levels = c("n", "rr", "basehaz", "cens_width", "risk_period"),
    parallel = n_cores > 1,
    n_cores = n_cores,
    seed = seed
  )
  
  sim %<>% run()
  
  return(sim)
}

# simulation with varying baseline hazard
sim <- run_simulation(
  n_sim = 50000,
  n_repeats = 2,
  rr = 2.5,
  methods = c("icSCCS_c", "icSCCS_pc", "icSCCS_ms", "SCCS (exact)",
              "SCCS (midpoint)", "SCCS (random)"),
  basehaz = c("constant", "piecewise", "smooth"),
  risk_period = 40,
  cens_width = 250,#90,
  conf_int = TRUE,
  n_cores = 8,
  seed = 234
)

# prepare sim results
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

# plot results
ggplot(sim$results, aes(x=factor(cens_width), y=log_rr - beta,
                        fill=factor(cens_width))) +
  geom_boxplot() +
  geom_hline(yintercept=0, linetype="dashed") +
  theme_minimal() +
  labs(x="Width of interval-censoring", y=expression(theta - hat(theta)))



