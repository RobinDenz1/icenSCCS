
library(SCCS)
library(SPMD)
library(data.table)
library(MatchTime)
library(survival)
library(splines)
library(ggplot2)

source("./Paper/Simulation/sim_helpers.r")

## apply single imputation method
apply_sccs_imputation <- function(exposures, events_cens, obs_start,
                                  obs_end, risk_period, type="midpoint") {
  
  events_imputed <- copy(events_cens)
  
  if (type=="midpoint") {
    events_imputed[, time := start + ((stop - start) / 2)]
  } else if (type=="random") {
    events_imputed[, time := stats::runif(n=.N, min=start, max=stop)]
  } else if (type=="start") {
    events_imputed[, time := start]
  } else if (type=="stop") {
    events_imputed[, time := stop]
  }
  events_imputed[, start := NULL]
  events_imputed[, stop := NULL]
  
  d_sccs <- prepare_spmd_data(
    exposures = exposures,
    events = events_imputed,
    obs_start = obs_start,
    obs_end = obs_end,
    id = "case",
    time = "time",
    risk_period = risk_period
  )
  setnames(d_sccs, old="case", new=".id")
  d_sccs[, start := as.numeric(start)]
  
  fit_imp <- estimate_sccs(d_sccs, spline=F, cuts=c(seq(366, 700, 30), 730),
                           df=10, conf_int=TRUE)
  return(fit_imp)
}

# what risk period to use
risk_period <- 14

# read data from SCCS package
data <- as.data.table(condat)
setkey(data, case)

# remove all individuals with no events in observation period
# and remove events that do not fall within as well
data <- subset(data, conv > sta & conv <= end)

# individual observation start and end
obs_start <- data[, .(time = min(sta)), by=case]
obs_end <- data[, .(time = min(end)), by=case]
obs <- merge(obs_start, obs_end, by="case")
colnames(obs) <- c("case", "begin", "end")

# convolution events
events <- data[, c("case", "conv")]
setnames(events, old="conv", new="time")

# exposures
exposures <- unique(data, by=c("case", "mmr"))[, c("case", "mmr")]
exposures <- subset(exposures, !is.na(mmr))
setnames(exposures, old="mmr", new="time")

d_sccs <- prepare_spmd_data(
  exposures = exposures,
  events = events,
  obs_start = obs_start,
  obs_end = obs_end,
  id = "case",
  time = "time",
  risk_period = risk_period
)
setnames(d_sccs, old="case", new=".id")
d_sccs[, start := as.numeric(start)]

# point estimate using the available exact event dates
sccs <- estimate_sccs(d_sccs, spline=FALSE, cuts=c(seq(366, 700, 30), 730),
                      df=10, conf_int=TRUE)

## run analysis for all censoring widths and offsets
widths <- seq(1, 150, 1)
out <- list()
for (i in seq_len(length(widths))) {
  
  offsets <- 0:(widths[i]-1)
  
  for (j in seq_len(length(offsets))) {
    
    # add artificial interval-censoring
    events_cens <- copy(events)
    setnames(events_cens, old="time", new=".time")
    
    events_cens <- icenSCCS:::apply_interval_censoring(
      d_events = events_cens,
      cens_width = widths[i],
      keep_overlap_events = TRUE,
      max_t = Inf,
      offset = offsets[j]
    )
    
    # make sure that intervals lie within observation time
    events_cens <- merge(events_cens, obs, by="case", all.x=TRUE, all.y=FALSE,
                         allow.cartesian=TRUE)
    events_cens[start < begin, start := begin]
    events_cens[stop > end, stop := end]
    events_cens[, begin := NULL]
    events_cens[, end := NULL]
    
    # proposed estimator
    fitIC <- tryCatch({icen_sccs(
      exposures = exposures,
      events = events_cens,
      id = "case",
      risk_period = risk_period,
      obs_start = obs_start,
      obs_end = obs_end,
      #basehaz = "piecewise",
      #cuts = c(0, seq(400, 700, 100), Inf),
      basehaz = "constant",
      #basehaz = "smooth",
      #knots = seq(400, 700, 100),
      maxit = 2000,
      reltol = 1e-12
    )},
      error = function(x) {list(beta = NA, CI_beta=c(NA, NA))}
    )
    
    # midpoint imputation
    fit_midpoint <- apply_sccs_imputation(
      exposures = exposures,
      events_cens = events_cens,
      obs_start = obs_start,
      obs_end = obs_end,
      risk_period = risk_period,
      type = "midpoint"
    )
    
    # endpoint imputation
    fit_endpoint <- apply_sccs_imputation(
      exposures = exposures,
      events_cens = events_cens,
      obs_start = obs_start,
      obs_end = obs_end,
      risk_period = risk_period,
      type = "stop"
    )
    
    # random point imputation
    fit_random <- apply_sccs_imputation(
      exposures = exposures,
      events_cens = events_cens,
      obs_start = obs_start,
      obs_end = obs_end,
      risk_period = risk_period,
      type = "random"
    )
    
    # put together output
    out[[length(out)+1]] <- data.table(
      cens_width = rep(widths[i], 4),
      offset = rep(offsets[j], 4),
      method = c("likelihood", "midpoint", "endpoint", "random"),
      beta = c(fitIC$beta, fit_midpoint$beta, fit_endpoint$beta,
               fit_random$beta),
      se = c(fitIC$SE, fit_midpoint$SE, fit_endpoint$SE, fit_random$SE),
      ci_lower = c(fitIC$CI_beta[1], fit_midpoint$CI_beta[1],
                   fit_endpoint$CI_beta[1], fit_random$CI_beta[1]),
      ci_upper = c(fitIC$CI_beta[2], fit_midpoint$CI_beta[1],
                   fit_endpoint$CI_beta[1], fit_random$CI_beta[1])
    )  
  }
  print(i)
}

out <- rbindlist(out)

out2 <- out[, .(mean_beta = mean(beta),
                mean_se = sqrt(mean(se^2)),
                sd_beta = sd(beta),
                sd_se = sd(se)),
            by=c("method", "cens_width")]
out2[, mean_IRR := exp(mean_beta)]
out2[, ci_lower := exp(mean_beta - 1.96 * mean_se)]
out2[, ci_upper := exp(mean_beta + 1.96 * mean_se)]
saveRDS(out2, "./Paper/Illustrative_Example/sim_out.Rds")

# plot all considered censoring widths
ggplot(out2, aes(x=cens_width, y=mean_IRR)) +
  annotate("rect", xmin=-Inf, xmax=Inf,
           ymin=exp(sccs$CI_beta[1]),
           ymax=exp(sccs$CI_beta[2]),
           fill="grey80", alpha=0.3) +
  geom_hline(yintercept=exp(sccs$beta), linetype="dashed") +
  geom_hline(yintercept=exp(sccs$CI_beta[1]), linetype="dotted") +
  geom_hline(yintercept=exp(sccs$CI_beta[2]), linetype="dotted") +
  pammtools::geom_stepribbon(aes(ymin=ci_lower, ymax=ci_upper), alpha=0.3) +
  geom_step() +
  theme_minimal() +
  facet_wrap(~ method) +
  labs(x="Width of censoring interval", y=expression(exp(beta)))
ggsave("./Paper/Illustrative_Example/applied_example_curves.png", width=6,
       height=5)
