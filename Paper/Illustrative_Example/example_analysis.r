
library(SCCS)
library(SPMD)
library(data.table)
library(MatchTime)
library(survival)
library(splines)
library(ggplot2)

source("./Paper/Simulation/sim_helpers.r")

# read data from SCCS package
data <- as.data.table(dtpdat)

# individual observation start and end
obs_start <- data[, .(time = min(sta)), by=case]
obs_end <- data[, .(time = min(end)), by=case]

# convolution events
events <- data[, c("case", "conv")]
setnames(events, old="conv", new="time")

# exposures
exposures <- unique(data, by="case")
exposures <- melt(exposures[, c("case", "dtp", "dtpd2", "dtpd3")],
                  id.vars="case")[, -"variable"]
exposures <- subset(exposures, !is.na(value))
setnames(exposures, old="value", new="time")

d_sccs <- prepare_spmd_data(
  exposures = exposures,
  events = events,
  obs_start = obs_start,
  obs_end = obs_end,
  id = "case",
  time = "time",
  risk_period = 14
)
setnames(d_sccs, old="case", new=".id")
d_sccs[, start := as.numeric(start)]

# point estimate using the available exact event dates
sccs <- estimate_sccs(d_sccs, spline=TRUE, cuts=c(seq(29, 365, 30), 365),
                      df=10, conf_int=TRUE)
sccs

widths <- seq(2, 90)
out <- vector(mode="list", length=length(widths))
for (i in seq_len(length(widths))) {
  
  # add artificial interval-censoring
  events_cens <- copy(events)
  setnames(events_cens, old="time", new=".time")
  
  events_cens <- icenSCCS:::apply_interval_censoring(
    d_events = events_cens,
    cens_width = widths[i],
    max_t = 365
  )
  
  # proposed estimator
  fitIC <- tryCatch({icen_sccs(
    exposures = exposures,
    events = events_cens,
    id = "case",
    risk_period = 14,
    obs_start = obs_start,
    obs_end = obs_end,
    #basehaz = "piecewise",
    #cuts = c(seq(0, 365, 30), 365)
    basehaz = "smooth",
    knots = seq(59, 365, 30)
  )},
    error = function(x) {list(beta = NA, CI_beta=c(NA, NA))}
  )
  
  # midpoint imputation
  events_imputed <- copy(events_cens)
  events_imputed[, time := start + ((stop - start) / 2)]
  events_imputed[, start := NULL]
  events_imputed[, stop := NULL]
  
  d_sccs <- prepare_spmd_data(
    exposures = exposures,
    events = events_imputed,
    obs_start = obs_start,
    obs_end = obs_end,
    id = "case",
    time = "time",
    risk_period = 14
  )
  setnames(d_sccs, old="case", new=".id")
  d_sccs[, start := as.numeric(start)]
  
  fit_imp <- estimate_sccs(d_sccs, spline=TRUE, cuts=c(seq(29, 365, 30), 365),
                           df=10, conf_int=TRUE)
  
  out[[i]] <- data.table(
      cens_width = rep(widths[i], 2),
      method = c("likelihood", "midpoint"),
      beta = c(fitIC$beta, fit_imp$beta),
      ci_lower = c(fitIC$CI_beta[1], fit_imp$CI_beta[1]),
      ci_upper = c(fitIC$CI_beta[2], fit_imp$CI_beta[2])
    )
  print(i)
}

out <- rbindlist(out)

ggplot(subset(out, cens_width < 30), aes(x=cens_width, y=beta)) +
  annotate("rect", xmin=-Inf, xmax=Inf,
           ymin=sccs$CI_beta[1], ymax=sccs$CI_beta[2],
           fill="grey80", alpha=0.3) +
  geom_hline(yintercept=sccs$beta, linetype="dashed") +
  geom_hline(yintercept=sccs$CI_beta[1], linetype="dotted") +
  geom_hline(yintercept=sccs$CI_beta[2], linetype="dotted") +
  geom_errorbar(aes(ymin=ci_lower, ymax=ci_upper), width=0.7) +
  geom_point() +
  theme_minimal() +
  facet_wrap(~ method, scales="free")



ggplot(exposures, aes(x=time)) +
  geom_histogram()


# TODO:
# - S. 64 in book
# - 14 day risk period
# - rp after each of the potentially three vaccinations
# - 1. estimate using regular SCCS with spline
# - 2. add interval-censoring with fixed widths and estimate again
