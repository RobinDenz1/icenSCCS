
library(SCCS)
library(icenSCCS)
library(SPMD)
library(data.table)
library(MatchTime)
library(survival)
library(splines)
library(ggplot2)

source("./Paper/Simulation/sim_helpers.r")

## apply single imputation method
apply_sccs_imputation <- function(exposures, events_cens, obs_start,
                                  obs_end, risk_period, type="midpoint",
                                  spline=FALSE) {
  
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
  
  fit_imp <- estimate_sccs(d_sccs, spline=spline,
                           cuts=c(seq(366, 700, 30), 730),
                           df=5, conf_int=TRUE)
  return(fit_imp)
}

## format numbers appropriately
fmt <- function(x, digits) {
  x <- round(x, digits) + 0
  out <- formatC(x, format="f", digits=digits)
  out[!is.finite(x)] <- "NA"
  return(out)
}

## run the entire analysis with varying censoring widths and offsets for
## the grid origin (all of them)
run_analysis <- function(events, exposures, obs_start, obs_end,
                         obs, risk_period, spline=FALSE,
                         widths=seq(1, 150, 1)) {
  
  # set argument for splines
  if (spline) {
    basehaz <- "smooth"
  } else {
    basehaz <- "constant"
  }
  
  # run analysis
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
      events_cens <- merge(events_cens, obs, by="case", all.x=TRUE,
                           all.y=FALSE, allow.cartesian=TRUE)
      events_cens[start < begin, start := begin]
      events_cens[stop > end, stop := end]
      events_cens[, begin := NULL]
      events_cens[, end := NULL]
      
      # proposed estimator
      fitIC <- tryCatch({
        icen_sccs(
          exposures = exposures,
          events = events_cens,
          id = "case",
          risk_period = risk_period,
          obs_start = obs_start,
          obs_end = obs_end,
          basehaz = basehaz,
          knots = seq(400, 700, 100),
          maxit = 2000,
          reltol = 1e-12
        )
      },
        error = function(x) {list(beta=NA, CI_beta=c(NA, NA), SE=NA)}
      )
      
      # midpoint imputation
      fit_midpoint <- apply_sccs_imputation(
        exposures = exposures,
        events_cens = events_cens,
        obs_start = obs_start,
        obs_end = obs_end,
        risk_period = risk_period,
        type = "midpoint",
        spline = spline
      )
      
      # endpoint imputation
      fit_endpoint <- apply_sccs_imputation(
        exposures = exposures,
        events_cens = events_cens,
        obs_start = obs_start,
        obs_end = obs_end,
        risk_period = risk_period,
        type = "stop",
        spline = spline
      )
      
      # random point imputation
      fit_random <- apply_sccs_imputation(
        exposures = exposures,
        events_cens = events_cens,
        obs_start = obs_start,
        obs_end = obs_end,
        risk_period = risk_period,
        type = "random",
        spline = spline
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
        ci_upper = c(fitIC$CI_beta[2], fit_midpoint$CI_beta[2],
                     fit_endpoint$CI_beta[2], fit_random$CI_beta[2])
      )  
    }
    print(i)
  }
  
  out <- rbindlist(out)
  return(out)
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
sccs <- estimate_sccs(d_sccs, spline=FALSE, conf_int=TRUE)
sccs_spline <- estimate_sccs(d_sccs, spline=TRUE,
                             cuts=c(seq(366, 700, 30), 730),
                             df=5, conf_int=TRUE)

# main analysis
set.seed(5465679)
out <- run_analysis(
  events = events,
  exposures = exposures,
  obs_start = obs_start,
  obs_end = obs_end,
  obs = obs,
  risk_period = risk_period,
  spline = FALSE,
  widths = seq(1, 150, 1)
)
saveRDS(out, "./Paper/Illustrative_Example/sim_out.Rds")

# sensitivity analysis with spline-based baseline hazard modeling
set.seed(563456)
out_spline <- run_analysis(
  events = events,
  exposures = exposures,
  obs_start = obs_start,
  obs_end = obs_end,
  obs = obs,
  risk_period = risk_period,
  spline = TRUE,
  widths = c(7, 30, 60, 90)
)
saveRDS(out_spline, "./Paper/Illustrative_Example/sim_out_sens.Rds")

#### main analysis ####

out <- readRDS("./Paper/Illustrative_Example/sim_out.Rds")
out_spline <- readRDS("./Paper/Illustrative_Example/sim_out_sens.Rds")

out[, method_f := factor(method, levels=c("likelihood", "midpoint",
                                           "endpoint", "random"),
                          labels=c("IC SCCS", "SCCS (midpoint)",
                                   "SCCS (endpoint)", "SCCS (random)"))]
out_spline[, method_f := factor(method, levels=c("likelihood", "midpoint",
                                          "endpoint", "random"),
                         labels=c("IC SCCS", "SCCS (midpoint)",
                                  "SCCS (endpoint)", "SCCS (random)"))]

# create table for main results
out2 <- out[, .(mean_beta = mean(beta),
                mean_se = sqrt(mean(se^2)),
                sd_beta = sd(beta),
                sd_se = sd(se)),
            by=c("method_f", "cens_width")]
out2[, mean_IRR := exp(mean_beta)]
out2[, ci_lower := exp(mean_beta - 1.96 * mean_se)]
out2[, ci_upper := exp(mean_beta + 1.96 * mean_se)]

# data for table in main text
out2[, irr_ci := paste0(fmt(mean_IRR, digits=3), " [", fmt(ci_lower, digits=3),
                        ", ", fmt(ci_upper, digits=3), "]")]
out2[, sd_beta_fmt := fmt(sd_beta, digits=3)]

tab_data <- subset(out2, cens_width %in% c(7, 30, 60, 90))
tab_data <- tab_data[, c("cens_width", "method_f", "irr_ci", "sd_beta_fmt")]

knitr::kable(tab_data, format="latex", linesep="")

## plot all considered censoring widths for appendix
estimator_levels <- levels(droplevels(out2$method_f))
pal <- setNames(
  c(
    "#0072B2",  # Blue
    "#E69F00",  # Orange
    "#009E73",  # Bluish green
    "#D55E00",  # Vermillion
    "#56B4E9",  # Sky blue
    "#CC79A7",  # Reddish purple
    "#F0E442"   # Yellow
  ), estimator_levels
)

ggplot(out2, aes(x=cens_width, y=mean_IRR, fill=method_f)) +
  annotate("rect", xmin=-Inf, xmax=Inf,
           ymin=exp(sccs$CI_beta[1]),
           ymax=exp(sccs$CI_beta[2]),
           fill="grey80", alpha=0.3) +
  geom_hline(yintercept=exp(sccs$beta), linetype="dashed") +
  geom_hline(yintercept=exp(sccs$CI_beta[1]), linetype="dotted") +
  geom_hline(yintercept=exp(sccs$CI_beta[2]), linetype="dotted") +
  pammtools::geom_stepribbon(aes(ymin=ci_lower, ymax=ci_upper), alpha=0.3) +
  geom_step(aes(color=method_f)) +
  facet_wrap(~ method_f) +
  labs(x="Width of censoring interval", y=expression(exp(hat(beta)))) +
  scale_fill_manual(values=pal, name=NULL) +
  scale_color_manual(values=pal, name=NULL) +
  theme_minimal(base_size=10) +
  theme(
    legend.position = "none",
    legend.key.size = unit(0.35, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    strip.text = element_text(face = "bold", size=9)
  )
ggsave("./Paper/Illustrative_Example/applied_example_curves.pdf", width=6,
       height=5)

# show grid-origin specific estimates
out[, irr := exp(beta)]
out[, irr_ci_lower := exp(ci_lower)]
out[, irr_ci_upper := exp(ci_upper)]
out[, cens_width_f := factor(
  cens_width, levels = c(7, 30, 60, 90),
  labels = c("Width 7 days", "Width 30 days", "Width 60 days", "Width 90 days")
)]

ggplot(subset(out, cens_width %in% c(7, 30, 60, 90)),
       aes(x=offset, y=irr, color=method_f, fill=method_f)) +
  annotate("rect", xmin=-Inf, xmax=Inf,
           ymin=exp(sccs$CI_beta[1]),
           ymax=exp(sccs$CI_beta[2]),
           fill="grey80", alpha=0.3) +
  geom_hline(yintercept=exp(sccs$beta), linetype="dashed") +
  geom_hline(yintercept=exp(sccs$CI_beta[1]), linetype="dotted") +
  geom_hline(yintercept=exp(sccs$CI_beta[2]), linetype="dotted") +
  geom_errorbar(aes(ymin=irr_ci_lower, ymax=irr_ci_upper), width=0,
                linewidth=0.5, alpha=0.8) +
  geom_point(size=0.7) +
  facet_grid(cols=ggplot2::vars(cens_width_f),
             rows=ggplot2::vars(method_f), scales="free_x") +
  labs(y=expression(exp(hat(beta)))) +
  scale_fill_manual(values=pal, name=NULL) +
  scale_color_manual(values=pal, name=NULL) +
  theme_minimal(base_size=10) +
  theme(
    legend.position = "none",
    legend.key.size = unit(0.35, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    strip.text = element_text(face = "bold", size=9)
  )
ggsave("./Paper/Illustrative_Example/irr_by_offset.pdf", width=8, height=6.5)

#### sensitivity analysis ####

out2 <- out_spline[, .(mean_beta = mean(beta),
                mean_se = sqrt(mean(se^2)),
                sd_beta = sd(beta),
                sd_se = sd(se)),
            by=c("method_f", "cens_width")]
out2[, mean_IRR := exp(mean_beta)]
out2[, ci_lower := exp(mean_beta - 1.96 * mean_se)]
out2[, ci_upper := exp(mean_beta + 1.96 * mean_se)]

# main table for appendix
out2[, irr_ci := paste0(fmt(mean_IRR, digits=3), " [", fmt(ci_lower, digits=3),
                        ", ", fmt(ci_upper, digits=3), "]")]
out2[, sd_beta_fmt := fmt(sd_beta, digits=3)]
tab_data <- out2[, c("cens_width", "method_f", "irr_ci", "sd_beta_fmt")]

knitr::kable(tab_data, format="latex", linesep="")

# offset specific plot for appendix

out_spline[, irr := exp(beta)]
out_spline[, irr_ci_lower := exp(ci_lower)]
out_spline[, irr_ci_upper := exp(ci_upper)]
out_spline[, cens_width_f := factor(
  cens_width, levels = c(7, 30, 60, 90),
  labels = c("Width 7 days", "Width 30 days", "Width 60 days", "Width 90 days")
)]

ggplot(subset(out_spline, cens_width %in% c(7, 30, 60, 90)),
       aes(x=offset, y=irr, color=method_f, fill=method_f)) +
  annotate("rect", xmin=-Inf, xmax=Inf,
           ymin=exp(sccs_spline$CI_beta[1]),
           ymax=exp(sccs_spline$CI_beta[2]),
           fill="grey80", alpha=0.3) +
  geom_hline(yintercept=exp(sccs_spline$beta), linetype="dashed") +
  geom_hline(yintercept=exp(sccs_spline$CI_beta[1]), linetype="dotted") +
  geom_hline(yintercept=exp(sccs_spline$CI_beta[2]), linetype="dotted") +
  geom_errorbar(aes(ymin=irr_ci_lower, ymax=irr_ci_upper), width=0,
                linewidth=0.5, alpha=0.8) +
  geom_point(size=0.7) +
  facet_grid(cols=ggplot2::vars(cens_width_f),
             rows=ggplot2::vars(method_f), scales="free_x") +
  labs(y=expression(exp(hat(beta)))) +
  scale_fill_manual(values=pal, name=NULL) +
  scale_color_manual(values=pal, name=NULL) +
  theme_minimal(base_size=10) +
  theme(
    legend.position = "none",
    legend.key.size = unit(0.35, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    strip.text = element_text(face = "bold", size=9)
  )
ggsave("./Paper/Illustrative_Example/irr_by_offset_spline.pdf", width=8,
       height=6.5)

