\name{sim_example_data}
\alias{sim_example_data}

\title{
Simulate Example Data with Exact Exposures and Interval-Censored Events
}
\description{
This function is mostly used to obtain example data to illustrate the features of the \pkg{icenSCCS} package. It simulates a dataset with three main variables: \code{U} (a continuous time-fixed confounder), \code{A} (a binary time-dependent exposure variable) and \code{Y} (a recurrent event outcome). The data is created in the start-stop format first, with events being interval-censored later. For more details on the data generation process, see details.
}
\usage{
sim_example_data(n, irr, risk_period=40, basehaz="constant",
                 cens_width=100, max_t=1000,
                 keep_overlap_events=FALSE)
}
\arguments{
  \item{n}{
A single number, specifying the sample size to be simulated. Note that this is the number of individuals the simulation is run for, not the number of individuals who will actually experience an event.
  }
  \item{irr}{
A single number specifying the true incidence rate ratio.
  }
  \item{risk_period}{
A single number specifying the length of the exposure risk period in which the probability for the event is multiplied by \code{rr}.
  }
  \item{basehaz}{
A single character string, specifying what kind of baseline hazard should be used. Allowed values are \code{"constant"}, in which case the baseline hazard for an event is set to a constant 0.00001 over time, \code{"piecewise"}, where the baseline hazard is a step-function of time with each step being 100 time units wide and \code{"smooth"}, where the baseline hazard is a smooth function of time. The functions for \code{"piecewise"} and \code{"smooth"} were choosen specifically so that the overall cumulative hazard over [0, 1000] is roughly equal to the one observed under the constant baseline hazard. For a visualization of the non-constant baseline hazards, see examples.
  }
  \item{cens_width}{
A single number, specifying the width of the censoring intervals.
  }
  \item{max_t}{
A single number, specifying the maximal length of the observation time. Note that the baseline hazard functions for \code{basehaz="piecewise"} and \code{basehaz="smooth"} were specifically defined only for the [0, 1000] period and may not work well beyond this point.
  }
  \item{keep_overlap_events}{
Either \code{TRUE} or \code{FALSE} (default), specifying whether overlapping interval-censored events should be kept as distinct events. Suppose an event happens at \eqn{t = 20} and another one at \eqn{t = 24}, with both falling into the artificial censoring interval \eqn{[0, 40]}. If set to \code{TRUE}, there will be two rows with \eqn{[0, 40]} in the \code{events_cens} object, if \code{FALSE} there will only be one.
  }
}
\details{
In this data, \code{U} is simulated first using draws from a standard normal distribution. The probability for exposure \code{A} turning \code{TRUE} is dependent only on \code{U} and time. The probability for an event in \code{Y} is dependent on time, \code{U} and whether the individual is currently in the risk period after having experienced an exposure \code{A}. Because \code{U} causes both \code{A} and \code{Y}, it is a time-fixed confounder for the relationship between \code{A} and \code{Y}. There are no time-dependent confounders and no interactions between \code{U} and \code{A} or time and \code{A}. Individuals may experience multiple events and exposure periods. The data generation function is exactly the one used in simulation study 1 of the associated paper (ZITAT).

The data is generated using a discrete-event simulation approach with a Gillespie type algorithm as implemented in the \pkg{simDAG} R package. If users want to generate similar data, we highly recommend checking out that package.
}
\author{
Robin Denz
}
\value{
Returns a list, containing the following objects:

\itemize{
  \item{\code{full}: A \code{data.table} containing the full generated data in the start-stop format.}
  \item{\code{exposures}: A \code{data.table} containing the exact exposure times.}
  \item{\code{events}: A \code{data.table} containing the exact event times.}
  \item{\code{events_cens}: A \code{data.table} containing the interval-censored event times.}
}
}
\seealso{
\code{\link[icenSCCS]{icen_sccs}}
}
\references{
Denz, Robin and Nina Timmesfeld (2026). "Simulating Complex Cross-Sectional and Longitudinal Data using the simDAG R Package". Journal of Statistical Software 116 (2), doi: 10.18637/jss.v116.i02.

Gillespie, Daniel T. (1976). "A General Method for Numerically Simulating the Stochastic Time Evolution of Coupled Chemical Reactions."" Journal of Computational Physics 22 (4): 403–34.
}
\examples{
library(icenSCCS)
library(simDAG)
library(ggplot2)

# constant baseline hazard, IRR = 3 in 20 time units after
# the exposure
ldata <- sim_example_data(n=1000, irr=3, risk_period=20, basehaz="constant")
head(ldata$full)

# piece-wise constant baseline hazard, IRR = 2.8 in 25 time
# units after the exposure
ldata <- sim_example_data(n=1000, irr=2.8, risk_period=25, basehaz="piecewise")
head(ldata$full)

# smooth baseline hazard, IRR = 2 in 40 time units after
# the exposure
ldata <- sim_example_data(n=1000, irr=2, risk_period=40, basehaz="smooth")
head(ldata$full)

## visualisation of the baseline hazard with basehaz = "piecewise"
basehaz_piecewise <- function(t) {
  
  # baseline hazard at pieces
  h <- c(0.000005, 0.000008, 0.000020, 0.000010, 0.000006,
         0.000007, 0.000015, 0.000018, 0.000008, 0.000005,
         0.000004)
  widths <- c(rep(100, 10), 80)
  
  # normalize to cumulative hazard = 0.0216 over [0, 1080]
  h <- h * (0.0216 / sum(h * widths))
  
  # piecewise constant lookup
  i <- findInterval(t, seq(100, 1000, by=100)) + 1L
  
  return(h[i])
}

plotdata <- data.frame(x=0:1000, y=basehaz_piecewise(0:1000))
ggplot(plotdata, aes(x=x, y=y)) +
  geom_line() +
  theme_minimal()

## visualisation of the baseline hazard with basehaz = "smooth"
## smooth baseline hazard shape
smooth_shape <- function(t) {
  out <- 1 +
    # broad oscillation
    0.25 * cos(2 * pi * t / 900) +
    
    # medium-frequency oscillation
    0.18 * sin(2 * pi * t / 260 + 0.4) +
    
    # three localized peaks
    0.55 * exp(-0.5 * ((t - 240) / 45)^2) +
    0.75 * exp(-0.5 * ((t - 630) / 60)^2) +
    0.50 * exp(-0.5 * ((t - 900) / 40)^2)
  return(out)
}

## scaling factor used to ensure same cumulative baseline hazard,
## 0.0108 / integrate(smooth_shape, lower = 0, upper = 1080)$value
basehaz_smooth <- function(t) {
  return(8.033459e-06 * 2 * smooth_shape(t))
}

plotdata <- data.frame(x=0:1000, y=basehaz_smooth(0:1000))
ggplot(plotdata, aes(x=x, y=y)) +
  geom_line() +
  theme_minimal()
}
