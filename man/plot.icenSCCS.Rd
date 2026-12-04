\name{plot.icenSCCS}
\alias{plot.icenSCCS}

\title{
Plot a \code{icenSCCS} object
}
\description{
This function displays the exposure density over time (e.g. how many exposures occurred over time), as well as the estimated relative baseline hazard if \code{basehaz="piecewise"} or \code{basehaz="smooth"} was used in the original \code{\link[icenSCCS]{icen_sccs}} call. Note that, if shown, the estimated baseline hazard is on a normalized relative scale and has no meaningful absolute value.
}
\usage{
\method{plot}{icenSCCS}(x, time_grid=NULL, ...)
}
\arguments{
  \item{x}{
A \code{icenSCCS} object created using the \code{\link{icen_sccs}} function.
  }
  \item{time_grid}{
A numeric vector, specifying a grid of time points used to evaluate the estimated relative baseline hazard. Only used when \code{basehaz="smooth"} was used in the original \code{\link{icen_sccs}} call, ignored otherwise.
  }
  \item{...}{
Currently not used.
  }
}
\author{
Robin Denz
}
\value{
Returns a standard \code{ggplot2} object if \code{basehaz="constant"} and a composite plot object as returned by \code{\link[cowplot]{plot_grid}} otherwise.
}
\seealso{
\code{\link{icen_sccs}}
}
\examples{
library(data.table)
library(simDAG)
library(ggplot2)
library(cowplot)
library(icenSCCS)

# simulate some example data
set.seed(1234)
ldata <- sim_example_data(n=20000, irr=2.5, risk_period=40)

fit <- icen_sccs(
  exposures = ldata$exposures,
  events = ldata$events_cens,
  id = ".id",
  time = ".time",
  risk_period = 40,
  obs_end = 1000,
  basehaz = "smooth",
  knots = seq(50, 950, 100),
  degree = 3
)

plot(fit, time_grid=0:1000)
}
