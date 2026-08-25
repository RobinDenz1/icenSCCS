\name{sim_example_data}
\alias{sim_example_data}

\title{
Simulate Example Data with Exact Exposures and Interval-Censored Events
}
\description{
This function is mostly used to obtain example data to illustrate the features of the \pkg{icenSCCS} package. It simulates a dataset with three main variables: \code{U} (a continuous time-fixed confounder), \code{A} (a binary time-dependent exposure variable) and \code{Y} (a recurrent event outcome). The data is created in the start-stop format first, with events being censored later. For more details on the data generation process, see details.
}
\usage{
sim_example_data(n, rr, risk_period=40, basehaz="constant",
                 cens_width=100, max_t=1000)
}
\arguments{
  \item{n}{
A single number, specifying the sample size to be simulated. Note that this is the number of individuals the simulation is run for, not the number of individuals who will actually experience an event.
  }
  \item{rr}{
A single number specifying the true relative risk.
  }
  \item{risk_period}{
A single number specifying the length of the exposure risk period in which the probability for the event is multiplied by \code{rr}.
  }
  \item{basehaz}{
A single character string, specifying what kind of baseline hazard should be used. TODO implement this!
  }
  \item{cens_width}{
A single number, specifying the width of the censoring intervals.
  }
  \item{max_t}{
A single number, specifying the maximal length of the observation time.
  }
}
\details{
In this data, \code{U} is simulated first using draws from a Bernoulli distribution with \eqn{p = 0.5}. The probability for exposure \code{A} turning \code{TRUE} is dependent only on \code{U}. The probability for an event in \code{Y} is dependent on time, \code{U} and whether the individual is currently in the risk period after having experienced an exposure \code{A}. Because \code{U} causes both \code{A} and \code{Y}, it is a confounder for the relationship between \code{A} and \code{Y}. There are no time-dependent confounders and no interactions between \code{U} and \code{A} or time and \code{A}. For simplicity, an individual can only ever be exposed once, but may experience multiple events.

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

Gillespie, Daniel T. 1976. “A General Method for Numerically Simulating the Stochastic Time Evolution of Coupled Chemical Reactions.” Journal of Computational Physics 22 (4): 403–34.
}
\examples{
library(simDAG)

# constant baseline hazard, relative risk = 3 in 20 time units after
# the exposure
ldata <- sim_example_data(n=1000, rr=3, risk_period=20, basehaz="constant")
head(ldata$full)

# piece-wise constant baseline hazard, relative risk = 2.8 in 25 time
# units after the exposure
ldata <- sim_example_data(n=1000, rr=2.8, risk_period=25, basehaz="piecewise")
head(ldata$full)

# smooth baseline hazard, relative risk = 2 in 40 time units after
# the exposure
ldata <- sim_example_data(n=1000, rr=2, risk_period=40, basehaz="smooth")
head(ldata$full)
}
