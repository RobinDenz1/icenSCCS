\name{icen_sccs}
\alias{icen_sccs}

\title{
Self-Controlled Case Series with Interval-Censored Events
}
\description{
This function can be used to apply the self-controlled case series method, originally proposed by Farrington (1995) with interval-censored events and exact exposure times. Interval-censored event means, that the exact timing of the events of interest is not known. Instead, only intervals during which the event has occured are measured. See details.
}
\usage{
icen_sccs(exposures, events, id, risk_period, max_t,
          time="time", start="start", stop="stop",
          basehaz="constant", cuts=NULL, knots=NULL,
          degree=3, optim_method="BFGS", ...)
}
\arguments{
  \item{exposures}{
A \code{data.frame} containing exactly two columns: an \code{id} column with a unique person-identifier and a \code{time} column with the corresponding exact exposure times. Multiple exposures per \code{id} are allowed, as long as the exposure associated risk periods do not overlap.
  }
  \item{events}{
A \code{data.frame} containing exactly three columns: an \code{id} column with a unique person-identifier, a \code{start} column containing the left side of the censoring intervals and a \code{stop} column containing the right side of the censoring intervals. Multiple events per \code{id} are supported, even if they overlap.
  }
  \item{id}{
A single character string, specifying the unique person identifier in \code{exposures} and \code{events}.
  }
  \item{risk_period}{
A single positive number, specifying the length of the risk period associated with the exposure.
  }
  \item{max_t}{
A single positive number, specifying the end of the observation time for all individuals.
  }
  \item{time}{
A single character string, specifying the name of the exposure time column in \code{exposures}.
  }
  \item{start}{
A single character string, specifying the column containing the left side of the censoring intervals in \code{events}.
  }
  \item{stop}{
A single character string, specifying the column containing the right side of the censoring intervals in \code{events}.
  }
  \item{basehaz}{
A single character string, specifying how the baseline hazard should be modelled in the likelihood. Allowed values are: \code{"constant"}, in which case the baseline hazard is assumed to be constant over time, \code{"piecewise"}, in which case the baseline hazard is assumed to be piece-wise constant over time and \code{"spline"}, in which case the baseline hazard is assumed to be smooth over time and modelled using M-splines. If \code{basehaz="piecewise"}, the \code{cuts} argument also needs to be specified. If \code{basehaz="spline"}, the \code{knots} and \code{degree} arguments should also be specified.
  }
  \item{cuts}{
A numeric vector defining points at which the time should be cut when using \code{basehaz="constant"}. For example, using \code{cuts = c(0, 100, 500)} would result in the baseline hazard being modelled as constant in the periods \code{(0, 100]} and \code{(100, 500]}. This argument essentially defines how the observation periods are stratified over time. It thus can also be used when using \code{basehaz="spline"}.
  }
  \item{knots}{
A numeric vector specifying the location of the knots used for the M-spline modelling when \code{basehaz="spline"}. Corresponds to the argument of the same name as in the \code{\link[splines2]{iSpline}} function, called internally to calculate the needed integrals. Note that the boundary knots are always set at 0 and \code{max_t}.
  }
  \item{degree}{
A single number specifying the degree of the spline. Corresponds to the argument of the same name as in the \code{\link[splines2]{iSpline}} function, called internally to calculate the needed integrals.
  }
  \item{optim_method}{
A single character string, passed to the \code{method} argument of the \code{\link[stats]{optim}} function. 
  }
  \item{...}{
Further arguments passed to the \code{control} argument of the \code{\link[stats]{optim}} function.
  }
}
\details{



}
\author{
Robin Denz
}
\value{
Returns a \code{icenSCCS} object, containing the following objects:

\itemize{
  \item{\code{d_periods}: }
  \item{\code{inputs}: A \code{list} containing the arguments supplied by the user.}
}

}
\seealso{
\code{\link{summary.icenSCCS}}, \code{\link{plot.icenSCCS}}
}
\references{
TODO
}
\examples{

}
