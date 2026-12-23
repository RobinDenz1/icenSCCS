\name{icen_sccs}
\alias{icen_sccs}

\title{
Self-Controlled Case Series with Interval-Censored Events
}
\description{
This function can be used to apply the self-controlled case series (SCCS) method, originally proposed by Farrington (1995) with interval-censored events and exact exposure times. Interval-censored event means, that the exact timing of the events of interest is not known. Instead, only intervals during which the event has occured are measured. See details.
}
\usage{
icen_sccs(exposures, events, id, risk_period,
          obs_start=0, obs_end, time="time",
          start="start", stop="stop",
          conf_int=TRUE, conf_level=0.95,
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
  \item{obs_start}{
Either a single number specifying the start of the observation period (usually 0), or a \code{data.frame} like object structured similarly as the \code{exposures} and \code{events} arguments. Again, it should have two columns: \code{id} (the unique person identifier) and \code{time} (the start of the observation time for the individual). Contrary to exposures and events it needs to have exactly one entry for each \code{id} in \code{exposures}, otherwise an error will be produced.
  }
  \item{obs_end}{
Same as \code{obs_start}, but for the end of the observation period.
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
  \item{conf_int}{
Either \code{TRUE} or \code{FALSE}, specifying whether confidence intervals, p-values and associated statistics should be calculated. This is done based on the Hessian returned by \code{\link[stats]{optim}} with \code{hessian=TRUE}. If users are not interested in such statistics, setting this argument to \code{FALSE} may safe some computation time.
  }
  \item{conf_level}{
A single number between 0 and 1, specifying the confidence level of the estimated confidence interval if \code{conf_int=TRUE}.
  }
  \item{basehaz}{
A single character string, specifying how the baseline hazard should be modelled in the likelihood. Allowed values are: \code{"constant"}, in which case the baseline hazard is assumed to be constant over time, \code{"piecewise"}, in which case the baseline hazard is assumed to be piece-wise constant over time and \code{"smooth"}, in which case the baseline hazard is assumed to be smooth over time and modelled using M-splines. If \code{basehaz="piecewise"}, the \code{cuts} argument also needs to be specified. If \code{basehaz="smooth"}, the \code{knots} and \code{degree} arguments should also be specified.
  }
  \item{cuts}{
A numeric vector defining points at which the time should be cut when using \code{basehaz="piecewise"}. For example, using \code{cuts = c(0, 100, 500)} would result in the baseline hazard being modelled as constant in the periods \code{(0, 100]} and \code{(100, 500]}. This argument essentially defines how the observation periods are stratified over time. It has no effect on the results when using \code{basehaz="smooth"}.
  }
  \item{knots}{
A numeric vector specifying the location of the knots used for the M-spline modelling when \code{basehaz="smooth"}. Corresponds to the argument of the same name as in the \code{\link[splines2]{iSpline}} function, called internally to calculate the needed integrals. Note that the boundary knots are always set at 0 and \code{max_t}.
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
Because the standard SCCS is based on a conditional likelihood of event time intensities, the extension to interval-censored events is fairly straightforward conceptually. In a standard SCCS, under a constant baseline hazard (e.g. an event intensity that does not vary over time), the contribution to the likelihood for a single individual \eqn{i} with \eqn{K_i} observed events is given as:

\deqn{L_i(\beta) = \displaystyle \prod_{j = 1}^{K_i} \frac{\displaystyle \lambda_i(T_{ij})}{\displaystyle \int_{0}^{\mathcal{T}_i} \lambda_i(t) dt}.}

where \eqn{\beta} is the exposure effect of interest on the log-scale, \eqn{\lambda_i(t)} is the event intensity, \eqn{T_{ij}} is the exact event time for event \eqn{j} and \eqn{\mathcal{T}_i} is the maximum observation time of the individual. If the event is interval-censored instead, \eqn{T_{ij}} are not observed directly. Instead we only observe intervals:

\deqn{C_{ij} = (G_{ij}, H_{ij}], \quad j = 1, ..., K_i.}

The individual likelihood contribution can then be defined as:

\deqn{L_i(\beta) = \displaystyle \prod_{j = 1}^{K_i} \frac{\displaystyle \int_{G_{ij}}^{H_{ij}} \lambda_i(t) dt}{\displaystyle \int_{0}^{\mathcal{T}_i} \lambda_i(t) dt}.}

Under some assumptions, the required integrals can be calculated directly from the data. The concrete equations and how time-varying baseline hazards are handled is explained in detail in the associated paper (Denz & Timmesfeld 2026).
}
\author{
Robin Denz
}
\value{
Returns a \code{icenSCCS} object, containing the following objects:

\itemize{
  \item{\code{d_periods}: A \code{data.table} containing the supplied data in a period form used for optimizing the likelihood.}
  \item{\code{inputs}: A \code{list} containing the arguments supplied by the user.}
  \item{\code{beta}: The estimated beta coefficient for the exposure effect.}
  \item{\code{IRR}: Equivalent to \code{exp(beta)}.}
  \item{\code{SE}: Standard error for the estimated \code{beta}.}
  \item{\code{CI_beta}: Confidence interval for \code{beta}.}
  \item{\code{CI_IRR}: Confidence interval for \code{IRR}.}
  \item{\code{z}: Z-value used for calculation of the p-value.}
  \item{\code{p_value}: P-value for a test whether \code{beta = 0}.}
  \item{\code{lambda}: If \code{basehaz="piecewise"}, the estimated \eqn{\lambda} values.}
  \item{\code{gamma}: If \code{basehaz="smooth"}, the estimated \eqn{\gamma} values.}
  \item{\code{hessian}: The numerically differentiated Hessian matrix returned by \code{\link[stats]{optim}}.}
  \item{\code{vcov}: The variance covariance matrix estimated using the Hessian matrix.}
  \item{\code{logLik}: The final log-likelihood.}
  \item{\code{convergence}: An integer code. 0 indicates successful completion, other codes indicate non-convergence as described in the documentation of \code{\link[stats]{optim}}.}
  \item{\code{message}: A character string giving additional information returned by the optimizier, or \code{NULL}.}
}

If \code{conf_int=FALSE}, all objects associated with statistical inference (confidence intervals, standard errors etc.) will be \code{NULL}.
}
\seealso{
\code{\link[icenSCCS]{sim_example_data}}
}
\references{
Robin Denz und Nina Timmesfeld (2026). "Self-Controlled Case Series with Interval-Censored Events". arXiv preprint. doi: 10.48550/arXiv.2612.34282

Farrington, C. Paddy (1995). "Relative Incidence Estimation from Case Series for Vaccine Safety Evaluation". In: Biometrics 51.1, pp. 228–235. doi: 10.2307/2533328.

Farrington, Paddy, Heather Whitaker, and Yonas Ghebremichael Weldeselassie (2018). Self-Controlled Case Series Studies: A Modelling Guide with R. Boca Raton: CRC Press.
}
\examples{
library(data.table)
library(simDAG)
library(icenSCCS)

# simulate some example data
set.seed(1234)
ldata <- sim_example_data(n=20000, irr=2.5, risk_period=40)

# SCCS with assumed constant baseline hazard
fit1 <- icen_sccs(
  exposures = ldata$exposures,
  events = ldata$events_cens,
  id = ".id",
  time = ".time",
  risk_period = 40,
  obs_end = 1000,
  basehaz = "constant"
)
summary(fit1)

# SCCS with assumed piece-wise constant baseline hazard,
# where each 50 days on the total time scale are a piece
fit2 <- icen_sccs(
  exposures = ldata$exposures,
  events = ldata$events_cens,
  id = ".id",
  time = ".time",
  risk_period = 40,
  obs_end = 1000,
  basehaz = "piecewise",
  cuts = seq(0, 1000, 50)
)
summary(fit2)

# SCCS with assumed smooth baseline hazard, where the
# knots are set at pre-specified places
fit3 <- icen_sccs(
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
summary(fit3)

}
