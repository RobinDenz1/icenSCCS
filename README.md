
<!-- README.md is generated from README.Rmd. Please edit that file -->
<!-- badges: start -->

[![Project Status: WIP - Initial development is in progress, but there
has not yet been a stable, usable release suitable for the
public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)
[![](https://www.r-pkg.org/badges/version/icenSCCS?color=green)](https://cran.r-project.org/package=icenSCCS)
[![](http://cranlogs.r-pkg.org/badges/grand-total/icenSCCS?color=blue)](https://cran.r-project.org/package=icenSCCS)
[![R-CMD-check](https://github.com/RobinDenz1/icenSCCS/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/RobinDenz1/icenSCCS/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/RobinDenz1/icenSCCS/graph/badge.svg)](https://app.codecov.io/gh/RobinDenz1/icenSCCS)
<!-- badges: end -->

# icenSCCS

Author: Robin Denz

## Description

`icenSCCS` is a small R Package implementing an extenstion to the
Self-Controlled Case Series design, which allows users to supply
interval-censored data. This may be very useful, when the exposure times
are known exactly, but the event times are only known to be in specific
intervals. An example is the estimation of vaccine-safety using German
health claims data. Here, the exact timings of vaccinations are
recorded, but possible outcomes such as disease diagnosis, are only
recorded semi-quarterly in the outpatient setting. Importantly, the
method retains all attributes of the standard SCCS method. For example,
the method still automatically adjusts for all time-invariant
confounders. The package supports constant, piece-wise constant and
smooth baseline hazard. The latter is achieved using M-spline modelling.
The extension is described in detail in the associated paper.

## Installation

This package is not finished. It is still under active development, so
breaking changes may occur at any time without warning. The
developmental version may be installed from github using the `remotes`
R-Package:

``` r
library(remotes)

remotes::install_github("RobinDenz1/SPMD")
```

## Bug Reports and Feature Requests

If you encounter any bugs or have any specific feature requests, please
file an [Issue](https://github.com/RobinDenz1/icenSCCS/issues).

## Examples

For exemplary purposes, we will simulate some data:

``` r
library(data.table)
library(icenSCCS)

set.seed(1234)
ldata <- sim_example_data(n=20000, rr=2.5, risk_period=40)
```

This simulated data contains exposure timings:

``` r
head(ldata$exposures)
#> Key: <.id, .time>
#>      .id     .time
#>    <int>     <num>
#> 1:    62 110.39780
#> 2:   134  12.94729
#> 3:   147 542.13218
#> 4:   175  49.76968
#> 5:   178  83.48259
#> 6:   272  55.16266
```

and interval-censored events:

``` r
head(ldata$events_cens)
#> Key: <.id>
#>      .id start  stop
#>    <int> <num> <num>
#> 1:    62   500   600
#> 2:   134   400   500
#> 3:   147   600   700
#> 4:   175   700   800
#> 5:   178   100   200
#> 6:   189     0   100
```

In this simulation, the probability for the outcome is time-dependent,
thus requiring modelling of this time effect for unbiased estimation.
The following code could be used to apply the SCCS method to this data,
modelling the baseline hazard with M-splines:

``` r
fit <- icen_sccs(
  exposures = ldata$exposures,
  events = ldata$events_cens,
  id = ".id",
  time = ".time",
  risk_period = 40,
  max_t = 1000,
  basehaz = "spline",
  cuts = seq(0, 1000, 100),
  knots = seq(100, 900, 100)
)
summary(fit)
#> 
#> ==============================================
#> Interval-censored Self-Controlled Case Series
#> ==============================================
#> 
#> Study information:
#>   Individuals:             382
#>   Exposure instances:      320
#>   Event intervals:         382
#>   Risk period:             40
#>   Observation period:      [0, 1000]
#> 
#> Estimation results:
#> 
#>  log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
#>    1.239 0.235 3.452        2.177        5.474 5.269  <0.001
#> 
#> Optimization:
#>   Method:                  BFGS
#>   Status:                  converged
#>   Log-likelihood:          -722.625
```

The true effect is 2.5 (see `?sim_example_data`), so the estimate is
actually very close.

## Citation

If you use this package, please cite the associated article:

PUT PAPER HERE

## License

© 2026 Robin Denz

The contents of this repository are distributed under the GNU General
Public License. You can find the full text of this License in this
github repository. Alternatively, see <http://www.gnu.org/licenses/>.
