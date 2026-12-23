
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

# icenSCCS <img src="man/figures/logo.png" height="240" align="right" />

Author: Robin Denz

## Description

`icenSCCS` is a small R Package implementing an extension to the
Self-Controlled Case Series design, which allows users to supply
interval-censored data (Denz & Timmesfeld 2026). This may be very
useful, when the exposure times are known exactly, but the event times
are only known to be in specific intervals. An example is the estimation
of vaccine-safety using German health claims data. Here, the exact
timings of vaccinations are recorded, but possible outcomes such as
disease diagnosis, are only recorded semi-quarterly in the outpatient
setting. Importantly, the method retains all attributes of the standard
SCCS method. For example, the method still automatically adjusts for all
time-invariant confounders. The package supports constant, piecewise
constant and smooth baseline hazard. The latter is achieved using
M-spline modelling. The extension is described in detail in the
associated paper.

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
ldata <- sim_example_data(n=20000, irr=2.5, risk_period=40,
                          basehaz="smooth")
```

This simulated data contains exposure timings:

``` r
head(ldata$exposures)
#> Key: <.id, .time>
#>      .id    .time
#>    <int>    <num>
#> 1:    48 651.9838
#> 2:   116 311.5580
#> 3:   139 579.9190
#> 4:   207 102.5244
#> 5:   207 670.5943
#> 6:   223 304.8147
```

and interval-censored events:

``` r
head(ldata$events_cens)
#> Key: <.id>
#>      .id start  stop
#>    <int> <num> <num>
#> 1:    48     0   100
#> 2:   116   400   500
#> 3:   139   100   200
#> 4:   155   300   400
#> 5:   207   800   900
#> 6:   223     0   100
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
  obs_start = 0,
  obs_end = 1000,
  basehaz = "smooth",
  knots = seq(100, 900, 100)
)

summary(fit)
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           779
#>   Exposure instances:    1785
#>   Event intervals:       838
#>   Risk period:           40
#>   Observation period:    [0, 1000]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
#>     0.991 0.142 2.693        2.039        3.558 6.979  <0.001
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -1901.642
#> ──────────────────────────────────────────────────────────────
```

The true effect is 2.5 (see `?sim_example_data`), so the estimate is
fairly close and included in the 95% confidence interval. To show the
exposure time distribution and the estimated relative baseline hazard
effect visually, we can additionally use the associated `plot()` method:

``` r
plot(fit, time_grid=0:1000)
```

<img src="man/figures/README-unnamed-chunk-7-1.png" width="100%" />

## Citation

If you use this package, please cite the associated article:

Robin Denz und Nina Timmesfeld (2026). “Self-Controlled Case Series with
Interval-Censored Events”. arXiv preprint. doi:
10.48550/arXiv.2612.34282

## License

© 2026 Robin Denz

The contents of this repository are distributed under the GNU General
Public License. You can find the full text of this License in this
github repository. Alternatively, see <http://www.gnu.org/licenses/>.
