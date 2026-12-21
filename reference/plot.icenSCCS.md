# Plot a `icenSCCS` object

This function displays the exposure density over time (e.g. how many
exposures occurred over time), as well as the estimated relative
baseline hazard if `basehaz="piecewise"` or `basehaz="smooth"` was used
in the original
[`icen_sccs`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)
call. Note that, if shown, the estimated baseline hazard is on a
normalized relative scale and has no meaningful absolute value.

## Usage

``` r
# S3 method for class 'icenSCCS'
plot(x, time_grid=NULL, ...)
```

## Arguments

- x:

  A `icenSCCS` object created using the
  [`icen_sccs`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)
  function.

- time_grid:

  A numeric vector, specifying a grid of time points used to evaluate
  the estimated relative baseline hazard. Only used when
  `basehaz="smooth"` was used in the original
  [`icen_sccs`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)
  call, ignored otherwise.

- ...:

  Currently not used.

## Author

Robin Denz

## Value

Returns a standard `ggplot2` object if `basehaz="constant"` and a
composite plot object as returned by
[`plot_grid`](https://wilkelab.org/cowplot/reference/plot_grid.html)
otherwise.

## See also

[`icen_sccs`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)

## Examples

``` r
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
```
