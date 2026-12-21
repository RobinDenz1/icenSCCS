# Simulate Example Data with Exact Exposures and Interval-Censored Events

This function is mostly used to obtain example data to illustrate the
features of the icenSCCS package. It simulates a dataset with three main
variables: `U` (a continuous time-fixed confounder), `A` (a binary
time-dependent exposure variable) and `Y` (a recurrent event outcome).
The data is created in the start-stop format first, with events being
interval-censored later. For more details on the data generation
process, see details.

## Usage

``` r
sim_example_data(n, irr, risk_period=40, basehaz="constant",
                 cens_width=100, max_t=1000,
                 keep_overlap_events=FALSE)
```

## Arguments

- n:

  A single number, specifying the sample size to be simulated. Note that
  this is the number of individuals the simulation is run for, not the
  number of individuals who will actually experience an event.

- irr:

  A single number specifying the true incidence rate ratio.

- risk_period:

  A single number specifying the length of the exposure risk period in
  which the probability for the event is multiplied by `rr`.

- basehaz:

  A single character string, specifying what kind of baseline hazard
  should be used. Allowed values are `"constant"`, in which case the
  baseline hazard for an event is set to a constant 0.00001 over time,
  `"piecewise"`, where the baseline hazard is a step-function of time
  with each step being 100 time units wide and `"smooth"`, where the
  baseline hazard is a smooth function of time. The functions for
  `"piecewise"` and `"smooth"` were choosen specifically so that the
  overall cumulative hazard over \[0, 1000\] is roughly equal to the one
  observed under the constant baseline hazard. For a visualization of
  the non-constant baseline hazards, see examples.

- cens_width:

  A single number, specifying the width of the censoring intervals.

- max_t:

  A single number, specifying the maximal length of the observation
  time. Note that the baseline hazard functions for
  `basehaz="piecewise"` and `basehaz="smooth"` were specifically defined
  only for the \[0, 1000\] period and may not work well beyond this
  point.

- keep_overlap_events:

  Either `TRUE` or `FALSE` (default), specifying whether overlapping
  interval-censored events should be kept as distinct events. Suppose an
  event happens at \\t = 20\\ and another one at \\t = 24\\, with both
  falling into the artificial censoring interval \\\[0, 40\]\\. If set
  to `TRUE`, there will be two rows with \\\[0, 40\]\\ in the
  `events_cens` object, if `FALSE` there will only be one.

## Details

In this data, `U` is simulated first using draws from a standard normal
distribution. The probability for exposure `A` turning `TRUE` is
dependent only on `U` and time. The probability for an event in `Y` is
dependent on time, `U` and whether the individual is currently in the
risk period after having experienced an exposure `A`. Because `U` causes
both `A` and `Y`, it is a time-fixed confounder for the relationship
between `A` and `Y`. There are no time-dependent confounders and no
interactions between `U` and `A` or time and `A`. Individuals may
experience multiple events and exposure periods. The data generation
function is exactly the one used in simulation study 1 of the associated
paper (ZITAT).

The data is generated using a discrete-event simulation approach with a
Gillespie type algorithm as implemented in the simDAG R package. If
users want to generate similar data, we highly recommend checking out
that package.

## Author

Robin Denz

## Value

Returns a list, containing the following objects:

- `full`: A `data.table` containing the full generated data in the
  start-stop format.

- `exposures`: A `data.table` containing the exact exposure times.

- `events`: A `data.table` containing the exact event times.

- `events_cens`: A `data.table` containing the interval-censored event
  times.

## See also

[`icen_sccs`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)

## References

Denz, Robin and Nina Timmesfeld (2026). "Simulating Complex
Cross-Sectional and Longitudinal Data using the simDAG R Package".
Journal of Statistical Software 116 (2), doi: 10.18637/jss.v116.i02.

Gillespie, Daniel T. (1976). "A General Method for Numerically
Simulating the Stochastic Time Evolution of Coupled Chemical
Reactions."" Journal of Computational Physics 22 (4): 403–34.

## Examples

``` r
library(icenSCCS)
library(simDAG)
library(ggplot2)

# constant baseline hazard, IRR = 3 in 20 time units after
# the exposure
ldata <- sim_example_data(n=1000, irr=3, risk_period=20, basehaz="constant")
head(ldata$full)
#> Key: <.id, start>
#>      .id     start      stop        U      A      Y  any_Y
#>    <int>     <num>     <num>    <num> <lgcl> <lgcl> <lgcl>
#> 1:    14   0.00000  28.63071 2.176387  FALSE  FALSE   TRUE
#> 2:    14  28.63071  48.63071 2.176387   TRUE  FALSE   TRUE
#> 3:    14  48.63071 192.09362 2.176387  FALSE  FALSE   TRUE
#> 4:    14 192.09362 212.09362 2.176387   TRUE  FALSE   TRUE
#> 5:    14 212.09362 249.20849 2.176387  FALSE  FALSE   TRUE
#> 6:    14 249.20849 269.20849 2.176387   TRUE  FALSE   TRUE

# piece-wise constant baseline hazard, IRR = 2.8 in 25 time
# units after the exposure
ldata <- sim_example_data(n=1000, irr=2.8, risk_period=25, basehaz="piecewise")
head(ldata$full)
#> Key: <.id, start>
#>      .id    start      stop          U      A      Y  any_Y
#>    <int>    <num>     <num>      <num> <lgcl> <lgcl> <lgcl>
#> 1:    29   0.0000  434.7625 -0.2004044  FALSE   TRUE   TRUE
#> 2:    29 434.7625  435.7625 -0.2004044  FALSE  FALSE   TRUE
#> 3:    29 435.7625 1000.0000 -0.2004044  FALSE  FALSE   TRUE
#> 4:    33   0.0000  295.9614  1.1432960  FALSE  FALSE   TRUE
#> 5:    33 295.9614  320.9614  1.1432960   TRUE  FALSE   TRUE
#> 6:    33 320.9614  444.4540  1.1432960  FALSE   TRUE   TRUE

# smooth baseline hazard, IRR = 2 in 40 time units after
# the exposure
ldata <- sim_example_data(n=1000, irr=2, risk_period=40, basehaz="smooth")
head(ldata$full)
#> Key: <.id, start>
#>      .id     start      stop        U      A      Y  any_Y
#>    <int>     <num>     <num>    <num> <lgcl> <lgcl> <lgcl>
#> 1:     9   0.00000  60.03995 1.865477  FALSE  FALSE   TRUE
#> 2:     9  60.03995 100.03995 1.865477   TRUE  FALSE   TRUE
#> 3:     9 100.03995 198.13569 1.865477  FALSE  FALSE   TRUE
#> 4:     9 198.13569 238.13569 1.865477   TRUE  FALSE   TRUE
#> 5:     9 238.13569 239.72755 1.865477  FALSE  FALSE   TRUE
#> 6:     9 239.72755 279.72755 1.865477   TRUE  FALSE   TRUE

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
```
