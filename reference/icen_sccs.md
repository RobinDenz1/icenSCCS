# Self-Controlled Case Series with Interval-Censored Events

This function can be used to apply the self-controlled case series
(SCCS) method, originally proposed by Farrington (1995) with
interval-censored events and exact exposure times. Interval-censored
event means, that the exact timing of the events of interest is not
known. Instead, only intervals during which the event has occured are
measured. See details.

## Usage

``` r
icen_sccs(exposures, events, id, risk_period,
          obs_start=0, obs_end, time="time",
          start="start", stop="stop",
          conf_int=TRUE, conf_level=0.95,
          basehaz="constant", cuts=NULL, knots=NULL,
          degree=3, optim_method="BFGS", ...)
```

## Arguments

- exposures:

  A `data.frame` containing exactly two columns: an `id` column with a
  unique person-identifier and a `time` column with the corresponding
  exact exposure times. Multiple exposures per `id` are allowed, as long
  as the exposure associated risk periods do not overlap.

- events:

  A `data.frame` containing exactly three columns: an `id` column with a
  unique person-identifier, a `start` column containing the left side of
  the censoring intervals and a `stop` column containing the right side
  of the censoring intervals. Multiple events per `id` are supported,
  even if they overlap.

- id:

  A single character string, specifying the unique person identifier in
  `exposures` and `events`.

- risk_period:

  A single positive number, specifying the length of the risk period
  associated with the exposure.

- obs_start:

  Either a single number specifying the start of the observation period
  (usually 0), or a `data.frame` like object structured similarly as the
  `exposures` and `events` arguments. Again, it should have two columns:
  `id` (the unique person identifier) and `time` (the start of the
  observation time for the individual). Contrary to exposures and events
  it needs to have exactly one entry for each `id` in `exposures`,
  otherwise an error will be produced.

- obs_end:

  Same as `obs_start`, but for the end of the observation period.

- time:

  A single character string, specifying the name of the exposure time
  column in `exposures`.

- start:

  A single character string, specifying the column containing the left
  side of the censoring intervals in `events`.

- stop:

  A single character string, specifying the column containing the right
  side of the censoring intervals in `events`.

- conf_int:

  Either `TRUE` or `FALSE`, specifying whether confidence intervals,
  p-values and associated statistics should be calculated. This is done
  based on the Hessian returned by
  [`optim`](https://rdrr.io/r/stats/optim.html) with `hessian=TRUE`. If
  users are not interested in such statistics, setting this argument to
  `FALSE` may safe some computation time.

- conf_level:

  A single number between 0 and 1, specifying the confidence level of
  the estimated confidence interval if `conf_int=TRUE`.

- basehaz:

  A single character string, specifying how the baseline hazard should
  be modelled in the likelihood. Allowed values are: `"constant"`, in
  which case the baseline hazard is assumed to be constant over time,
  `"piecewise"`, in which case the baseline hazard is assumed to be
  piece-wise constant over time and `"smooth"`, in which case the
  baseline hazard is assumed to be smooth over time and modelled using
  M-splines. If `basehaz="piecewise"`, the `cuts` argument also needs to
  be specified. If `basehaz="smooth"`, the `knots` and `degree`
  arguments should also be specified.

- cuts:

  A numeric vector defining points at which the time should be cut when
  using `basehaz="piecewise"`. For example, using
  `cuts = c(0, 100, 500)` would result in the baseline hazard being
  modelled as constant in the periods `(0, 100]` and `(100, 500]`. This
  argument essentially defines how the observation periods are
  stratified over time. It has no effect on the results when using
  `basehaz="smooth"`.

- knots:

  A numeric vector specifying the location of the knots used for the
  M-spline modelling when `basehaz="smooth"`. Corresponds to the
  argument of the same name as in the
  [`iSpline`](https://wwenjie.org/splines2/reference/iSpline.html)
  function, called internally to calculate the needed integrals. Note
  that the boundary knots are always set at 0 and `max_t`.

- degree:

  A single number specifying the degree of the spline. Corresponds to
  the argument of the same name as in the
  [`iSpline`](https://wwenjie.org/splines2/reference/iSpline.html)
  function, called internally to calculate the needed integrals.

- optim_method:

  A single character string, passed to the `method` argument of the
  [`optim`](https://rdrr.io/r/stats/optim.html) function.

- ...:

  Further arguments passed to the `control` argument of the
  [`optim`](https://rdrr.io/r/stats/optim.html) function.

## Details

Because the standard SCCS is based on a conditional likelihood of event
time intensities, the extension to interval-censored events is fairly
straightforward conceptually. In a standard SCCS, under a constant
baseline hazard (e.g. an event intensity that does not vary over time),
the contribution to the likelihood for a single individual \\i\\ with
\\K_i\\ observed events is given as:

\$\$L_i(\beta) = \displaystyle \prod\_{j = 1}^{K_i} \frac{\displaystyle
\lambda_i(T\_{ij})}{\displaystyle \int\_{0}^{\mathcal{T}\_i}
\lambda_i(t) dt}.\$\$

where \\\beta\\ is the exposure effect of interest on the log-scale,
\\\lambda_i(t)\\ is the event intensity, \\T\_{ij}\\ is the exact event
time for event \\j\\ and \\\mathcal{T}\_i\\ is the maximum observation
time of the individual. If the event is interval-censored instead,
\\T\_{ij}\\ are not observed directly. Instead we only observe
intervals:

\$\$C\_{ij} = (G\_{ij}, H\_{ij}\], \quad j = 1, ..., K_i.\$\$

The individual likelihood contribution can then be defined as:

\$\$L_i(\beta) = \displaystyle \prod\_{j = 1}^{K_i} \frac{\displaystyle
\int\_{G\_{ij}}^{H\_{ij}} \lambda_i(t) dt}{\displaystyle
\int\_{0}^{\mathcal{T}\_i} \lambda_i(t) dt}.\$\$

Under some assumptions, the required integrals can be calculated
directly from the data. The concrete equations and how time-varying
baseline hazards are handled is explained in detail in the associated
paper (Denz & Timmesfeld 2026).

## Author

Robin Denz

## Value

Returns a `icenSCCS` object, containing the following objects:

- `d_periods`: A `data.table` containing the supplied data in a period
  form used for optimizing the likelihood.

- `inputs`: A `list` containing the arguments supplied by the user.

- `beta`: The estimated beta coefficient for the exposure effect.

- `IRR`: Equivalent to `exp(beta)`.

- `SE`: Standard error for the estimated `beta`.

- `CI_beta`: Confidence interval for `beta`.

- `CI_IRR`: Confidence interval for `IRR`.

- `z`: Z-value used for calculation of the p-value.

- `p_value`: P-value for a test whether `beta = 0`.

- `lambda`: If `basehaz="piecewise"`, the estimated \\\lambda\\ values.

- `gamma`: If `basehaz="smooth"`, the estimated \\\gamma\\ values.

- `hessian`: The numerically differentiated Hessian matrix returned by
  [`optim`](https://rdrr.io/r/stats/optim.html).

- `vcov`: The variance covariance matrix estimated using the Hessian
  matrix.

- `logLik`: The final log-likelihood.

- `convergence`: An integer code. 0 indicates successful completion,
  other codes indicate non-convergence as described in the documentation
  of [`optim`](https://rdrr.io/r/stats/optim.html).

- `message`: A character string giving additional information returned
  by the optimizier, or `NULL`.

If `conf_int=FALSE`, all objects associated with statistical inference
(confidence intervals, standard errors etc.) will be `NULL`.

## See also

[`sim_example_data`](https://robindenz1.github.io/icenSCCS/reference/sim_example_data.md)

## References

Robin Denz und Nina Timmesfeld (2026). "Self-Controlled Case Series with
Interval-Censored Events". arXiv preprint. doi:
10.48550/arXiv.2612.34282

Farrington, C. Paddy (1995). "Relative Incidence Estimation from Case
Series for Vaccine Safety Evaluation". In: Biometrics 51.1, pp. 228–235.
doi: 10.2307/2533328.

Farrington, Paddy, Heather Whitaker, and Yonas Ghebremichael
Weldeselassie (2018). Self-Controlled Case Series Studies: A Modelling
Guide with R. Boca Raton: CRC Press.

## Examples

``` r
library(data.table)
#> 
#> Attaching package: ‘data.table’
#> The following object is masked from ‘package:base’:
#> 
#>     %notin%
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
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           1558
#>   Exposure instances:    5932
#>   Event intervals:       1786
#>   Risk period:           40
#>   Observation period:    [0, 1000]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper      z p-value
#>     0.906 0.086 2.474        2.090        2.928 10.520  <0.001
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -4072.601
#> ──────────────────────────────────────────────────────────────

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
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           1558
#>   Exposure instances:    5932
#>   Event intervals:       1786
#>   Risk period:           40
#>   Observation period:    [0, 1000]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper      z p-value
#>     0.912 0.089 2.489        2.092        2.960 10.296  <0.001
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -4065.227
#> ──────────────────────────────────────────────────────────────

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
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           1558
#>   Exposure instances:    5932
#>   Event intervals:       1786
#>   Risk period:           40
#>   Observation period:    [0, 1000]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper      z p-value
#>     0.908 0.090 2.479        2.080        2.954 10.140  <0.001
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -4066.588
#> ──────────────────────────────────────────────────────────────
```
