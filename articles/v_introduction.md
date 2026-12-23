# Self-Controlled Case Series with Interval-Censored Events in R

## Introduction

In this small vignette, we introduce the `icenSCCS` package, which can
be used to apply the self-controlled case series (SCCS) design,
originally introduced by Farrington (1995) and extended to
interval-censored data by Denz and Timmesfeld (2026a). In the SCCS
design, individuals are used as their own controls over time. More
precisely, the time in a risk period after some exposure is compared to
the remaining time within each individual. This has the nice effect that
all confounders that do not vary over time are automatically adjusted
for, even if they are unmeasured or even unknown. More details on the
method are given in Farrington et al. (2018).

The usual SCCS methods assume that the exact time of the events is
known. This is not always the case. In health claims data, for example,
we often only know that an event happened during a specific quarter. In
this case, we know that the event happened during a specific *interval*,
defined by a start and stop date. This is called interval-censoring (Sun
2006). This package uses an adapted likelihood to support such
interval-censored events in the SCCS design.

## Installation

The package is currently not available on CRAN, but may be installed
using the `remotes` package:

``` r

remotes::install_github("RobinDenz1/icenSCCS")
```

We load some packages here, although not all of them are required for
usage of `icenSCCS`. Some are only needed for the specific contents of
this vignette.

``` r

library(icenSCCS)
library(data.table)
library(ggplot2)
library(splines2)
library(SCCS)
```

## The Method

The standard SCCS is based on a conditional likelihood of event time
intensities, the extension to interval-censored events is fairly
straightforward conceptually. In a standard SCCS, under a constant
baseline hazard (e.g. an event intensity that does not vary over time),
the contribution to the likelihood for a single individual $`i`$ with
$`K_i`$ observed events is given as (Whitaker et al. 2006):

``` math
L_i(\beta) = \displaystyle \prod_{j = 1}^{K_i} \frac{\displaystyle \lambda_i(T_{ij})}{\displaystyle \int_{0}^{\mathcal{T}_i} \lambda_i(t) dt}.
```

where $`\beta`$ is the exposure effect of interest on the log-scale,
$`\lambda_i(t)`$ is the event intensity, $`T_{ij}`$ is the exact event
time for event $`j`$ and $`\mathcal{T}_i`$ is the maximum observation
time of the individual. If the event is interval-censored instead,
$`T_{ij}`$ is not observed directly. Instead we only observe intervals:

``` math
C_{ij} = (G_{ij}, H_{ij}], \quad j = 1, ..., K_i.
```

The individual likelihood contribution can then be defined as:

``` math
L_i(\beta) = \displaystyle \prod_{j = 1}^{K_i} \frac{\displaystyle \int_{G_{ij}}^{H_{ij}} \lambda_i(t) dt}{\displaystyle \int_{0}^{\mathcal{T}_i} \lambda_i(t) dt}.
```

Under the assumption that events are generated to a non-homogeneous
Poisson process with intensity:

``` math
\lambda_i(t) = \delta_i \, \lambda_0(t) \, \exp\{\beta A_i(t)\},
```

where $`\delta_i`$ captures all individual-level effects that do not
vary over time, $`\lambda_0(t)`$ is a common baseline hazard and
$`A_i(t)`$ is a risk period indicator, the required integrals can be
calculated directly from the data. Numerical optimization techniqes may
then be used to maximize the resulting full likelihood (Nocedal and
Wright 2006). The package uses
[`optim()`](https://rdrr.io/r/stats/optim.html) internally. Specific
likelihood equations and how time-varying baseline hazards are handled
is explained in detail in the associated paper (Denz and Timmesfeld
2026a).

## Illustrative Examples

### Simulated data

To illustrate the usage of the function, we can use the
[`sim_example_data()`](https://robindenz1.github.io/icenSCCS/reference/sim_example_data.md)
function to obtain some simulated example data:

``` r

set.seed(2134)
ldata <- sim_example_data(n=10000, irr=2.4, risk_period=30, max_t=1080)
```

This function uses the `simDAG` R package (Denz and Timmesfeld 2026b) to
simulate data according to a suitable event process that fulfills all
required assumptions. It includes a time-invariant confounder $`U`$,
which has a causal effect on both the event intensity and the exposure,
a recurrent event outcome and potentially multiple exposure episodes.
Using the specification above, we simulate data for 10000 individuals
over 1080 time units with a true risk period length after exposure of 30
time units. During the risk period, the intensity of the event is
multiplied by the factor 2.4.

We can inspect the full simulated data using:

``` r

head(ldata$full)
#> Key: <.id, start>
#>      .id     start      stop        U      A      Y  any_Y
#>    <int>     <num>     <num>    <num> <lgcl> <lgcl> <lgcl>
#> 1:    26   0.00000  43.13408 2.141595  FALSE  FALSE   TRUE
#> 2:    26  43.13408  73.13408 2.141595   TRUE  FALSE   TRUE
#> 3:    26  73.13408 258.30616 2.141595  FALSE  FALSE   TRUE
#> 4:    26 258.30616 288.30616 2.141595   TRUE  FALSE   TRUE
#> 5:    26 288.30616 954.37711 2.141595  FALSE  FALSE   TRUE
#> 6:    26 954.37711 984.37711 2.141595   TRUE  FALSE   TRUE
```

This data is in the start-stop format, showing that individual with
`.id = 74` has experienced a single exposure episode (at
$`t \approx 1065.39`$) and a single event (at $`t \approx 420.18`$). If
we had access to this data, there would be no need to use the `icenSCCS`
package. We could simply apply the standard SCCS, because exact event
times are known. The
[`sim_example_data()`](https://robindenz1.github.io/icenSCCS/reference/sim_example_data.md)
function, however, also introduces artifical interval-censoring. The
interval-censored version of the events can be accessed using:

``` r

head(ldata$events_cens)
#> Key: <.id>
#>      .id start  stop
#>    <int> <num> <num>
#> 1:    26  1000  1080
#> 2:    37  1000  1080
#> 3:    38  1000  1080
#> 4:    39  1000  1080
#> 5:    74   200   300
#> 6:    79   400   500
```

Here we can see that for `.id = 74`, it is only known that the event
happened somwhere in the interval $`(400, 500]`$. Along with the exact
exposure times included in `ldata$exposures`, we can easily use the main
function of the package
[`icen_sccs()`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)
as follows:

``` r

fit <- icen_sccs(
  exposures = ldata$exposures,
  events = ldata$events_cens,
  id = ".id",
  time = ".time",
  risk_period = 30,
  obs_start = 0,
  obs_end = 1080,
  basehaz = "constant"
)
```

Here, apart from supplying the exact exposure times and
interval-censored events, we also need to tell the function what the
`id` is called which identifies individuals, what the column including
the `time`s is called and how long the `risk_period` should be. Since we
used 30 in the
[`sim_example_data()`](https://robindenz1.github.io/icenSCCS/reference/sim_example_data.md)
call, we use 30 again here. Additionally, we have to specify the
observation period for each individual. In the simulation, all
individuals are observed for the same duration, namely from 0 to
`max_t`, which we set to 1080 earlier. In real applications,
individual-level observation times may be set, as will be illustrated
later. Finally, we use a constant baseline hazard here, essentially
assuming $`\lambda_0(t) = c`$. The results can be inspected using:

``` r

summary(fit)
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           825
#>   Exposure instances:    3700
#>   Event intervals:       948
#>   Risk period:           30
#>   Observation period:    [0, 1080]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
#>     0.735 0.143 2.085        1.574        2.763 5.123  <0.001
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -2264.630
#> ──────────────────────────────────────────────────────────────
```

We obtain an estimated incidence rate ratio (IRR) of 2.085, which is
fairly close to the actual underlying IRR of 2.4. Even though this
worked fairly well, it is actually a misspecified model. The simulation
conducted by
[`sim_example_data()`](https://robindenz1.github.io/icenSCCS/reference/sim_example_data.md)
uses both a time-varying baseline hazard for the event intensity and a
time-varying baseline hazard for the exposure intensity. Ignoring these
time-trends may lead to biased estimates. We should therefore not rely
on a constant baseline hazard, as specified by `basehaz = "constant"`.

Instead, we may use a flexible M-Spline based specification:

``` r

fit <- icen_sccs(
  exposures = ldata$exposures,
  events = ldata$events_cens,
  id = ".id",
  time = ".time",
  risk_period = 30,
  obs_start = 0,
  obs_end = 1080,
  basehaz = "smooth",
  knots = seq(100, 900, 100),
  degree = 3
)
summary(fit)
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           825
#>   Exposure instances:    3700
#>   Event intervals:       948
#>   Risk period:           30
#>   Observation period:    [0, 1080]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
#>     0.717 0.146 2.048        1.537        2.728 4.898  <0.001
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -2257.970
#> ──────────────────────────────────────────────────────────────
```

Here, we placed spline knots at equally spaced intervals of length 100
with `degree = 3` to model the baseline hazard of the event intensity
more flexibly. A similar extension is available for the regular SCCS
(Ghebremichael-Weldeselassie et al. 2014). The resulting IRR is 2.048,
which is actually even close to the real IRR. We may additionally
visually inspect the fitted shape of the baseline hazard and exposure
time-effects using the associated
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method:

``` r

plot(fit)
```

![](v_introduction_files/figure-html/unnamed-chunk-10-1.png)

A clear time trend can be seen in both.

### Convulsions after MMR vaccination

We now move on to a more realistic example. The excellent `SCCS` R
package (Farrington et al. 2018) includes multiple different datasets.
One of these is the `condat` dataset, which can be inspected using:

``` r

head(condat)
#>   case sta end conv hib mmr sex gap cen rec ngrp
#> 1    1 366 730  397  NA 403   2 333   0   1    1
#> 2    2 366 730  391  NA 444   2 339   0   1    1
#> 3    3 366 730  425  NA  NA   2 305   0   1    1
#> 4    4 366 730  399  NA 390   1 331   0   1    1
#> 5    5 366 730  424  NA 543   1  63   1   1    2
#> 6    5 366 730  487  NA 543   1 153   1   2    2
```

In this dataset, children were followed in their second year of life.
The timing of an MMR vaccination and the timing of convulsions was
measured to investigate whether the MMR vaccination raises the hazard of
convulsions in a short risk period after vaccination (Farrington et al.
2018; Hanf et al. 2013). Here, `case` identifies the children, `sta` and
`end` give the age of the children in days during which the children
were under observation, `conv` gives the age at convulsions and `mmr`
the age at vaccination. Children may have experienced multiple
vaccinations or convulsions. If so, they are included in multiple rows,
like `case = 5`.

Suppose that we want to estimate the IRR associated with a risk period
of 14 days after MMR vaccination on convulsions. Using the standard
`SCCS` package, this could easily be done using the following code:

``` r

standardsccs(event ~ mmr, indiv = case, astart = sta, aend = end,
             aevent = conv, adrug = mmr, aedrug = mmr + 14, expogrp = 1,
             data = condat)
#> Call:
#> coxph(formula = Surv(1 + 0 * event, event) ~ mmr + strata(indivL) + 
#>     offset(log(interval)), data = chopdat, method = "exact")
#> 
#>   n= 6668, number of events= 2435 
#> 
#>         coef exp(coef) se(coef)     z Pr(>|z|)    
#> mmr1 0.67087   1.95594  0.07887 8.506   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#>      exp(coef) exp(-coef) lower .95 upper .95
#> mmr1     1.956     0.5113     1.676     2.283
#> 
#> Concordance= 0.845  (se = 0.008 )
#> Likelihood ratio test= 60.59  on 1 df,   p=7e-15
#> Wald test            = 72.35  on 1 df,   p=<2e-16
#> Score (logrank) test = 75  on 1 df,   p=<2e-16
```

This returns an IRR of approximately 1.955 (contained in the `exp(coef)`
column). Suppose, however, that we do not actually have access to the
exact times of convulsions. Maybe we only have access to the health
claims data measured on a quarterly basis. We will repeat the analysis
below, using an artificially censored version of this dataset.

First, we extract the observation periods and exact event and exposure
times:

``` r

# read data from SCCS package
data <- as.data.table(condat)
setkey(data, case)

# remove all individuals with no events in observation period
# and remove events that do not fall within as well
data <- subset(data, conv > sta & conv <= end)

# individual observation start and end
obs_start <- data[, .(time = min(sta)), by=case]
obs_end <- data[, .(time = min(end)), by=case]
obs <- merge(obs_start, obs_end, by="case")
colnames(obs) <- c("case", "begin", "end")

# convolution events
events <- data[, c("case", "conv")]
setnames(events, old="conv", new="time")

# exposures
exposures <- unique(data, by=c("case", "mmr"))[, c("case", "mmr")]
exposures <- subset(exposures, !is.na(mmr))
setnames(exposures, old="mmr", new="time")
```

The resulting datasets look like this:

``` r

head(obs_start)
#> Key: <case>
#>     case  time
#>    <int> <int>
#> 1:     1   366
#> 2:     2   366
#> 3:     3   366
#> 4:     4   366
#> 5:     5   366
#> 6:     6   367
```

``` r

head(obs_end)
#> Key: <case>
#>     case  time
#>    <int> <int>
#> 1:     1   730
#> 2:     2   730
#> 3:     3   730
#> 4:     4   730
#> 5:     5   730
#> 6:     6   730
```

``` r

head(exposures)
#> Key: <case>
#>     case  time
#>    <int> <int>
#> 1:     1   403
#> 2:     2   444
#> 3:     4   390
#> 4:     5   543
#> 5:     6   381
#> 6:     8   406
```

``` r

head(events)
#> Key: <case>
#>     case  time
#>    <int> <int>
#> 1:     1   397
#> 2:     2   391
#> 3:     3   425
#> 4:     4   399
#> 5:     5   424
#> 6:     5   487
```

Afterwards, we artificially censor the events using the following code:

``` r

## convenience function to artifically censor data
apply_interval_censoring <- function(d_events, cens_width, max_t,
                                     keep_overlap_events=FALSE,
                                     offset=0) {
  
  start <- stop <- .time <- NULL
  
  d_events[, stop  := offset + ceiling((time - offset) / cens_width) * 
             cens_width]
  d_events[, start := stop - cens_width]
  d_events[, stop  := pmin(stop, max_t)]
  d_events[, time := NULL]
  
  if (!keep_overlap_events) {
    d_events <- unique(d_events)
  }
  
  return(d_events)
}

# induce the censoring
events_cens <- apply_interval_censoring(
  d_events = events,
  cens_width = 90,
  keep_overlap_events = TRUE,
  max_t = Inf
)
    
# make sure that intervals lie within observation time
events_cens <- merge(events_cens, obs, by="case", all.x=TRUE, all.y=FALSE,                    
                     allow.cartesian=TRUE)
events_cens[start < begin, start := begin]
events_cens[stop > end, stop := end]
events_cens[, begin := NULL]
events_cens[, end := NULL]
```

Here, we divided the time-axis into bins of length 90. Any event falling
into a bin is coarsened to be equal to that bin. The results look like
this:

``` r

head(events_cens)
#> Key: <case>
#>     case  stop start
#>    <int> <num> <num>
#> 1:     1   450   366
#> 2:     2   450   366
#> 3:     3   450   366
#> 4:     4   450   366
#> 5:     5   450   366
#> 6:     5   540   450
```

In reality, we would never artificially induce censoring. This is only
done for illustrative purposes. Now we can use
[`icen_sccs()`](https://robindenz1.github.io/icenSCCS/reference/icen_sccs.md)
again to fit the SCCS method:

``` r

fit <- icen_sccs(
  exposures = exposures,
  events = events_cens,
  id = "case",
  risk_period = 14,
  obs_start = obs_start,
  obs_end = obs_end,
  basehaz = "piecewise",
  cuts = c(0, seq(400, 700, 100), Inf)
)
summary(fit)
#> 
#> ──────────────────────────────────────────────────────────────
#> Interval-censored Self-Controlled Case Series
#> ──────────────────────────────────────────────────────────────
#> Study information:
#>   Individuals:           2198
#>   Exposure instances:    2029
#>   Event intervals:       2429
#>   Risk period:           14
#>   Observation period:    [366, 730]
#> 
#> Estimation results:
#> 
#>  log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
#>     0.489 0.234 1.631        1.031        2.579 2.093   0.036
#> 
#> Optimization:
#>   Method:                BFGS
#>   Status:                converged
#>   Log-likelihood:        -3252.816
#> ──────────────────────────────────────────────────────────────
```

Here we used a piecewise constant baseline hazard specification to
showcase that this is also possible. The results are not exactly the
same, but the 95% confidence interval comfortably includes the point
estimate obtained using the exact event times. Note that the confidence
interval is also much wider than the previous one, due to the loss of
information induced through interval-censoring.

## Discussion

The SCCS design is a very powerful method, if its assumptions are met.
Due to its efficient usage of observation time, it often beats other
self-controlled methods in terms of power and mean-squared error
(Takeuchi et al. 2018). The `icenSCCS` package allow users to apply this
useful method even if the exact timing of the events is not known. The
paper associated with this package is currently under review.

## References

Denz, Robin, and Nina Timmesfeld. 2026a. *Self-Controlled Case Series
with Interval-Censored Events*. arXiv Preprint.
<https://doi.org/10.48550/arXiv.2612.34282>.

Denz, Robin, and Nina Timmesfeld. 2026b. “Simulating Complex
Cross-Sectional and Longitudinal Data Using the simDAG r Package.”
*Journal of Statistical Software* 116 (2): 1–40.
<https://doi.org/10.18637/jss.v116.i02>.

Farrington, C. Paddy. 1995. “Relative Incidence Estimation from Case
Series for Vaccine Safety Evaluation.” *Biometrics* 51 (1): 228–35.
<https://doi.org/10.2307/2533328>.

Farrington, Paddy, Heather Whitaker, and Yonas Ghebremichael
Weldeselassie. 2018. *Self-Controlled Case Series Studies: A Modelling
Guide with r*. CRC Press.

Ghebremichael-Weldeselassie, Yonas, Heather J. Whitaker, and C. Paddy
Farrington. 2014. “Self-Controlled Case Series Method with Smooth Age
Effect.” *Statistics in Medicine* 33: 639–49.
<https://doi.org/10.1002/sim.5949>.

Hanf, Matthieu, Catherine Quantin, Paddy Farrington, et al. 2013.
“Validation of the French National Health Insurance Information System
as a Tool in Vaccine Safety Assessment: Application to Febrile
Convulsions After Pediatric Measles/Mumps/Rubella Immunization.”
*Vaccine* 31: 5856–62. <https://doi.org/10.1016/j.vaccine.2013.09.052>.

Nocedal, Jorge, and Stephen J. Wright. 2006. *Numerical Optimization*.
Springer. <https://doi.org/10.1007/978-0-387-40065-5>.

Sun, Jianguo. 2006. *The Statistical Analysis of Interval-Censored
Failure Time Data*. Springer.

Takeuchi, Yoshinori, Tomohiro Shinozaki, and Yutaka Matsuyama. 2018. “A
Comparison of Estimators from Self-Controlled Case Series,
Case-Crossover Design, and Sequence Symmetry Analysis for
Pharmacoepidemiological Studies.” *BMC Medical Research Methodology* 18
(1). <https://doi.org/10.1186/s12874-017-0457-7>.

Whitaker, Heather J., C. Paddy Farrington, Bart Spiessens, and Patrick
Musonda. 2006. “Tutorial in Biostatistics: The Self-Controlled Case
Series Method.” *Statistics in Medicine* 25 (10): 1768–97.
<https://doi.org/10.1002/sim.2302>.
