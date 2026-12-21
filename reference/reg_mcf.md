# Mean cumulative function of recurrent events

The expected number of events per subject by time t, \\\mu(t) =
\sum\_{t_k \le t} d_k / Y_k\\ (Nelson 1988), with each subject at risk
over its observation windows (counting-process rows
`Surv(start, stop, event)`, several per subject, or one row
`Surv(stop, event)` per event gap), for each group of the right-hand
side, with the robust variance of Lawless and Nadeau (1995) (each
subject's residual process summed over its rows), pointwise intervals on
the log scale, and each group's difference from the first. It is Aalen's
additive model with an intercept only, clustered by subject, computed by
the same one-sweep engine as
[`aalen_reg()`](https://nateoconnellphd.github.io/omnireg/reference/aalen_reg.md).

## Usage

``` r
reg_mcf(formula, data, id, level = 0.95)
```

## Arguments

- formula:

  `Surv(start, stop, event) ~ group` (or `~ 1`)

- data:

  data frame

- id:

  name of the subject identifier

- level:

  confidence level

## Value

an object of class `"reg_mcf"` with the curves (`curves`) and
differences (`differences`)

## Examples

``` r
set.seed(1)
one <- function(i) {
  g <- i %% 2
  tt <- cumsum(rexp(6, 0.5 + 0.5 * g)); tt <- tt[tt < 5]
  data.frame(id = i, g = g, start = c(0, tt), stop = c(tt, 5),
             event = c(rep(1, length(tt)), 0))
}
d <- do.call(rbind, lapply(1:60, one))
reg_mcf(Surv(start, stop, event) ~ g, d, id = "id")
#> Mean cumulative function: 60 subjects, 203 events
#> 
#> 0:
#>   time    mcf std.error conf.low conf.high
#>  1.475 0.5667    0.1124   0.3842    0.8359
#>  2.585 1.1000    0.1517   0.8395    1.4410
#>  3.593 1.6670    0.1587   1.3830    2.0090
#>  4.986 2.2000    0.2329   1.7880    2.7070
#> 
#> 1:
#>    time   mcf std.error conf.low conf.high
#>  0.9259 1.167    0.1569   0.8963     1.519
#>  2.1380 2.300    0.2755   1.8190     2.909
#>  3.5880 3.433    0.2776   2.9300     4.023
#>  4.9230 4.567    0.2736   4.0610     5.136
```
