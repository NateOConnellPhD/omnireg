# Restricted cubic spline basis

Linear beyond the boundary knots; nk knots at Harrell's default
quantiles, or given knots. Columns: x, then nk - 2 nonlinear terms
(scaled by the squared knot range).

## Usage

``` r
rcs(x, nk = 5, knots = NULL)
```

## Arguments

- x:

  numeric vector

- nk:

  number of knots (3 to 7) when knots are not given

- knots:

  knot locations
