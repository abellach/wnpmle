# Summary method for wnpmle objects

Summary method for wnpmle objects

## Usage

``` r
# S3 method for class 'wnpmle_cmprsk'
summary(object, tau_grid = TRUE, times = NULL, ...)

# S3 method for class 'wnpmle'
summary(object, tau_grid = TRUE, times = NULL, ...)
```

## Arguments

- object:

  A `wnpmle` object.

- tau_grid:

  Logical; if `TRUE` (default), also show Lambda at tau/4, tau/2, and
  tau.

- times:

  Optional numeric vector of time points at which the cumulative
  baseline is shown instead of tau/4, tau/2 and tau, e.g.
  `times = c(365, 730)`.

- ...:

  Ignored.

## Value

An object of class `summary.wnpmle`, printed with the coefficient table
and Lambda at tau/4, tau/2 and tau.
