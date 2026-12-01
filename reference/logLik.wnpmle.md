# Log-likelihood for wnpmle objects

Log-likelihood for wnpmle objects

## Usage

``` r
# S3 method for class 'wnpmle'
logLik(object, ...)
```

## Arguments

- object:

  A `wnpmle` object.

- ...:

  Ignored.

## Value

An object of class `"logLik"` with the log-likelihood value, degrees of
freedom (`df`) equal to the number of regression coefficients plus the
number of baseline jumps, and number of observations (`nobs`).
