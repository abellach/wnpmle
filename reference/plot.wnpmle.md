# Plot method for wnpmle objects

Plots the estimated cumulative baseline mean function Lambda(t) with
optional pointwise confidence bands.

## Usage

``` r
# S3 method for class 'wnpmle_cmprsk'
plot(x, conf_bands = TRUE, ...)

# S3 method for class 'wnpmle'
plot(x, conf_bands = TRUE, ...)
```

## Arguments

- x:

  A `wnpmle` object.

- conf_bands:

  Logical; if `TRUE` (default), adds pointwise 95\\ confidence bands
  when available.

- ...:

  Additional graphical parameters passed to `plot`.

## Value

No return value, called for side effects (produces a plot).
