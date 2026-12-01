# Extract variance-covariance matrix from a wnpmle object

Returns the full variance-covariance matrix for (beta, Lambda). To get
only the beta part, use `vcov(fit)[1:p, 1:p]`.

## Usage

``` r
# S3 method for class 'wnpmle'
vcov(object, ...)
```

## Arguments

- object:

  A `wnpmle` object.

- ...:

  Ignored.

## Value

A numeric matrix containing the variance-covariance matrix for the
regression coefficients and cumulative baseline mean function. Returns
an error if `se = "none"` was used in `wnpmle_fit`.
