# Extract the estimated baseline mean function

Returns a data frame with the estimated cumulative baseline mean
function Lambda(t) and its increments lambda(t), together with standard
errors and pointwise 95% confidence intervals.

## Usage

``` r
baseline(object, conf_level = 0.95, ...)
```

## Arguments

- object:

  A `wnpmle` object.

- conf_level:

  Confidence level for the pointwise intervals (default 0.95).

- ...:

  Ignored.

## Value

A data frame with columns:

- time:

  Recurrent event times.

- lambda:

  Estimated baseline increments.

- Lambda:

  Estimated cumulative baseline mean.

- se_Lambda:

  Standard error of Lambda (if SE was estimated).

- lower:

  Lower pointwise confidence band for Lambda.

- upper:

  Upper pointwise confidence band for Lambda.

## Examples

``` r
# \donttest{
bdata <- bladder_prep()
bdata_clean <- bdata[, c("id", "time", "status", "treat", "num", "size")]
fit <- wnpmle_fit(Surv(time, status) ~ treat + num + size,
                  data = bdata_clean, id = "id", model = "log", r = 1)
bl <- baseline(fit)
head(bl)
#>   time      lambda     Lambda   se_Lambda lower      upper
#> 1    1 0.006387780 0.00638778 0.007118459     0 0.02033970
#> 2    1 0.007120273 0.01350805 0.008748396     0 0.03065459
#> 3    1 0.007233812 0.02074186 0.013797920     0 0.04778529
#> 4    2 0.007261650 0.02800351 0.017903435     0 0.06309360
#> 5    2 0.007338704 0.03534222 0.021309702     0 0.07710847
#> 6    2 0.007417629 0.04275985 0.025063905     0 0.09188420
# }
```
