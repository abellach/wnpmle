# Takeuchi information criterion for the weighted NPMLE

Computes Takeuchi's information criterion (TIC) for a fitted `wnpmle`
model. The weighted NPMLE maximizes an inverse probability of censoring
weighted log-likelihood, for which the information equality need not
hold. TIC therefore replaces the AIC penalty \\2p\\ by
\\2\\\mathrm{tr}(\mathcal{I}\_n^{-1}\widehat\Sigma_n)\\, where
\\\mathcal{I}\_n\\ is the observed information and \\\widehat\Sigma_n\\
the censoring-corrected meat of the sandwich estimator: \$\$\mathrm{TIC}
= -2\\\ell(\hat\theta) +
2\\\mathrm{tr}(\mathcal{I}\_n^{-1}\widehat\Sigma_n).\$\$

## Usage

``` r
TIC(object, ...)

# S3 method for class 'wnpmle'
TIC(object, fisher = NULL, details = FALSE, ...)
```

## Arguments

- object:

  A `wnpmle` object fitted with a sandwich variance estimator
  (`se = "sandwich_adj"`, the default, or `"sandwich"`).

- ...:

  Ignored.

- fisher:

  Optional `wnpmle` object for the same model and data, fitted with
  `se = "fisher"`. If `NULL` (default), the model is refitted with
  `se = "fisher"`; this requires that the data used in the original call
  are still available.

- details:

  Logical; if `TRUE`, also return the penalty, the number of parameters,
  AIC and the log-likelihood (default `FALSE`).

## Value

A numeric scalar giving the TIC value. With `details = TRUE`, a named
vector with `TIC`, `penalty` (the trace
\\\mathrm{tr}(\mathcal{I}\_n^{-1}\widehat\Sigma_n)\\), `p` (the number
of parameters, including the baseline jumps), `AIC` (\\-2\ell + 2p\\
with this `p`) and `loglik`.

## Details

The trace is computed from the full covariance matrices of \\(\beta,
\Lambda)\\: \\\mathrm{tr}(\mathcal{I}\_n^{-1}\widehat\Sigma_n) =
\mathrm{tr}(V_S V_F^{-1})\\, with \\V_S =
\mathcal{I}\_n^{-1}\widehat\Sigma_n\mathcal{I}\_n^{-1}\\ the sandwich
and \\V_F = \mathcal{I}\_n^{-1}\\ the inverse Fisher information. The
trace is invariant to the parametrization of the baseline (jumps or
cumulative values).

For a correctly specified model with a genuine likelihood the penalty
equals `p` asymptotically, and TIC reduces to AIC. Since all Box-Cox and
logarithmic transformation models have the same number of parameters,
AIC compares log-likelihoods only, whereas TIC can give different
transformations different penalties. The trace is estimated, so TIC is
noisier than AIC in small samples.

The penalty should not exceed `p` by much; a penalty clearly larger than
`p` points to a problem with the variance estimate.

## References

Takeuchi, K. (1976). Distribution of informational statistics and a
criterion of model fitting. *Suri-Kagaku (Mathematical Sciences)*, 153,
12-18 (in Japanese).

Konishi, S. and Kitagawa, G. (1996). Generalised information criteria in
model selection. *Biometrika*, 83, 875-890.

## See also

[`wnpmle_fit`](https://abellach.github.io/wnpmle/reference/wnpmle_fit.md),
[`AIC.wnpmle`](https://abellach.github.io/wnpmle/reference/AIC.wnpmle.md)

## Examples

``` r
# \donttest{
  dat <- bladder_prep()
  fit <- wnpmle_fit(Surv(time, status) ~ treat + num + size, data = dat,
                    id = "id", model = "boxcox", rho = 1)
  TIC(fit)
#> [1] 1636.576
  TIC(fit, details = TRUE)
#>       TIC   penalty         p       AIC    loglik 
#> 1636.5762  134.7121  135.0000 1637.1519 -683.5759 
# }
```
