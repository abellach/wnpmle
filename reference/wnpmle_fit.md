# Fit Weighted NPMLE for Survival Data with Recurrent or Competing Events

Estimates the weighted nonparametric maximum likelihood estimator
(wNPMLE) for the marginal mean function of recurrent events in the
presence of a competing terminal event (`type = "recurrent"`), or for
the subdistribution of a competing risk (`type = "cmprsk"`). Two
transformation models are supported: the Box-Cox model and the
logarithmic model.

## Usage

``` r
wnpmle_fit(
  formula,
  data,
  id = "id",
  type = c("recurrent", "cmprsk", "cmprsk_ltrc"),
  model = c("boxcox", "log"),
  rho = 1,
  r = NULL,
  tau = NULL,
  se = c("sandwich_adj", "sandwich", "fisher", "none"),
  init_beta = NULL,
  control = list(),
  silent = TRUE
)
```

## Arguments

- formula:

  A formula of the form `Surv(time, status) ~ covariates`, where
  `status` takes value `1` for a recurrent event (`type = "cmprsk"`: the
  event of interest), `2` for the terminal event (`type = "cmprsk"`: the
  competing event), and `0` for censoring.

- data:

  A data frame containing the variables in `formula` and an `id` column
  identifying subjects.

- id:

  Name of the subject identifier column in `data` (default: `"id"`).

- type:

  Type of analysis: `"recurrent"` (default; recurrent events with a
  competing terminal event, one or more rows per subject) or `"cmprsk"`
  (competing risks, one row per subject). A future version will add
  `"cmprsk_ltrc"` (competing risks with left truncation and right
  censoring).

- model:

  Transformation model: `"boxcox"` (default) or `"log"`.

- rho:

  Box-Cox parameter rho for `model = "boxcox"` (default 1: the Ghosh-Lin
  model, or the Fine-Gray model for `type = "cmprsk"`). For
  `model = "log"`, use `r`; `rho` is still accepted there for backward
  compatibility.

- r:

  Parameter r of the logarithmic model, `G(x) = log(1 + r*x) / r`, for
  `model = "log"` (default 1: the proportional odds model). Not used for
  `model = "boxcox"`.

- tau:

  Follow-up truncation time. Kaplan-Meier censoring weights are
  truncated at `tau`. If `NULL` (default), uses the maximum observed
  time.

- se:

  Variance estimation method: `"sandwich_adj"` (default, sandwich with
  censoring correction), `"sandwich"` (plain sandwich), `"fisher"`
  (inverse Hessian), or `"none"`.

- init_beta:

  Initial values for regression coefficients (default: all zeros).

- control:

  A list of control parameters passed to
  [`nlminb`](https://rdrr.io/r/stats/nlminb.html).

- silent:

  Suppress TMB output (default: `TRUE`).

## Value

An object of class `"wnpmle"` with components:

- coefficients:

  Estimated regression coefficients (beta).

- se:

  Standard errors for the regression coefficients.

- Lambda:

  Estimated cumulative baseline mean function, evaluated at the
  recurrent event times.

- lambda:

  Estimated baseline increments.

- event_times:

  Recurrent event times at which Lambda is estimated.

- loglik:

  Log-likelihood at the optimum.

- vcov:

  Full variance-covariance matrix for (beta, Lambda).

- model:

  Transformation model used.

- rho:

  Transformation parameter used.

- tau:

  Truncation time used.

- n:

  Number of subjects.

- n_events:

  Named vector: recurrent events, terminal events, censored.

- convergence:

  Convergence message from `nlminb`.

- call:

  The matched call.

## Details

**Analysis types:** `type = "recurrent"` models the marginal mean
\\\mu(t \mid z) = G\\e^{\beta^T z}\Lambda(t)\\\\ of recurrent events
with a competing terminal event (Bellach and Kosorok, 2026).
`type = "cmprsk"` models the cumulative incidence of the event of
interest, \\F_1(t \mid z) = 1 - \exp\[-G\\e^{\beta^T z}\Lambda(t)\\\]\\
(Bellach, Kosorok, Rüschendorf and Fine, 2019); \\\rho = 1\\ in the
Box-Cox model is the Fine-Gray model. For `type = "cmprsk"`, subjects
observed beyond `tau`, and the last subjects once the Kaplan-Meier
estimate of the censoring distribution drops below 0.05, are censored
just after `tau`; the result has class `c("wnpmle_cmprsk", "wnpmle")`,
and [`predict()`](https://rdrr.io/r/stats/predict.html) returns
cumulative incidences.

**Transformation models:** The two models differ in the link function
\\G\\:

- **Box-Cox**: \\G(x) = ((1 + x)^\rho - 1) / \rho\\, with \\G(x) \to
  \log(1+x)\\ as \\\rho \to 0\\.

- **Logarithmic**: \\G(x) = \log(1 + r \cdot x) / r\\, with \\G(x) \to
  x\\ as \\r \to 0\\.

Both are estimated via automatic differentiation using TMB. The sandwich
variance estimator accounts for the estimation of the censoring weights.
The censoring-corrected sandwich adds an influence function correction
for the Kaplan-Meier censoring weight estimation.

## References

Bellach, A. and Kosorok, M.R. (2026). Pseudo-likelihood regression for
the marginal rate of recurrent events with a competing terminal event.
*arXiv preprint* arXiv:2605.25934.
[doi:10.48550/arXiv.2605.25934](https://doi.org/10.48550/arXiv.2605.25934)

Bellach, A., Kosorok, M.R., Rüschendorf, L. and Fine, J.P. (2019).
Weighted NPMLE for the subdistribution of a competing risk. *Journal of
the American Statistical Association*, 114(525), 259-270.
[doi:10.1080/01621459.2017.1401540](https://doi.org/10.1080/01621459.2017.1401540)

## Examples

``` r
 # \donttest{
  library(survival)
  data("bladder2", package = "survival")
#> Warning: data set ‘bladder2’ not found
  bladder2_prepped <- bladder_prep()

  fit <- wnpmle_fit(Surv(time, status) ~ treat + num + size,
                    data = bladder2_prepped, id = "id",
                    model = "log", r = 1)
  summary(fit)
#> 
#> Weighted NPMLE - Recurrent Events with Competing Terminal Event
#> Type       : recurrent 
#> Model      : LOG transformation ( r = 1 )
#> Subjects   : 86 
#> Events     : recurrent = 132   terminal = 22   censored = 64 
#> Log-lik    : -685.6581 
#> Convergence: relative convergence (4) 
#> 
#> Coefficients:
#>       Estimate     SE z value Pr(>|z|)
#> treat  -0.9916 0.4589  -2.161 0.030690
#> num     0.3540 0.1338   2.645 0.008166
#> size    0.0140 0.1423   0.098 0.921600
#> 
#> Cumulative baseline mean at time grid:
#>                 Lambda     SE
#> A(tau/4) = 14.8 0.5328 0.2952
#> A(tau/2) = 29.5 1.8252 1.0531
#> A(tau)   = 59   3.8781 2.3535

  # competing risks: liver transplant (event of interest) versus
  # death or withdrawal from the waiting list (competing events)
  tp <- survival::transplant
  tp <- tp[tp$futime > 0 & complete.cases(tp), ]
  tp$status <- ifelse(tp$event == "ltx", 1,
                      ifelse(tp$event == "censored", 0, 2))
  fit_fg <- wnpmle_fit(Surv(futime, status) ~ age + sex + abo, data = tp,
                       type = "cmprsk", model = "boxcox", rho = 1)  # Fine-Gray
  summary(fit_fg)
#> 
#> Weighted NPMLE - Competing Risks (subdistribution of event type 1)
#> Model      : BOXCOX transformation ( rho = 1 )
#> Subjects   : 793 
#> Events     : event of interest = 616   competing = 102   censored = 75 
#> Log-lik    : -4336.792 
#> Convergence: relative convergence (4) 
#> 
#> Coefficients:
#>       Estimate     SE z value  Pr(>|z|)
#> age    -0.0056 0.0041  -1.362 1.731e-01
#> sexf    0.0863 0.0836   1.032 3.018e-01
#> aboB   -0.3691 0.1369  -2.697 7.007e-03
#> aboAB  -0.1306 0.2175  -0.600 5.482e-01
#> aboO   -0.5305 0.0907  -5.849 4.960e-09
#> 
#> Cumulative baseline function at time grid:
#>                   Lambda     SE
#> A(tau/4) = 513.75 2.3793 0.5072
#> A(tau/2) = 1027.5 2.7713 0.5933
#> A(tau)   = 2055   2.8562 0.6141
# }
```
