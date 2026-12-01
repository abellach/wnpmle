# wnpmle

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/wnpmle)](https://CRAN.R-project.org/package=wnpmle)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/wnpmle)](https://CRAN.R-project.org/package=wnpmle)
<!-- badges: end -->

**Weighted NPMLE for Competing Risks and Recurrent Events with a Competing Terminal Event**

`wnpmle` implements weighted nonparametric maximum likelihood estimators
(wNPMLE) for time-to-event data with competing terminal events:

- **Competing risks** (`type = "cmprsk"`): regression for the cumulative
  incidence of the event of interest (Bellach, Kosorok, Rüschendorf and Fine, 2019).
- **Recurrent events with a competing terminal event** (`type = "recurrent"`):
  regression for the marginal rate of recurrent events in the presence of a
  competing terminal event such as death (Bellach and Kosorok, 2026).

Box–Cox and logarithmic transformation models allow non-proportional
covariate effects, with the Fine–Gray model (competing risks), the Ghosh–Lin
model (recurrent events) and the proportional odds models as special cases.
The transformation can be chosen with the Takeuchi criterion (TIC), and the
cumulative incidence and the marginal mean can be predicted directly for
specific sets of covariates, with pointwise confidence limits.

## Installation

```r
install.packages("wnpmle")
```

## Example: competing risks

Liver transplant waiting list (`survival::transplant`): transplant is the
event of interest; death and withdrawal are competing events.

```r
library(wnpmle)
library(survival)

tp <- survival::transplant
tp <- tp[tp$futime > 0 & complete.cases(tp), ]
tp$status <- ifelse(tp$event == "ltx", 1, ifelse(tp$event == "censored", 0, 2))

# Fine-Gray model (Box-Cox, rho = 1)
fit_fg <- wnpmle_fit(Surv(futime, status) ~ age + sex + abo, data = tp,
                     type = "cmprsk", model = "boxcox", rho = 1)

# Logarithmic model selected by TIC (see plot_tic())
fit_tp <- wnpmle_fit(Surv(futime, status) ~ age + sex + abo, data = tp,
                     type = "cmprsk", model = "log", r = 1.75)
summary(fit_tp)

# Individualized prediction: 50-year-old man with blood type A or O
newdat <- data.frame(age = 50, sex = factor("m", levels = levels(tp$sex)),
                     abo = factor(c("A", "O"), levels = levels(tp$abo)))
p_tp <- predict(fit_tp, newdata = newdat,
                times = seq(0, fit_tp$tau, length.out = 500))
plot(p_tp, xscale = 365.25, xlab = "Years on the waiting list")
```

## Example: recurrent events with a competing terminal event

Bladder cancer recurrences (`survival::bladder1`), with death as the
competing terminal event.

```r
bdata <- bladder_prep()
fit_bladder <- wnpmle_fit(Surv(time, status) ~ treat + num + size,
                          data = bdata, id = "id",
                          model = "boxcox", rho = 1, tau = 59)   # Ghosh-Lin
summary(fit_bladder)
```

Status codes: `0` censored, `1` recurrent event (or event of interest for
`type = "cmprsk"`), `2` terminal event (or competing event).

## Documentation

The vignette (*Get started*) covers both settings in detail, including the
choice of the transformation with TIC, standard errors and prediction:
<https://abellach.github.io/wnpmle/>

## Citation

Please cite the methods via `citation("wnpmle")`:

Bellach, A., Kosorok, M.R., Rüschendorf, L. and Fine, J.P. (2019). Weighted
NPMLE for the subdistribution of a competing risk. *Journal of the American
Statistical Association*, 114(525), 259–270.
[doi:10.1080/01621459.2017.1401540](https://doi.org/10.1080/01621459.2017.1401540)

Bellach, A. and Kosorok, M.R. (2026). Pseudo-likelihood regression for the
marginal rate of recurrent events with a competing terminal event.
*arXiv preprint* [arXiv:2605.25934](https://arxiv.org/abs/2605.25934)

## License

GPL (>= 3)
