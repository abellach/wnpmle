# wnpmle: Weighted NPMLE for the Subdistribution of a Competing Risk and the Marginal Rate of Recurrent Events with a Competing Terminal Event

Implements the weighted nonparametric maximum likelihood estimator
(wNPMLE) for the subdistribution of a competing risk (`type = "cmprsk"`)
and for the marginal rate of recurrent events in the presence of a
competing terminal event (`type = "recurrent"`). Two semiparametric
transformation models are provided: the Box-Cox transformation model and
the logarithmic transformation model. Both use automatic differentiation
via TMB for efficient and exact gradient computation.

## Details

The main user-facing function is
[`wnpmle_fit`](https://abellach.github.io/wnpmle/reference/wnpmle_fit.md).

## References

Bellach, A. and Kosorok, M.R. (2026). Pseudo-likelihood regression for
the marginal rate of recurrent events with a competing terminal event.
*arXiv preprint* arXiv:2605.25934.
[doi:10.48550/arXiv.2605.25934](https://doi.org/10.48550/arXiv.2605.25934)

Bellach, A., Kosorok, M.R., Rüschendorf, L. and Fine, J.P. (2019).
Weighted NPMLE for the subdistribution of a competing risk. *Journal of
the American Statistical Association*, 114(525), 259-270.
[doi:10.1080/01621459.2017.1401540](https://doi.org/10.1080/01621459.2017.1401540)

## See also

Useful links:

- <https://github.com/abellach/wnpmle>

- Report bugs at <https://github.com/abellach/wnpmle/issues>

## Author

**Maintainer**: Anna Bellach <abellach.biostat@gmail.com>
