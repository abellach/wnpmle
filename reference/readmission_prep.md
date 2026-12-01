# Prepare the colorectal cancer readmission data for wnpmle analysis

Reads the hospital readmission data of 403 colorectal cancer patients
(Gonzalez et al., 2005), shipped with wnpmle as a copy of the
`readmission` data from the frailtypack package, and converts them to
the format used by
[`wnpmle_fit`](https://abellach.github.io/wnpmle/reference/wnpmle_fit.md):
one row per readmission (status 1), plus a final row for death (status
2) or censoring (status 0) unless the follow-up of a surviving patient
ends with a readmission.

## Usage

``` r
readmission_prep(tau = NULL)
```

## Source

Copy of the `readmission` data from the frailtypack package (Rondeau et
al.; GPL (\>= 2)).

## Arguments

- tau:

  Optional end of follow-up (days). If given, readmissions after `tau`
  are removed and patients still under observation at `tau` (including
  deaths after `tau`) are censored at `tau`. Default `NULL`: full
  follow-up.

## Value

A data frame with columns:

- id:

  Patient identifier.

- time:

  Days since surgery of the readmission, death or censoring.

- status:

  0 = censored, 1 = readmission (recurrent event), 2 = death (terminal
  event).

- chemo:

  Chemotherapy: factor with levels `"NonTreated"`, `"Treated"`.

- sex:

  Factor with levels `"Male"`, `"Female"`.

- dukes:

  Dukes' tumour stage: factor with levels `"A-B"`, `"C"`, `"D"`.

- charlson:

  Charlson comorbidity index at baseline: factor with levels `"0"`,
  `"1-2"`, `"3"`.

## Details

The data contain 403 patients with 458 readmissions and 109 deaths. All
covariates are taken at baseline (the first record of each patient), as
required by the marginal rate model with external covariates; the
Charlson index recorded later in follow-up is not used. This is the data
set analysed in Bellach and Kosorok (2026).

## References

Gonzalez, J.R., Fernandez, E., Moreno, V., Ribes, J., Peris, M.,
Navarro, M., Cambray, M. and Borras, J.M. (2005). Sex differences in
hospital readmission among colorectal cancer patients. *Journal of
Epidemiology and Community Health*, 59(6), 506-511.
[doi:10.1136/jech.2004.028902](https://doi.org/10.1136/jech.2004.028902)

## Examples

``` r
rdata <- readmission_prep()
head(rdata)
#>   id time status      chemo    sex dukes charlson
#> 1  1   24      1    Treated Female     D        3
#> 2  1  457      1    Treated Female     D        3
#> 3  1 1037      0    Treated Female     D        3
#> 4  2  489      1 NonTreated   Male     C        0
#> 5  2 1182      0 NonTreated   Male     C        0
#> 6  3   15      1 NonTreated   Male     C        3
table(rdata$status)
#> 
#>   0   1   2 
#> 294 458 109 
table(readmission_prep(tau = 1460)$status)
#> 
#>   0   1   2 
#> 296 447 107 
```
