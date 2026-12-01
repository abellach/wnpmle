# Prepare bladder cancer data for wnpmle analysis

Prepares the `bladder1` dataset from the survival package for use with
[`wnpmle_fit`](https://abellach.github.io/wnpmle/reference/wnpmle_fit.md).
Subjects randomised to pyridoxine are excluded (only placebo and
thiotepa arms are retained). Status codes are recoded to 0 (censored), 1
(recurrent tumour), 2 (terminal/dropout), and event times beyond `tau`
are truncated to `tau`.

## Usage

``` r
bladder_prep(tau = 59)
```

## Arguments

- tau:

  Follow-up truncation time (default: 59 months). Event times beyond
  `tau` are set to `tau`.

## Value

A data frame with columns:

- id:

  Subject identifier (integer).

- status:

  Event status: 0 = censored, 1 = recurrent event, 2 = terminal event.

- status0:

  Indicator: 1 if censored.

- status1:

  Indicator: 1 if recurrent event.

- status2:

  Indicator: 1 if terminal event.

- time:

  Event time (months).

- treat:

  Treatment indicator: 1 = thiotepa, 0 = placebo.

- num:

  Initial number of tumours.

- size:

  Initial tumour size (cm).

## Details

The bladder cancer trial (Veterans Administration Cooperative Urological
Research Group) randomised patients to placebo, pyridoxine, or thiotepa.
Only the placebo and thiotepa arms are used here (pyridoxine arm
excluded). Subjects with event times equal to `tau` and status 0 have
their times truncated to `tau`, consistent with administrative
censoring.

## References

Byar, D.P. (1980). The Veterans Administration study of chemoprophylaxis
for recurrent stage I bladder tumors. In *Bladder Tumors and Other
Topics in Urological Oncology*, 363-370. Plenum, New York.

## Examples

``` r
bdata <- bladder_prep(tau = 59)
head(bdata)
#>   id status status0 status1 status2 time treat num size dimind
#> 1  1      2       0       0       1    0     0   1    1      1
#> 2  2      2       0       0       1    1     0   1    3      1
#> 3  3      0       1       0       0    4     0   2    1      1
#> 4  4      0       1       0       0    7     0   1    1      1
#> 5  5      2       0       0       1   10     0   5    1      1
#> 6  6      1       0       1       0    6     0   4    1      0
table(bdata$status)
#> 
#>   0   1   2 
#>  64 132  22 
```
