## Submission of wnpmle 0.2.0

This update adds competing risks (type = "cmprsk"; Bellach, Kosorok,
Rueschendorf and Fine, 2019, JASA), Takeuchi's information criterion (TIC())
and plot_tic(), and compiles the TMB models at installation instead of at the
first call (check time is now much shorter than for 0.1.3).

## Test environments
* local Windows 11, R 4.4
* win-builder, R-devel

## R CMD check results
0 errors | 0 warnings | 1 note

* Possibly misspelled words in DESCRIPTION: "Subdistribution",
  "subdistribution" and "Takeuchi's" are technical terms
  (Takeuchi's information criterion).

The installed size is about 13 MB, almost entirely the compiled TMB
templates (libs), as is usual for packages based on TMB.

