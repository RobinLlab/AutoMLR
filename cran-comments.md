## R CMD check results

Checked locally on macOS with R 4.3.3.

This resubmission addresses the 2026-05-19 CRAN incoming pretest failure. The
Windows and Debian pretests both failed in the same testthat case,
`extreme_surv_screen runs apparent top-N and seed search`, because that test
used optional `glmnet` penalized Cox variants on a very small `survival::lung`
subset; on R-devel incoming machines these variants produced no eligible
apparent-screen combinations. The regression test now uses a deterministic
synthetic survival fixture and the base `survival`-backed `stepwise_cox`
backend, keeping the intended function coverage while avoiding optional
backend-specific numerical instability.

Additional user-facing fixes in this resubmission:

- Single-cohort reports no longer duplicate identical `Overall` and cohort-name
  panels. A single named cohort is now labelled with its real cohort name; a
  literal `All` cohort is shown as `Overall`; multi-cohort reports still show
  `Overall` plus each cohort.
- Survival, binary, continuous, and ordinal publication figures now compute
  margins, label sizes, point sizes, and several legend positions from the
  data being plotted to reduce clipping and overlap.
- The binary decision-curve analysis figure now uses a data-aware threshold
  grid and y-axis range so valid positive model net-benefit curves are not
  visually flattened by high-threshold negative treat-all values.
- The 2026-05-24 figure feedback was answered in a point-by-point response
  letter kept in the source checkout under `responses/`; that directory is
  excluded from the CRAN source package.
- The `DESCRIPTION` wording was tightened to avoid unnecessary acronym
  parentheticals while retaining the full method names.
- The 2026-05-27 figure feedback was also addressed: binary and survival
  combination benchmark matrices now have data-aware widths and right-side model
  coordinates; continuous and ordinal ranking axes use vertical numeric labels;
  survival Kaplan-Meier panels reserve more space for number-at-risk tables;
  survival decision-curve legends render below the plot; and extreme-screening
  audit figures use wrapped labels, clearer legends, semi-transparent points,
  and numeric bar labels.
- The 2026-06-03 figure feedback was addressed: binary and survival combination
  benchmark matrices use shorter two-line titles to avoid base-graphics title
  clipping; the extreme-screening seed-validation distribution is now drawn as
  horizontal boxplots with wrapped y-axis model labels; the top seed-search rows
  plot uses manually drawn local-scale bars instead of `barplot()`, avoiding the
  zero-baseline bar overlap with the left label region. README, tutorial,
  parameter defaults, and the extreme-screening summary report now explain how
  dense figure labels relate to complete CSV audit tables.

`R CMD build AutoMLR` followed by
`R CMD check AutoMLR_1.0.0.tar.gz --no-manual`
completed with `Status: OK`.

`R CMD check AutoMLR_1.0.0.tar.gz --as-cran --no-manual`
completed with `Status: 2 NOTEs` in this local environment:

- CRAN incoming feasibility reports `New submission`. The same incoming check
  also reported DOI validation errors caused by local libcurl/TLS connection
  failures while checking the DESCRIPTION references; the DOI strings are
  unchanged and use CRAN-compatible `<doi:...>` formatting.
- Future file timestamp could not be verified by the local checker.

Running without `--no-manual` on this machine reaches the PDF manual step but
cannot complete because `pdflatex` is not installed locally.

## Optional non-CRAN functionality

The CoxBoost algorithm is optional. It is enabled only when the suggested
`CoxBoost` package is installed and is used conditionally, not as a strong
dependency.

Heavyweight model engines (`glmnet`, `gbm`, `randomForestSRC`, `plsRcox`,
`superpc`, `survivalsvm`, `quadprog`, `CoxBoost`, and `timeROC`) are listed in
`Suggests` and checked at run time. Missing suggested backends skip only the
affected model variants or optional diagnostics; they do not block package
installation.
