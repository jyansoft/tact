# R package `tact`

The R package `tact` provides continuous-time structural failure-time models
(SFTMs) for treatment initiation. Its reusable method core is separate from
the transplant application layer, so the core can support treatment-initiation
analyses beyond transplantation.

## Method core

Subject-level data and a separate long update table are converted to start-stop
histories with `build_tvh()`. The builder carries each covariate value forward
between update times, giving a piecewise-constant history. Smooth time
functions such as `log(time)` therefore require an analyst-chosen
piecewise-constant approximation.

Time-varying nuisance Cox models are fit with `tvcoxph()`, which wraps
`survival::coxph()` and uses Breslow ties. The `sftm()` formula interface
specifies a vector-valued structural effect and separate treatment, censoring,
and outcome-regression designs. The continuous-time score framework follows
Yang, Pieper, and Cools (2020); the package's vector-valued/time-varying
effect-modifier extension and separate time-varying nuisance models are
project contributions.

## Transplant application

The transplant layer includes `artificial_censor()`,
`untreated_survival()`, and `rmst_benefit()`. The artificial-censoring step
accepts subject-specific administrative ends when they exist and also supports
studies without an administrative cutoff. Early random loss remains a separate
censoring mechanism. When random loss occurs, `untreated_survival()` requires
a full-history censoring model; when it does not occur, that model can be
omitted. Administrative ends and random loss can occur together or either
mechanism can be absent.

The IPCW calculation integrates the fitted censoring hazard along each
subject's observed covariate path. The profile-specific conditional residual
RMST contrast returned by `rmst_benefit()` is not an individual
counterfactual benefit.

## Validation status

The full SFTM estimator is **not validated**. Score and augmentation questions
remain open, 27 root cases are unresolved, multiple roots have been verified,
and no root-selection policy is justified. Numerical convergence does not
establish validation or root uniqueness. Do not present full-estimator results
as validated until these issues are reviewed and resolved. The component
checks do not validate the full estimator; see [SOURCE_MAP.md](SOURCE_MAP.md)
for the reviewed status and source disposition.

## Vignettes and dependencies

The `method-core` vignette introduces history construction, nuisance Cox
fitting, and the SFTM formula interface on simulated treatment-initiation
data. The `transplant-workflow` vignette demonstrates the transplant layer on
simulated data with random loss and subject-specific administrative ends. Both
are teaching examples, not estimator validation. Read them in R with
`vignette("method-core", package = "tact")` and
`vignette("transplant-workflow", package = "tact")`.

The `survival` package is `tact`'s only non-base runtime dependency. Neither
sibling repository is a runtime dependency. The package contains no
manuscripts, registry data, simulation output, or unrelated exploratory
scripts.

## Development commands

With R and the suggested development packages installed, use:

```sh
make document
make build
make check
make install
```
