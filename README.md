# tact

`tact` is the home for an R package for continuous-time structural failure-time
models (SFTMs) with treatment initiation. The reusable
method core is intended to work beyond transplantation. Transplant estimands
and workflows will live in a separate application layer.

## Development status

`build_tvh()` constructs histories from subject-level data and a separate long
update table. `tvcoxph()` fits the nuisance Cox models on supplied start-stop
histories. An internal SFTM time-transform helper computes the exact
piecewise-constant interval transform. The `sftm()` formula interface wraps the
current estimator implementation and records numerical convergence separately
from validation status; the full estimator remains unvalidated. The
transplant workflow is exposed as `artificial_censor()`,
`untreated_survival()`, and `rmst_benefit()`. The latter accepts separate SFTM
and untreated-survival fits. Early random loss can remain a censoring endpoint;
`untreated_survival()` can estimate full-history censoring IPCW for a
transformed-time landmark Cox fit, with administrative censoring treated as a
separate mechanism. `artificial_censor()` accepts administrative ends when the
study has them and supports studies with no administrative cutoff. The
administrative ends and the random-censoring model are independent: pass
`administrative = NULL` when there is no administrative cutoff, and leave
`censoring_model = NULL` when there is no random loss. If random loss occurs,
the full-history censoring model is required, whether or not administrative
ends are also supplied. IPCW integrates time-varying censoring hazards over the
observed covariate path. The transplant contrast is defined for a profile and
is not an individual counterfactual benefit.

The continuous-time score framework is based on Yang, Pieper, and Cools
(2020). The vector-valued/time-varying effect-modifier extension and separate
time-varying nuisance Cox models are project contributions. The full estimator
is not validated: score and augmentation questions remain open, 27 root cases
remain unresolved, multiple roots have been verified, and there is no justified
root-selection policy. See `SOURCE_MAP.md` for the reviewed status and source
disposition. Do not present full-estimator results as validated.

`survival` is the only runtime dependency. Neither sibling repository is a
runtime dependency. No manuscript, registry data, simulation outputs, or
exploratory scripts are part of this package.

`build_tvh()` carries covariate measurements forward between update times, so
it represents piecewise-constant covariate paths. It does not evaluate smooth
time functions such as `log(time)` exactly.

The `method-core` vignette introduces history construction, nuisance Cox
fitting, and the SFTM formula interface on simulated treatment-initiation
data. The `transplant-workflow` vignette demonstrates the transplant
application layer on simulated data. Both are teaching examples, not
validation of the full SFTM estimator. Read them in R with
`vignette("method-core", package = "tact")` and
`vignette("transplant-workflow", package = "tact")`.

## Development commands

With R and the suggested development packages installed:

```sh
make document
make build
make check
make install
```

Focused tests cover hand-specified `build_tvh()` intervals, carry-forward
behavior, treatment and terminal ties, custom column names, invalid inputs,
hand-calculable Cox hazard increments, the interval transform, formula
interface construction, and the transplant workflow. They do not validate the
full SFTM estimator.
