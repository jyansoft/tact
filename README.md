# tact

`tact` is the home for an independently developed R package for continuous-time
structural failure-time models (SFTMs) with treatment initiation. The reusable
method core is intended to work beyond transplantation. Transplant estimands
and workflows will live in a separate application layer.

## Development status

This repository currently contains the package scaffold only. The agreed
interfaces are `build_tvh()` for time-varying histories, `sftm()` for the core
estimator, and `profile_rmst_benefit(fit, profiles, t0, horizon)` for the
transplant-specific profile-level conditional residual RMST contrast. These
functions are not implemented yet. The transplant contrast is defined for a
profile and is not an individual counterfactual benefit.

The continuous-time score framework is based on Yang, Pieper, and Cools
(2020). The vector-valued/time-varying effect-modifier extension and separate
time-varying nuisance Cox models are project contributions. The full estimator
is not validated: score and augmentation questions remain open, 27 root cases
remain unresolved, multiple roots have been verified, and there is no justified
root-selection policy. See `SOURCE_MAP.md` for the reviewed status and source
disposition. Do not present full-estimator results as validated.

`survival` is the only runtime dependency declared for the planned Cox and
counting-process interfaces. Neither sibling repository is a runtime
dependency. No manuscript, registry data, simulation outputs, or exploratory
scripts are part of this package scaffold.

## Development commands

With R and the suggested development packages installed:

```sh
make document
make build
make check
make install
```

Focused tests will be added alongside reviewed, independently implemented
components. The current test harness verifies package identity only; it does
not validate any statistical estimator.
