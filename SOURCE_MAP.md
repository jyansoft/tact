# tact source map and package API

Status: reviewed source map for the tact package. The package adapts the
owner-authored sibling implementation with the owner's authorization; the
sibling repositories remain read-only and are not runtime dependencies.

## Agreed package and API decisions

- Package name: lowercase `tact`.
- The reusable core is for continuous-time structural failure-time estimation
  with treatment initiation; it is not transplant-only. Transplant estimands
  and workflows belong in a separate layer.
- Name the core estimator `sftm()`; omit a `fit_` prefix.
- Name the time-varying history constructor `build_tvh()` (`tvh` means
  time-varying history).
- Use separate fitted objects for artificial censoring, untreated survival,
  and profile benefit. The exported package name for the profile-specific
  conditional residual RMST contrast is `rmst_benefit()`:
  `artificial_censor(history, sftm_fit, administrative = NULL)`,
  `untreated_survival(pseudo, covariates, formula)`, and
  `rmst_benefit(sftm_fit, untreated_fit, profiles, t0, horizon)`.
- These decisions do not settle the estimator score, augmentation target, or
  root-selection policy. The full estimator remains unvalidated until those
  statistical and numerical questions are resolved.

## 1. Proposed feature map

| tact feature | Current source | Equations / manuscript description | Assessment |
|---|---|---|---|
| Continuous-time structural transformation | `../lungTransplant/R/sftm_transform.R`, `transform_sftm_time()` | Lung manuscript Eq. (1), `main.tex` lines 229–249; review manuscript Eq. `eq:sftm` around lines 1157–1167. Integrates `exp{eta(t) A(t)}` over start-stop intervals. | Yang, Pieper, and Cools (2020) framework; tact implementation should support a vector effect design and piecewise-constant effect histories. |
| Treatment-initiation nuisance Cox model | `../lungTransplant/R/tvcoxph.R`; risk-history construction in `data_interface.R` and `sftm_general_estimator.R` | Lung supplement `eq: cox_hazard_v`, `eq: martingale`, and `eq:psi_est`; supplement explains initiation risk ends at initiation, failure, or censoring. | Cox regression and counting-process setup are established tools. Applying the Yang score to an absorbing treatment-initiation process is existing methodology, not a new general SFTM. |
| Censoring nuisance Cox model | `tvcoxph.R`; separate history construction in `sftm_general_estimator.R` | Lung supplement `eq: K_c`, `eq: cox_hazard_c`, and `eq:psi_est`. The censoring risk history continues through treatment initiation and updates treatment status. | Existing IPCW approach and Cox software. tact needs independent tests of risk-set conventions and left-limit `G_C(T-)`. |
| Vector-valued structural effects and time-varying modifiers | `sftm_general_estimator.R`: `prepare_sftm_score()`, `fit_sftm_gestimation()`; `sftm_transform.R` | Lung manuscript Eq. (1), `eta_i(t)` at lines 236–240; supplement Eq. `eq:est` / `eq:psi_est` and local Jacobian condition. Review manuscript Eq. `eq:sftm_es` gives the score class. | The continuous-time base score comes from Yang et al. The source manuscript’s generalized vector-valued and longitudinal effect-modifier implementation is a tact contribution. Its validity is unresolved; the baseline weighted-rank uniqueness result does not automatically extend to time-varying modifiers. |
| Conditional transformed-time mean augmentation | `sftm_general_estimator.R`; scalar/baseline special case in `yang2020_estimator.R` | Lung supplement Eq. `eq:est`; description says the score is doubly robust under specified conditions. | Doubly robust score class is from Yang et al. The exact augmentation target, regression weighting/response choice, and implementation must be reconciled to the paper supplement before claiming that property. |
| Profile-specific conditional residual RMST benefit | `artificial_censor_rmst.R` and `independent/weibull_benefit_point_simulation.R` | Lung manuscript lines 289–399: transformed administrative censoring lower envelope, untreated survival, then `delta_i(tau;t0) = rRMST_i^(1) - rRMST_i^(0)` at lines 345–399. The independent point simulation fits the random-censoring model on full start-stop histories and applies IPCW to a transformed-time landmark Cox model. | This transplant decision-time estimand and workflow are a project contribution. It is a profile-level conditional contrast, not an individual counterfactual benefit. Administrative ends and random loss are independent mechanisms: either may be absent, and both may occur. Current package workflow retains the absorbing-initiation and within-person constant-effect restrictions. Its IPCW integrates time-varying censoring predictors over their observed paths. |
| Subject bootstrap | `bootstrap.R` | Lung manuscript interval discussion and bootstrap results; no new identifying equation. | Standard inference workflow. It must preserve fit failures and root ambiguity rather than hide them. |
| Transplant data and estimands | `data_interface.R`; transplant manuscript sections on listing, offers, eligibility and strategy | Review manuscript `Defining transplant survival benefit` and target trial table; lung manuscript Introduction and benefit section. | Application layer only. Keep transplant assumptions, offer/eligibility rules, and registry workflows out of the reusable core. |
| Scalar comparator | `yang2020_estimator.R`, `yang2020_authors_comparison.R`; external `contTimeCausal::ctSFTM()` | Yang et al. (2020); lung `R/README.md`, “Method references and implementation status.” | Comparator for selected scalar cases. Its pooled-time interface and nuisance model do not cover tact’s full time-varying nuisance/effect design. Do not wrap it as the core implementation. |

The source descriptions to read alongside code are `../lungTransplant/R/README.md`,
`../lungTransplant/HANDOFF.md`, `../lungTransplant/R/validation_plan.md`,
`../lungTransplant/R/numerical_audit.md`, and `../lungTransplant/R/review/score_identification.md`.
The primary manuscript locations are `../lungTransplant/manuscript/main.tex`
(Structural Failure-Time Model, benefit estimation, and Supplementary Estimation
details) and `../transplantReview/manuscript/main.tex` (Sections “Defining
transplant survival benefit” and “Observational structural failure time
models”).

## 2. Method provenance and code disposition

### Existing methods / software

- The distributional continuous-time SFTM, treatment-process g-estimation,
  censoring-weighted score, and double-robustness argument are based on Yang,
  Pieper, and Cools (2020), *Semiparametric estimation of structural failure
  time models in continuous-time processes*, *Biometrika* 107(1), 123–136.
- Cox proportional hazards fitting, start-stop survival data, and Breslow
  baseline hazard estimation are standard methods implemented by R package
  `survival` (`coxph`, `basehaz`, `tmerge`, and related routines).
- Restricted mean survival time, artificial censoring, bootstrap intervals,
  and root-solving algorithms are existing methods; their combination and
  target-specific choices still need explicit derivations and validation.
- `contTimeCausal` is an author-released implementation useful for scalar
  comparison. The lung repository documents differences from the simulation
  specification, including its censoring model’s covariate inputs. It is not
  a drop-in implementation of tact’s full estimator.

### tact contributions represented in the source manuscripts

- A reusable initiation SFTM estimator with a vector structural coefficient,
  time-varying effect modifiers, and separate time-varying covariate histories
  for both nuisance Cox models.
- Transplant-specific decision-time and eligibility estimands, and mapping the
  fitted structural transformation to profile-specific conditional residual
  RMST benefit.
- The application data workflow and examples. These belong in a separate
  transplant layer and must not become runtime dependencies on sibling repos.

### Reuse or adapt after review

- Adapt the design of `tvcoxph.R` and its interval/prediction conventions;
  depend on `survival` rather than copying its internals.
- Re-derive and independently reimplement public behavior from
  `sftm_transform.R`, `data_interface.R`, `sftm_general_estimator.R`, and
  `artificial_censor_rmst.R` inside tact. On 2027-01-01, the repository owner
  confirmed ownership of both sibling repositories and authorized TACT to
  reuse their code. Preserve provenance, focused tests, and the validation
  caveats below when packaging or adapting those components.
- Treat `yang2020_estimator.R` as a scalar/special-case cross-check, not the
  general engine. Keep `bootstrap.R` out of the minimum estimator API until
  root policy and failed replicate handling are specified.
- Do not bring across the many audit, simulation, generated, validation
  snapshot, manuscript, or registry-data files. They are not runtime package
  components.

## 3. Validation status and unresolved issues

The reusable `tvcoxph()` module has substantial regression and statistical
checks. The validation plan reports successful history checks, cross-package
fixed-data comparisons, known-hazard simulations, and full-setting Cox
recovery. Those checks validate nuisance fitting components, not the full SFTM
estimator.

The general estimator is **not validated**. The current evidence in
`R/numerical_audit.md` includes:

- In an `n=1000` baseline-effect simulation, 35 of 1,500 original fits failed
  the prescribed score-residual criterion; 8 of those failures have verified
  finite roots at extreme coefficients, while 27 remain unresolved. This
  means failures are not all evidence of absent roots, and a root is not
  automatically the estimand when multiple roots exist.
- Multiple distinct finite roots are verified in three previously successful
  datasets. There is no justified root-selection rule. Small changes in
  starting values recovered the known branches in those selected cases but do
  not resolve the failures or establish global uniqueness.
- Solver comparisons (`rootSolve`, `nleqslv`, damped Newton/BFGS) have not
  resolved the 27 cases. Some endpoints are extremely ill-conditioned and
  have nonzero score residuals. A least-squares minimizer is not a root unless
  the original score tolerance is met.
- An analytic audit found a region with infinite second moment for the raw
  IPCW weights under the original calibrated generator. It does not establish
  infinite variance of the full score or explain specific failures, but it
  requires a full-score moment/influence analysis. A separate bounded
  benchmark is a controlled design, not proof of estimator correctness.
- The average-score centering question, negative-setting `x2` bias, score and
  augmentation derivation, the 27 unresolved root geometries, and the
  selection behavior for multiple roots all remain open. The Yang augmentation
  written in the supplement and the forms used in analysis code also need a
  definitive reconciliation.

Before describing full-estimator validation, the project should settle the
estimating equation and target conditional mean, verify score centering at
known truth across the intended nuisance configurations, specify and justify
root existence/selection and failure behavior, and complete simulation
calibration with failed fits retained in the denominator. Time-varying effect
modifiers additionally need direct score/Jacobian identification checks.

## 4. Licensing and citation

- Neither sibling repository exposes a package `DESCRIPTION` or repository
  `LICENSE` / `COPYING` file in the inspected project roots, and candidate R
  files contain no separate reuse license. The repository owner has confirmed
  ownership of both projects and expressly authorized TACT code reuse
  (2027-01-01). This owner authorization resolves the sibling-code reuse
  question for this project.
- The public `shuyang-stat/contTimeCausal` repository page exposes no `LICENSE`
  file among its listed top-level files. Public availability is not a license
  to copy code. Use it only as an independently installed comparator unless
  the authors provide a license or permission. If tact documents comparison,
  cite the package repository and Yang et al. (2020); if it uses any code, first
  resolve licensing and preserve the required notices.
- Cite Yang, S., Pieper, K., and Cools, F. (2020), “Semiparametric estimation
  of structural failure time models in continuous-time processes,”
  *Biometrika*, 107(1), 123–136, DOI `10.1093/biomet/asz057`, for the SFTM and
  score framework. Cite the relevant causal and transplant sources for each
  application estimand rather than attributing them all to the package.
- Declare `survival` as an R dependency and cite R and `survival` in papers and
  reproducibility materials as appropriate. Check current package license
  metadata and citation instructions when preparing tact’s `DESCRIPTION`,
  `LICENSE`, `CITATION`, and release documentation.

## 5. Proposed minimal API and repository structure

The API below is a proposal for review, not implementation. Use formula-based
interfaces for model specification but keep histories explicit and inspectable.

```r
build_tvh(data, id, time, event, treatment_time,
                   covariate_history = NULL, covariate_times = NULL)

sftm(history,
         effect = ~ modifier_a + modifier_b + modifier_c,
         treatment_model = Surv(tstart, tstop, switch) ~ baseline_a + marker_a + marker_b,
         censoring_model = Surv(tstart, tstop, censored) ~ baseline_a + marker_a + marker_b + treatment,
         outcome_model = ~ baseline_a + marker_a + marker_b,
         instrument = "simple",
         control = sftm_control(...))

artificial_censor(history, sftm_fit, administrative = NULL)
untreated_survival(
  pseudo,
  formula = Surv(u_start, u_stop, pseudo_event) ~ profile_covariates,
  censoring_model = Surv(tstart, tstop, random_censor) ~ censoring_history,
  landmark = t0
)
rmst_benefit(sftm_fit, untreated_fit, profiles, t0, horizon)
```

Core return object should retain coefficient vector, evaluated score and
residual norm, convergence status, nuisance fits, effect design, root trace,
and warnings. A nonconverged or nonunique root must be visible in the result;
uncertainty methods should not silently discard it. The effect design should
allow a user-provided model matrix so vector-valued modifiers are not limited
to baseline main effects. The nuisance models must accept time-varying
predictors independently of the effect design.

Keep the transplant interface as wrappers that define listing/offer clocks,
initiation and eligibility rules, transplant profiles, and transplant-specific
benefit summaries. Do not build registry assumptions into the core API.

Suggested layout:

```text
tact/
  DESCRIPTION, NAMESPACE, LICENSE, CITATION
  Makefile              # document, build, check, install targets
  R/
    history.R             # validated explicit start-stop history interface
    nuisance_cox.R        # shared time-varying Cox fitting/prediction
    transform.R           # continuous-time SFTM transform
    score.R               # score and Jacobian, after derivation review
    fit.R                 # solver diagnostics and root policy
    survival.R            # untreated survival and generic RMST primitives
    bootstrap.R           # only after inference/root policy is settled
    transplant/           # transplant-specific estimands and workflows
  man/
  vignettes/
    method-core.Rmd
    transplant-workflow.Rmd
  tests/                  # independent derivations, root cases, score checks
  inst/extdata/           # only distributable synthetic teaching examples
```

For the Makefile, follow the concise `fgof` pattern: provide `document`,
`build`, `check`, and `install` targets; have `check` build the source tarball
and run `R CMD check --as-cran` on it. Keep larger workflows out of the
Makefile unless the package needs them. `splines2` has additional targets for
its compiled interface, vignette previews, and reverse-dependency checks;
those serve its broader maintenance needs.

Review gate: agree on (1) the score and augmentation target, (2) a defensible
root policy and status contract, and (3) the estimand/API boundary between core
and transplant layer. Sibling-repository code reuse is authorized by the
repository owner. The full SFTM estimator implementation and validation remain
incomplete in tact.
