#' tact: Time-Varying Structural Failure-Time Models
#'
#' The package is organized into a reusable continuous-time SFTM core and a
#' separate transplant application layer. [build_tvh()] constructs
#' piecewise-constant histories from subject-level data and a separate long
#' update table. [tvcoxph()] fits counting-process nuisance Cox models using
#' [survival::coxph()]. [sftm()] wraps the current SFTM implementation under a
#' formula interface, but the full estimator remains unvalidated. The
#' transplant workflow uses [artificial_censor()], [untreated_survival()], and
#' [rmst_benefit()] as a separate layer over the reusable core.
#'
#' The SFTM score framework follows Yang, Pieper, and Cools (2020). The
#' vector-valued effects and time-varying effect-modifier extension, separate
#' time-varying nuisance Cox models, and transplant profile-level conditional
#' residual RMST contrast are project contributions. The transplant contrast
#' is profile-level and conditional; it is not an individual counterfactual
#' benefit.
#'
#' The full estimator is not validated. The source review documents unresolved
#' score and augmentation questions, 27 unresolved root cases, verified
#' multiple roots, and no justified root-selection policy. Package estimates
#' must not be described as validated until these issues and the time-varying
#' effect-modifier identification checks are resolved.
#'
#' @references
#' Yang, S., Pieper, K., and Cools, F. (2020). Semiparametric estimation of
#' structural failure time models in continuous-time processes.
#' *Biometrika*, 107(1), 123--136. doi:10.1093/biomet/asz057.
#'
#' @keywords internal
"_PACKAGE"

utils::globalVariables(c(
  ".tvh_event_status", ".tvh_switch_event", ".tvh_switch_value",
  ".tvh_time", "case_weight", "tdc"
))
