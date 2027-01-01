#' tact: Time-Varying Structural Failure-Time Models
#'
#' The package is organized into a reusable continuous-time SFTM core and a
#' separate transplant application layer. The agreed API includes
#' \code{build_tvh()}, \code{sftm()}, and
#' \code{profile_rmst_benefit()}, which will be added as their definitions
#' and statistical review are completed.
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
