#' Configure the current SFTM solver
#'
#' Creates the control settings used by [sftm()]. The current solver uses one
#' starting value and does not assess whether the returned root is unique.
#'
#' @param initial Optional finite starting coefficient vector. When `NULL`, a
#'   zero vector is used. Its length must match the effect design.
#' @param root_tol Maximum absolute score residual required for numerical
#'   convergence.
#' @param instrument Either `"simple"` or `"optimal"`.
#' @param estimate_outcome_model Whether to fit the conditional transformed
#'   outcome regression used by the current augmented score implementation.
#' @param outcome_regression One of `"weighted_least_squares"` or
#'   `"inverse_weighted_response"`. The augmentation target remains under
#'   statistical review.
#' @param score_engine One of `"cached_linear"` or `"direct"`.
#'
#' @return An object of class `tact_sftm_control`.
#'
#' @examples
#' sftm_control(root_tol = 1e-7, instrument = "simple")
#'
#' @export
sftm_control <- function(initial = NULL,
                         root_tol = 1e-7,
                         instrument = c("simple", "optimal"),
                         estimate_outcome_model = TRUE,
                         outcome_regression = c("weighted_least_squares",
                                                "inverse_weighted_response"),
                         score_engine = c("cached_linear", "direct")) {
  instrument <- match.arg(instrument)
  outcome_regression <- match.arg(outcome_regression)
  score_engine <- match.arg(score_engine)
  if (!is.null(initial) &&
      (!is.numeric(initial) || any(!is.finite(initial)))) {
    stop("initial must be NULL or a finite numeric vector.", call. = FALSE)
  }
  if (length(root_tol) != 1L || !is.numeric(root_tol) ||
      !is.finite(root_tol) || root_tol <= 0) {
    stop("root_tol must be one finite positive number.", call. = FALSE)
  }
  if (!is.logical(estimate_outcome_model) || length(estimate_outcome_model) != 1L ||
      is.na(estimate_outcome_model)) {
    stop("estimate_outcome_model must be TRUE or FALSE.", call. = FALSE)
  }
  structure(list(
    initial = initial,
    root_tol = root_tol,
    instrument = instrument,
    estimate_outcome_model = estimate_outcome_model,
    outcome_regression = outcome_regression,
    score_engine = score_engine
  ), class = "tact_sftm_control")
}

#' Fit the current continuous-time SFTM implementation
#'
#' Fits the project implementation of a continuous-time structural failure-time
#' model with time-varying effect modifiers. The continuous-time score framework
#' follows Yang, Pieper, and Cools (2020). This package implementation adds a
#' vector-valued effect design and separate treatment and censoring nuisance Cox
#' models.
#'
#' **The full estimator is not validated.** Its score and augmentation target
#' remain under review; the current evidence includes 27 unresolved root cases
#' and verified multiple roots without a justified root-selection policy. A
#' numerically converged fit is not evidence that the estimator is validated or
#' that the selected root is unique. The returned object records this status.
#'
#' Formula terms are evaluated at the rows of `history`; each resulting design
#' value is therefore held constant over that start-stop interval. Separate
#' formulas allow the effect, treatment, censoring, and outcome-regression
#' designs to use different columns and transformations. Treatment and
#' censoring formula responses must be counting-process `Surv(tstart, tstop,
#' event)` calls. Their response event names are descriptive; risk events are
#' constructed from the supplied history using the current initiation and
#' terminal-event conventions.
#'
#' @param history A `build_tvh()` result with `id`, `tstart`, `tstop`, `event`,
#'   `switch_event`, and `treatment` columns.
#' @param effect A one-sided formula for the SFTM effect design. The formula
#'   must include an intercept. Its terms may use baseline or piecewise-constant
#'   time-varying covariates from `history`.
#' @param treatment_model A counting-process formula for treatment initiation,
#'   for example `survival::Surv(tstart, tstop, switch_event) ~ x + z`. Its
#'   right-hand side specifies nuisance predictors.
#' @param censoring_model A counting-process formula for censoring, for example
#'   `survival::Surv(tstart, tstop, censored) ~ x + treatment`. Its right-hand
#'   side specifies censoring predictors. The current code constructs the
#'   censoring event and risk history from `event`, `switch_event`, and
#'   `treatment`.
#' @param outcome_model A one-sided formula for the conditional transformed-time
#'   regression, defaulting to an intercept-only model.
#' @param control Settings from [sftm_control()].
#'
#' @return An object of class `tact_sftm_fit` containing `psi`, `score_at_estimate`,
#'   `root_diagnostics`, nuisance model fits, and `converged`. It also contains
#'   `validation_status = "not validated"` and a note that uniqueness and root
#'   selection have not been established. For a nonconverged fit, `psi` is
#'   unavailable and the last solver candidate is returned as `root_candidate`.
#'
#' @seealso [build_tvh()], [tvcoxph()], and [sftm_control()].
#'
#' @examples
#' \dontrun{
#' fit <- sftm(
#'   history,
#'   effect = ~ modifier_a + modifier_b,
#'   treatment_model = survival::Surv(tstart, tstop, switch_event) ~ x + z,
#'   censoring_model = survival::Surv(tstart, tstop, censored) ~ x + treatment,
#'   outcome_model = ~ x + z,
#'   control = sftm_control()
#' )
#' fit$validation_status
#' fit$root_diagnostics
#' }
#'
#' @export
sftm <- function(history,
                 effect = ~ 1,
                 treatment_model = survival::Surv(tstart, tstop, switch_event) ~ 1,
                 censoring_model = survival::Surv(tstart, tstop, censored) ~ 1,
                 outcome_model = ~ 1,
                 control = sftm_control()) {
  if (!inherits(control, "tact_sftm_control")) {
    stop("control must be created by sftm_control().", call. = FALSE)
  }
  required <- c("id", "tstart", "tstop", "event", "switch_event", "treatment")
  missing <- setdiff(required, names(history))
  if (length(missing)) {
    stop("history is missing required columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  expanded <- history
  effect_design <- .sftm_expand_formula(
    effect, expanded, "effect", response = FALSE, require_intercept = TRUE
  )
  expanded <- effect_design$data
  treatment_design <- .sftm_expand_formula(
    treatment_model, expanded, "treatment", response = TRUE
  )
  expanded <- treatment_design$data
  censoring_design <- .sftm_expand_formula(
    censoring_model, expanded, "censoring", response = TRUE
  )
  expanded <- censoring_design$data
  outcome_design <- .sftm_expand_formula(
    outcome_model, expanded, "outcome", response = FALSE,
    require_intercept = TRUE
  )
  expanded <- outcome_design$data

  result <- tryCatch(
    fit_sftm_gestimation(
      history = expanded,
      effect_covariates = effect_design$columns,
      treatment_covariates = treatment_design$columns,
      censoring_covariates = censoring_design$columns,
      outcome_model_covariates = outcome_design$columns,
      instrument = control$instrument,
      estimate_outcome_model = control$estimate_outcome_model,
      outcome_regression = control$outcome_regression,
      score_engine = control$score_engine,
      initial = control$initial,
      root_tol = control$root_tol
    ),
    tact_sftm_nonconvergence = function(error) {
      diagnostics <- error$root_diagnostics
      candidate <- diagnostics$root
      if (length(candidate) == length(effect_design$labels)) {
        names(candidate) <- effect_design$labels
      }
      list(
        psi = NULL,
        root_candidate = candidate,
        score_at_estimate = diagnostics$score,
        root_diagnostics = diagnostics,
        converged = FALSE,
        failure_message = conditionMessage(error)
      )
    }
  )

  if (isTRUE(result$converged) || !is.null(result$psi)) {
    if (length(result$psi) == length(effect_design$labels)) {
      names(result$psi) <- effect_design$labels
    }
    result$converged <- TRUE
  }
  result$validation_status <- "not validated"
  result$root_selection_status <- paste(
    "Single starting value; uniqueness and root selection are not established."
  )
  result$effect_formula <- effect
  result$effect_terms <- effect_design$terms
  result$effect_xlevels <- effect_design$xlevels
  result$effect_contrasts <- effect_design$contrasts
  result$treatment_model <- treatment_model
  result$censoring_model <- censoring_model
  result$outcome_model <- outcome_model
  class(result) <- c("tact_sftm_fit", "list")
  result
}

.sftm_expand_formula <- function(formula, data, prefix, response,
                                 require_intercept = FALSE) {
  if (!inherits(formula, "formula")) {
    stop("The ", prefix, " model must be supplied as a formula.",
         call. = FALSE)
  }
  if (response) {
    if (length(formula) != 3L || !.sftm_is_surv_response(formula[[2L]])) {
      stop("The ", prefix,
           " model must use Surv(tstart, tstop, event) on the left.",
           call. = FALSE)
    }
  } else if (length(formula) != 2L) {
    stop("The ", prefix, " model must be one-sided.", call. = FALSE)
  }
  terms <- stats::delete.response(stats::terms(formula))
  model_frame <- stats::model.frame(terms, data = data, na.action = stats::na.fail)
  design <- stats::model.matrix(terms, data = model_frame)
  if (nrow(design) != nrow(data) || any(!is.finite(design))) {
    stop("The ", prefix, " design contains missing or non-finite values.",
         call. = FALSE)
  }
  intercept <- "(Intercept)" %in% colnames(design)
  if (require_intercept && !intercept) {
    stop("The ", prefix, " formula must include an intercept.", call. = FALSE)
  }
  keep <- if (intercept) setdiff(seq_len(ncol(design)),
                                 match("(Intercept)", colnames(design))) else
    seq_len(ncol(design))
  labels <- colnames(design)[keep]
  columns <- if (length(keep)) {
    paste0(".tact_", prefix, "_", seq_along(keep))
  } else {
    character()
  }
  if (any(columns %in% names(data))) {
    stop("history contains column names reserved for expanded formula terms.",
         call. = FALSE)
  }
  for (i in seq_along(columns)) data[[columns[i]]] <- design[, keep[i]]
  list(data = data, columns = columns, labels = c("(Intercept)", labels),
       matrix = design,
       terms = terms,
       xlevels = stats::.getXlevels(terms, model_frame),
       contrasts = attr(design, "contrasts"))
}

.sftm_is_surv_response <- function(response) {
  if (!is.call(response) || length(response) != 4L) return(FALSE)
  function_call <- response[[1L]]
  is_unqualified <- is.symbol(function_call) &&
    identical(as.character(function_call), "Surv")
  is_qualified <- is.call(function_call) &&
    identical(function_call[[1L]], as.name("::")) &&
    identical(as.character(function_call[[2L]]), "survival") &&
    identical(as.character(function_call[[3L]]), "Surv")
  (is_unqualified || is_qualified) &&
    all(vapply(as.list(response)[-1L], is.symbol, logical(1))) &&
    identical(as.character(response[[2L]]), "tstart") &&
    identical(as.character(response[[3L]]), "tstop")
}

#' @export
coef.tact_sftm_fit <- function(object, ...) {
  if (!isTRUE(object$converged)) {
    stop("No coefficient estimate is available for a nonconverged fit.",
         call. = FALSE)
  }
  object$psi
}

#' @export
print.tact_sftm_fit <- function(x, ...) {
  cat("TACT SFTM fit\n")
  cat("Validation status: ", x$validation_status, "\n", sep = "")
  cat("Numerically converged: ", isTRUE(x$converged), "\n", sep = "")
  cat("Root selection: ", x$root_selection_status, "\n", sep = "")
  if (isTRUE(x$converged)) {
    print(x$psi)
    cat("Maximum absolute score residual: ",
        format(x$root_diagnostics$residual_norm), "\n", sep = "")
  } else if (!is.null(x$root_candidate)) {
    cat("Last solver candidate (not an accepted root):\n")
    print(x$root_candidate)
  }
  invisible(x)
}
