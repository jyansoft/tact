# Artificial censoring and conditional residual RMST for treatment initiation.
# Transplant-specific artificial censoring and residual RMST calculations.

.ac_eta <- function(history, psi) {
  if (!is.numeric(psi) || !length(psi) || any(!is.finite(psi)) ||
      is.null(names(psi)) || any(!nzchar(names(psi))) ||
      anyDuplicated(names(psi)) ||
      all(c("(Intercept)", "intercept") %in% names(psi))) {
    stop("psi must be a finite, uniquely named coefficient vector with at most one intercept.",
         call. = FALSE)
  }
  modifiers <- setdiff(names(psi), c("(Intercept)", "intercept"))
  if (length(setdiff(modifiers, names(history)))) {
    stop("Effect modifiers in psi are missing from history.", call. = FALSE)
  }
  if (length(modifiers) &&
      (any(!vapply(history[modifiers], is.numeric, logical(1))) ||
       any(!is.finite(as.matrix(history[modifiers]))))) {
    stop("Effect modifiers must be finite numeric values.", call. = FALSE)
  }
  intercept <- intersect(names(psi), c("(Intercept)", "intercept"))
  eta <- rep(if (length(intercept)) unname(psi[intercept]) else 0, nrow(history))
  if (length(modifiers)) {
    eta <- eta + drop(as.matrix(history[modifiers]) %*% psi[modifiers])
  }
  eta
}

#' Make artificial-censoring outcomes on the untreated time scale
#'
#' Uses the lower envelope of transformed administrative censoring times for
#' absorbing treatment initiation with an effect that is constant within each
#' person. Administrative end must be known for failures as well as censored
#' subjects. Earlier loss to follow-up requires a separate censoring method.
#'
#' @param history Sorted start-stop history with id, tstart, tstop, event, and
#'   binary treatment. Effect modifiers may be present, but must be constant
#'   within a person for this artificial-censoring construction.
#' @param psi Named SFTM coefficient vector.
#' @param administrative One row per subject with id and admin_end columns.
#' @param treatment_column Binary treatment column name.
#' @return One row per subject with pseudo_time and pseudo_event, plus audit
#'   columns including the artificial censoring time.
#' @keywords internal
.make_artificial_censored_outcomes <- function(history, psi, administrative,
                                               treatment_column = "treatment") {
  needed <- c("id", "tstart", "tstop", "event", treatment_column)
  if (length(setdiff(needed, names(history))) ||
      length(setdiff(c("id", "admin_end"), names(administrative)))) {
    stop("history needs id/tstart/tstop/event/treatment; administrative needs id/admin_end.",
         call. = FALSE)
  }
  if (!nrow(history) || !nrow(administrative) || anyNA(history$id) ||
      anyNA(administrative$id) || anyDuplicated(administrative$id)) {
    stop("Subjects and administrative ends must have nonmissing unique IDs.",
         call. = FALSE)
  }
  if (!is.numeric(administrative$admin_end) ||
      any(!is.finite(administrative$admin_end)) ||
      any(administrative$admin_end <= 0)) {
    stop("admin_end must be finite and positive for every subject.", call. = FALSE)
  }
  if (anyNA(history$event) || any(!history$event %in% c(0, 1))) {
    stop("event must be fully observed and coded 0/1.", call. = FALSE)
  }
  ids <- unique(history$id)
  if (length(ids) != nrow(administrative) ||
      anyNA(match(ids, administrative$id))) {
    stop("administrative must contain exactly the subjects in history.", call. = FALSE)
  }
  transformed <- .sftm_transform_time(history, psi, treatment_column)
  eta <- .ac_eta(history, psi)
  index <- split(seq_len(nrow(history)), factor(history$id, levels = ids))
  observed_time <- observed_event <- eta_id <- numeric(length(ids))
  for (j in seq_along(index)) {
    ix <- index[[j]]
    if (history$tstart[ix[1L]] != 0 ||
        (length(ix) > 1L &&
         any(history$tstart[ix[-1L]] != history$tstop[ix[-length(ix)]])) ||
        any(history$event[ix[-length(ix)]] != 0) ||
        any(diff(history[[treatment_column]][ix]) < 0) ||
        any(eta[ix] != eta[ix[1L]])) {
      stop("Each history must start at zero, be contiguous, have one terminal event, absorb treatment, and have constant eta.",
           call. = FALSE)
    }
    observed_time[j] <- tail(history$tstop[ix], 1L)
    observed_event[j] <- tail(history$event[ix], 1L)
    eta_id[j] <- eta[ix[1L]]
  }
  admin_end <- administrative$admin_end[match(ids, administrative$id)]
  if (any(observed_time > admin_end)) {
    stop("Observed follow-up exceeds admin_end.", call. = FALSE)
  }
  if (any(observed_event == 0 & observed_time < admin_end)) {
    stop("Early loss to follow-up needs a separate censoring adjustment; it cannot be assigned the administrative artificial censoring time.",
         call. = FALSE)
  }
  # An observed failure at admin_end retains the recorded failure status.
  # Equality with the lower envelope is still artificially censored below.
  censor_time <- admin_end * exp(pmin(eta_id, 0))
  if (any(!is.finite(censor_time)) || any(censor_time <= 0)) {
    stop("Artificial censoring time overflowed or underflowed.", call. = FALSE)
  }
  U <- transformed$U_psi[match(as.character(ids), transformed$id)]
  if (anyNA(U)) stop("Transformed outcomes could not be aligned by id.", call. = FALSE)
  pseudo_time <- ifelse(observed_event == 1, pmin(U, censor_time), censor_time)
  pseudo_event <- as.integer(observed_event == 1 & U < censor_time)
  data.frame(id = ids, observed_time, observed_event, admin_end,
             eta = eta_id, artificial_censor_time = censor_time,
             transformed_failure_time = ifelse(observed_event == 1, U, NA_real_),
             pseudo_time, pseudo_event,
             artificial_censored = as.integer(observed_event == 1 & U >= censor_time),
             row.names = NULL)
}

#' Fit a no-treatment survival curve to artificial-censoring outcomes
#'
#' @param pseudo Output from make_artificial_censored_outcomes().
#' @param covariates Optional one-row-per-id baseline covariate data frame.
#' @param covariate_names Numeric baseline covariates for a Cox model. If empty,
#'   fit a Kaplan-Meier curve. Time-varying covariates are not supported here.
#' @return A model object accepted by predict_residual_benefit().
#' @keywords internal
.fit_untreated_survival <- function(pseudo, covariates = NULL,
                                    covariate_names = character()) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  needed <- c("id", "pseudo_time", "pseudo_event")
  if (length(setdiff(needed, names(pseudo))) || !nrow(pseudo) ||
      anyNA(pseudo$id) || anyDuplicated(pseudo$id) ||
      !is.numeric(pseudo$pseudo_time) ||
      any(!is.finite(pseudo$pseudo_time)) || any(pseudo$pseudo_time <= 0) ||
      anyNA(pseudo$pseudo_event) || any(!pseudo$pseudo_event %in% c(0, 1))) {
    stop("pseudo needs one valid positive-time, 0/1 outcome per id.", call. = FALSE)
  }
  if (anyDuplicated(covariate_names)) {
    stop("covariate_names must be unique.", call. = FALSE)
  }
  if (length(covariate_names)) {
    if (is.null(covariates) || anyNA(covariates$id) ||
        anyDuplicated(covariates$id) ||
        length(setdiff(c("id", covariate_names), names(covariates)))) {
      stop("covariates needs one row per id and all selected covariates.", call. = FALSE)
    }
    ix <- match(pseudo$id, covariates$id)
    if (anyNA(ix) || nrow(covariates) != nrow(pseudo) ||
        any(!vapply(covariates[covariate_names], is.numeric, logical(1))) ||
        any(!is.finite(as.matrix(covariates[ix, covariate_names, drop = FALSE])))) {
      stop("Selected covariates must be complete numeric baseline values for all ids.",
           call. = FALSE)
    }
    dat <- cbind(pseudo[needed], covariates[ix, covariate_names, drop = FALSE])
    formula <- stats::reformulate(covariate_names,
                                 response = "survival::Surv(pseudo_time, pseudo_event)")
    fit <- survival::coxph(formula, data = dat, ties = "efron", x = TRUE)
    if (anyNA(stats::coef(fit))) {
      stop("Cox model has unidentified coefficients; revise covariates.", call. = FALSE)
    }
    baseline <- survival::basehaz(fit, centered = FALSE)
    times <- baseline$time
    step <- baseline$hazard
    kind <- "cox"
  } else {
    fit <- survival::survfit(survival::Surv(pseudo_time, pseudo_event) ~ 1,
                            data = pseudo)
    times <- fit$time
    step <- fit$surv
    kind <- "km"
  }
  structure(list(kind = kind, fit = fit, times = times, step = step,
                 covariate_names = covariate_names,
                 max_followup = max(pseudo$pseudo_time)),
            class = "sftm_untreated_survival")
}

.ac_step_survival <- function(model, time, multiplier) {
  ix <- findInterval(time, model$times)
  value <- ifelse(ix == 0L, if (model$kind == "cox") 0 else 1,
                  model$step[pmax(ix, 1L)])
  if (model$kind == "cox") exp(-multiplier * value) else value
}

.ac_integral <- function(model, lower, upper, multiplier, landmark_survival) {
  if (upper <= lower) return(0)
  knots <- c(lower, model$times[model$times > lower & model$times < upper], upper)
  sum(diff(knots) * .ac_step_survival(model, head(knots, -1L), multiplier)) /
    landmark_survival
}

#' Predict conditional residual RMST and treatment benefit
#'
#' @param model Output from fit_untreated_survival().
#' @param profiles One row per target id with id and landmark t0. For a fixed
#'   effect, also include eta. Supply fitted Cox covariates when applicable.
#' @param tau Positive residual time horizon.
#' @param effect_path Optional future effect path with id, tstart, tstop, eta.
#'   Each profile's path must partition [t0, t0 + tau]. These are specified
#'   hypothetical post-treatment values, not observed future covariates.
#' @return One row per profile with the two rRMSTs and their difference.
#' @keywords internal
.predict_residual_benefit <- function(model, profiles, tau, effect_path = NULL) {
  if (!inherits(model, "sftm_untreated_survival")) {
    stop("model must come from fit_untreated_survival().", call. = FALSE)
  }
  if (length(tau) != 1L || !is.numeric(tau) || !is.finite(tau) || tau <= 0) {
    stop("tau must be one finite positive horizon.", call. = FALSE)
  }
  required <- c("id", "t0", model$covariate_names,
                if (is.null(effect_path)) "eta")
  if (length(setdiff(required, names(profiles))) || !nrow(profiles) ||
      anyNA(profiles$id) || anyDuplicated(profiles$id) ||
      !is.numeric(profiles$t0) || any(!is.finite(profiles$t0)) ||
      any(profiles$t0 < 0)) {
    stop("profiles needs unique IDs, nonnegative t0, and required model columns.",
         call. = FALSE)
  }
  if (length(model$covariate_names) &&
      (any(!vapply(profiles[model$covariate_names], is.numeric, logical(1))) ||
       any(!is.finite(as.matrix(profiles[model$covariate_names]))))) {
    stop("Profile covariates must be finite numeric values.", call. = FALSE)
  }
  if (is.null(effect_path) &&
      (!is.numeric(profiles$eta) || any(!is.finite(profiles$eta)))) {
    stop("profiles$eta must be finite numeric values.", call. = FALSE)
  }
  if (!is.null(effect_path)) {
    needed <- c("id", "tstart", "tstop", "eta")
    if (length(setdiff(needed, names(effect_path))) ||
        !is.numeric(effect_path$tstart) ||
        !is.numeric(effect_path$tstop) || !is.numeric(effect_path$eta) ||
        anyNA(effect_path$id) ||
        any(!is.finite(as.matrix(effect_path[c("tstart", "tstop", "eta")])))) {
      stop("effect_path needs finite id/tstart/tstop/eta values.", call. = FALSE)
    }
  }
  multiplier <- if (model$kind == "cox") {
    exp(as.numeric(stats::predict(model$fit, newdata = profiles,
                                  type = "lp", reference = "zero")))
  } else rep(1, nrow(profiles))
  if (any(!is.finite(multiplier))) stop("Cox profile risk overflowed.", call. = FALSE)
  untreated <- treated <- numeric(nrow(profiles))
  for (j in seq_len(nrow(profiles))) {
    t0 <- profiles$t0[j]
    if (t0 + tau > model$max_followup) {
      stop("No-treatment horizon exceeds observed pseudo-outcome support.",
           call. = FALSE)
    }
    s0 <- .ac_step_survival(model, t0, multiplier[j])
    if (s0 <= 0) stop("No survivors at a profile's landmark time.", call. = FALSE)
    untreated[j] <- .ac_integral(model, t0, t0 + tau, multiplier[j], s0)
    if (is.null(effect_path)) {
      path <- data.frame(tstart = t0, tstop = t0 + tau, eta = profiles$eta[j])
    } else {
      path <- effect_path[effect_path$id == profiles$id[j], needed, drop = FALSE]
      path <- path[order(path$tstart, path$tstop), , drop = FALSE]
      if (!nrow(path) || path$tstart[1L] != t0 ||
          tail(path$tstop, 1L) != t0 + tau ||
          any(path$tstop <= path$tstart) ||
          (nrow(path) > 1L &&
           any(path$tstart[-1L] != path$tstop[-nrow(path)]))) {
        stop("Each effect_path must exactly partition [t0, t0 + tau].", call. = FALSE)
      }
    }
    mapped <- t0
    for (k in seq_len(nrow(path))) {
      scale <- exp(path$eta[k])
      if (!is.finite(scale) || scale <= 0) {
        stop("Effect path scale overflowed or underflowed.", call. = FALSE)
      }
      next_mapped <- mapped + diff(c(path$tstart[k], path$tstop[k])) * scale
      if (!is.finite(next_mapped) || next_mapped > model$max_followup) {
        stop("Treatment-mapped horizon exceeds observed pseudo-outcome support.",
             call. = FALSE)
      }
      treated[j] <- treated[j] +
        .ac_integral(model, mapped, next_mapped, multiplier[j], s0) / scale
      mapped <- next_mapped
    }
  }
  data.frame(id = profiles$id, t0 = profiles$t0, tau = tau,
             rmst_no_transplant = untreated, rmst_transplant = treated,
             benefit = treated - untreated, row.names = NULL)
}

#' Create artificial-censoring outcomes from an SFTM fit
#'
#' Applies the fitted SFTM time transformation and the administrative-censoring
#' lower-envelope rule used for absorbing treatment initiation. This workflow
#' currently requires the fitted effect value to be constant within each
#' person's observed history and requires administrative follow-up ends for all
#' subjects. Early loss to follow-up needs a separate censoring adjustment.
#'
#' @param history A `build_tvh()` history used with [sftm()].
#' @param sftm_fit A numerically converged [sftm()] result.
#' @param administrative A data frame with one row per subject and columns
#'   `id` and `admin_end`, the administrative follow-up end.
#' @return One row per subject with pseudo-time and pseudo-event fields used by
#'   [untreated_survival()].
#' @seealso [untreated_survival()], [rmst_benefit()]
#' @examples
#' \dontrun{
#' pseudo <- artificial_censor(history, sftm_fit, administrative)
#' }
#' @export
artificial_censor <- function(history, sftm_fit, administrative) {
  .check_sftm_fit(sftm_fit)
  design <- .sftm_newdata_design(
    sftm_fit$effect_terms, sftm_fit$effect_xlevels,
    sftm_fit$effect_contrasts, history, "effect"
  )
  psi_names <- names(sftm_fit$psi)
  if (is.null(psi_names) || ncol(design) != length(psi_names)) {
    stop("The SFTM fit does not contain an aligned effect design.",
         call. = FALSE)
  }
  if (!identical(colnames(design), psi_names)) {
    design <- design[, match(psi_names, colnames(design)), drop = FALSE]
  }
  for (j in seq_along(psi_names)) history[[psi_names[j]]] <- design[, j]
  .make_artificial_censored_outcomes(history, sftm_fit$psi, administrative)
}

#' Estimate untreated event-time survival from artificial-censoring outcomes
#'
#' Fits a Kaplan-Meier curve for `~ 1`, or a baseline-covariate Cox model for a
#' formula with predictors. This model describes untreated event time on the
#' pseudo-outcome scale; it is separate from the time-varying nuisance Cox
#' models in [sftm()].
#'
#' @param pseudo Output from [artificial_censor()].
#' @param covariates Optional one-row-per-subject data frame containing `id`
#'   and the variables referenced by `formula`.
#' @param formula A one-sided formula for baseline predictors. The default
#'   `~ 1` fits Kaplan-Meier; other formulas fit a Cox proportional hazards
#'   model. Time-varying covariates are not supported in this downstream model.
#' @return An `untreated_survival` object containing the fitted survival model,
#'   model support, and formula metadata.
#' @seealso [artificial_censor()], [rmst_benefit()]
#' @examples
#' pseudo <- data.frame(
#'   id = 1:4, pseudo_time = c(2, 3, 4, 5),
#'   pseudo_event = c(1, 0, 1, 0)
#' )
#' untreated_survival(pseudo)
#' @export
untreated_survival <- function(pseudo, covariates = NULL, formula = ~ 1) {
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop("formula must be a one-sided formula.", call. = FALSE)
  }
  if (length(attr(stats::terms(formula), "term.labels")) == 0L) {
    result <- .fit_untreated_survival(pseudo)
    result$formula <- formula
    result$terms <- stats::delete.response(stats::terms(formula))
    result$xlevels <- list()
    result$contrasts <- NULL
  } else {
    if (is.null(covariates) || !is.data.frame(covariates) ||
        !"id" %in% names(covariates)) {
      stop("covariates must contain id and the formula variables.",
           call. = FALSE)
    }
    if (nrow(covariates) != nrow(pseudo) || anyNA(covariates$id) ||
        anyDuplicated(covariates$id) ||
        length(setdiff(pseudo$id, covariates$id))) {
      stop("covariates must have exactly one row for each pseudo-outcome id.",
           call. = FALSE)
    }
    expanded <- .sftm_expand_formula(formula, covariates, "untreated",
                                     response = FALSE)
    result <- .fit_untreated_survival(
      pseudo, expanded$data, expanded$columns
    )
    result$formula <- formula
    result$terms <- expanded$terms
    result$xlevels <- expanded$xlevels
    result$contrasts <- expanded$contrasts
    result$column_labels <- expanded$labels[-1L]
  }
  class(result) <- c("untreated_survival", "sftm_untreated_survival")
  result$validation_status <- "not validated"
  result
}

#' Estimate profile-specific conditional residual RMST benefit
#'
#' Computes the transplant-specific contrast between treated and untreated
#' conditional residual restricted mean survival time. The SFTM and untreated
#' survival models must already have been estimated. Effect modifiers and
#' untreated Cox predictors are evaluated from `profiles` using the formulas
#' saved in their respective fit objects.
#'
#' @param sftm_fit A numerically converged [sftm()] result.
#' @param untreated_fit An [untreated_survival()] result.
#' @param profiles One row per target profile with unique `id`, baseline
#'   variables required by the saved formulas, and optional per-row `t0`.
#' @param t0 Nonnegative landmark time, either a single number or one value per
#'   profile.
#' @param horizon Positive residual follow-up horizon.
#' @return A data frame with untreated and treated conditional residual RMST,
#'   their difference, and `validation_status`. The estimator status remains
#'   unvalidated until the score, augmentation, and root-selection questions
#'   are reviewed and resolved.
#' @seealso [artificial_censor()], [untreated_survival()], [sftm()]
#' @examples
#' \dontrun{
#' benefit <- rmst_benefit(sftm_fit, untreated_fit, profiles,
#'                         t0 = 0, horizon = 365)
#' }
#' @export
rmst_benefit <- function(sftm_fit, untreated_fit, profiles, t0, horizon) {
  .check_sftm_fit(sftm_fit)
  if (!inherits(untreated_fit, "untreated_survival")) {
    stop("untreated_fit must come from untreated_survival().", call. = FALSE)
  }
  if (!is.data.frame(profiles) || !nrow(profiles) ||
      !"id" %in% names(profiles) || anyNA(profiles$id) ||
      anyDuplicated(profiles$id)) {
    stop("profiles must be a nonempty data frame with unique, nonmissing id.",
         call. = FALSE)
  }
  if (length(t0) == 1L) t0 <- rep(t0, nrow(profiles))
  if (!is.numeric(t0) || length(t0) != nrow(profiles) ||
      any(!is.finite(t0)) || any(t0 < 0)) {
    stop("t0 must be a nonnegative finite scalar or one value per profile.",
         call. = FALSE)
  }
  effect_design <- .sftm_newdata_design(
    sftm_fit$effect_terms, sftm_fit$effect_xlevels,
    sftm_fit$effect_contrasts, profiles, "effect"
  )
  psi <- sftm_fit$psi
  if (!identical(colnames(effect_design), names(psi))) {
    effect_design <- effect_design[, match(names(psi), colnames(effect_design)),
                                   drop = FALSE]
  }
  profiles$eta <- drop(effect_design %*% psi)
  profiles$t0 <- t0

  if (untreated_fit$kind == "cox") {
    untreated_design <- .sftm_newdata_design(
      untreated_fit$terms, untreated_fit$xlevels, untreated_fit$contrasts,
      profiles, "untreated"
    )
    if ("(Intercept)" %in% colnames(untreated_design)) {
      untreated_design <- untreated_design[, colnames(untreated_design) !=
                                             "(Intercept)", drop = FALSE]
    }
    if (ncol(untreated_design) != length(untreated_fit$covariate_names)) {
      stop("The untreated formula design does not match its fitted model.",
           call. = FALSE)
    }
    for (j in seq_along(untreated_fit$covariate_names)) {
      profiles[[untreated_fit$covariate_names[j]]] <- untreated_design[, j]
    }
  }
  result <- .predict_residual_benefit(
    untreated_fit, profiles, tau = horizon
  )
  result$eta <- profiles$eta
  result$validation_status <- "not validated"
  result
}

.check_sftm_fit <- function(x) {
  if (!inherits(x, "sftm_fit") || !isTRUE(x$converged) ||
      is.null(x$psi)) {
    stop("sftm_fit must be a numerically converged sftm() result.",
         call. = FALSE)
  }
  invisible(x)
}

.sftm_newdata_design <- function(terms, xlevels, contrasts, data, label) {
  if (is.null(terms) || !is.data.frame(data)) {
    stop("The fit lacks formula metadata or newdata is not a data frame.",
         call. = FALSE)
  }
  frame <- tryCatch(
    stats::model.frame(terms, data = data, xlev = xlevels,
                       na.action = stats::na.fail),
    error = function(error) {
      stop("Could not evaluate the ", label, " formula on new data: ",
           conditionMessage(error), call. = FALSE)
    }
  )
  matrix <- stats::model.matrix(terms, data = frame,
                                contrasts.arg = contrasts)
  if (any(!is.finite(matrix))) {
    stop("The ", label, " design contains non-finite values.",
         call. = FALSE)
  }
  matrix
}
