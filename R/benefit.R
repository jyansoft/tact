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
#' Uses the lower envelope of transformed administrative censoring times when
#' an administrative end is supplied. Without an administrative end, no
#' artificial administrative censoring is applied. This construction assumes
#' absorbing treatment initiation and an effect that is constant within each
#' person. Random loss to follow-up is retained as a censoring endpoint. The
#' returned history retains interval-level transformed times for full-history
#' IPCW estimation.
#'
#' @param history Sorted start-stop history with id, tstart, tstop, event, and
#'   binary treatment. Effect modifiers may be present, but must be constant
#'   within a person for this artificial-censoring construction.
#' @param psi Named SFTM coefficient vector.
#' @param administrative Optional data frame with one row per subject and
#'   `id` and finite positive `admin_end` columns. Use `NULL` when there is no
#'   administrative follow-up cutoff; all non-event observed endpoints are
#'   then treated as random censoring.
#' @param treatment_column Binary treatment column name.
#' @return One row per subject with pseudo_time and pseudo_event, plus audit
#'   columns including random-censoring and artificial-censoring indicators.
#'   The `transformed_history` attribute stores the interval-level transformed
#'   history used by [untreated_survival()].
#' @keywords internal
.make_artificial_censored_outcomes <- function(history, psi, administrative = NULL,
                                               treatment_column = "treatment") {
  needed <- c("id", "tstart", "tstop", "event", treatment_column)
  if (length(setdiff(needed, names(history))) ||
      (!is.null(administrative) &&
       (!is.data.frame(administrative) ||
        length(setdiff(c("id", "admin_end"), names(administrative)))))) {
    stop("history needs id/tstart/tstop/event/treatment; administrative must be NULL or have id/admin_end.",
         call. = FALSE)
  }
  if (!nrow(history) || anyNA(history$id)) {
    stop("history must contain subjects with nonmissing IDs.",
         call. = FALSE)
  }
  if (!is.null(administrative)) {
    if (!nrow(administrative) || anyNA(administrative$id) ||
        anyDuplicated(administrative$id)) {
      stop("Administrative ends must have nonmissing unique IDs.",
           call. = FALSE)
    }
    if (!is.numeric(administrative$admin_end) ||
        any(!is.finite(administrative$admin_end)) ||
        any(administrative$admin_end <= 0)) {
      stop("admin_end must be finite and positive for every subject.",
           call. = FALSE)
    }
  }
  if (anyNA(history$event) || any(!history$event %in% c(0, 1))) {
    stop("event must be fully observed and coded 0/1.", call. = FALSE)
  }
  ids <- unique(history$id)
  if (!is.null(administrative) &&
      (length(ids) != nrow(administrative) ||
       anyNA(match(ids, administrative$id)))) {
    stop("administrative must contain exactly the subjects in history.",
         call. = FALSE)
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
    observed_time[j] <- utils::tail(history$tstop[ix], 1L)
    observed_event[j] <- utils::tail(history$event[ix], 1L)
    eta_id[j] <- eta[ix[1L]]
  }
  if (is.null(administrative)) {
    admin_end <- rep(Inf, length(ids))
    censor_time <- rep(Inf, length(ids))
    random_censored <- as.integer(observed_event == 0)
    administratively_censored <- integer(length(ids))
    artificial_censored <- integer(length(ids))
  } else {
    admin_end <- administrative$admin_end[match(ids, administrative$id)]
    if (any(observed_time > admin_end)) {
      stop("Observed follow-up exceeds admin_end.", call. = FALSE)
    }
    # An observed failure at admin_end retains its recorded failure status.
    # Equality with the lower envelope is still artificially censored below.
    censor_time <- admin_end * exp(pmin(eta_id, 0))
    if (any(!is.finite(censor_time)) || any(censor_time <= 0)) {
      stop("Artificial censoring time overflowed or underflowed.",
           call. = FALSE)
    }
    random_censored <- as.integer(observed_event == 0 & observed_time < admin_end)
    administratively_censored <-
      as.integer(observed_event == 0 & observed_time >= admin_end)
    artificial_censored <- as.integer(transformed$U_psi[
      match(as.character(ids), transformed$id)
    ] >= censor_time)
  }
  U <- transformed$U_psi[match(as.character(ids), transformed$id)]
  if (anyNA(U)) stop("Transformed outcomes could not be aligned by id.", call. = FALSE)
  pseudo_time <- pmin(U, censor_time)
  pseudo_event <- as.integer(observed_event == 1 & U < censor_time)
  result <- data.frame(id = ids, observed_time, observed_event, admin_end,
             eta = eta_id, artificial_censor_time = censor_time,
             transformed_observed_time = U,
             pseudo_time, pseudo_event,
             random_censored, administratively_censored, artificial_censored,
             row.names = NULL)

  interval_scale <- exp(eta * history[[treatment_column]])
  interval_increment <- (history$tstop - history$tstart) * interval_scale
  interval_id <- match(history$id, ids)
  cumulative <- stats::ave(interval_increment, interval_id, FUN = cumsum)
  transformed_history <- history
  transformed_history$eta <- eta
  transformed_history$u_start <- cumulative - interval_increment
  transformed_history$u_stop <- cumulative
  transformed_history$random_censor <- 0L
  transformed_history$administrative_censor <- 0L
  last_row <- vapply(index, function(rows) utils::tail(rows, 1L), integer(1))
  transformed_history$random_censor[last_row] <- random_censored
  transformed_history$administrative_censor[last_row] <-
    administratively_censored
  attr(result, "transformed_history") <- transformed_history
  result
}

.fit_landmark_untreated_survival <- function(pseudo, formula,
                                             censoring_model,
                                             landmark, subject_weights,
                                             covariates = NULL) {
  history <- attr(pseudo, "transformed_history")
  if (is.null(history) || !is.data.frame(history)) {
    stop("pseudo lacks the interval-level transformed history from artificial_censor().",
         call. = FALSE)
  }
  if (!is.numeric(landmark) || length(landmark) != 1L ||
      !is.finite(landmark) || landmark < 0) {
    stop("landmark must be one finite nonnegative time.", call. = FALSE)
  }
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      (!is.null(censoring_model) &&
       (!inherits(censoring_model, "formula") || length(censoring_model) != 3L))) {
    stop("formula and censoring_model must be counting-process Cox formulas.",
         call. = FALSE)
  }
  if (any(!history$random_censor %in% 0:1)) {
    stop("The transformed history has invalid random-censoring indicators.",
         call. = FALSE)
  }

  ids <- unique(history$id)
  if (is.null(subject_weights)) {
    subject_weights <- stats::setNames(rep(1, length(ids)), as.character(ids))
  }
  if (!is.numeric(subject_weights) || is.null(names(subject_weights)) ||
      anyDuplicated(names(subject_weights)) ||
      !setequal(names(subject_weights), as.character(ids)) ||
      any(!is.finite(subject_weights) | subject_weights <= 0)) {
    stop("subject_weights must be positive finite weights named by subject ID.",
         call. = FALSE)
  }

  at_landmark <- which(history$tstart <= landmark & history$tstop > landmark)
  if (!length(at_landmark)) {
    stop("No subjects are under observation at the landmark.", call. = FALSE)
  }
  eligible <- at_landmark[history$treatment[at_landmark] == 0]
  eligible_ids <- history$id[eligible]
  if (!length(eligible_ids)) {
    stop("No untreated subjects remain at the landmark.", call. = FALSE)
  }

  pseudo_index <- match(as.character(eligible_ids), as.character(pseudo$id))
  if (anyNA(pseudo_index)) stop("Pseudo-outcomes could not be aligned by id.",
                                call. = FALSE)
  artificial_end <- pseudo$artificial_censor_time[pseudo_index]
  outcome_rows <- vector("list", length(eligible_ids))
  for (j in seq_along(eligible_ids)) {
    id <- eligible_ids[j]
    first <- eligible[j]
    scale0 <- exp(history$eta[first] * history$treatment[first])
    u0 <- history$u_start[first] + (landmark - history$tstart[first]) * scale0
    cap <- artificial_end[j] - u0
    if (!is.finite(cap) || cap <= 0) next
    rows <- which(history$id == id & history$tstop > landmark)
    pieces <- vector("list", length(rows))
    n_piece <- 0L
    for (k in seq_along(rows)) {
      row <- rows[k]
      original_start <- max(history$tstart[row], landmark)
      scale <- exp(history$eta[row] * history$treatment[row])
      u_start <- history$u_start[row] +
        (original_start - history$tstart[row]) * scale - u0
      u_stop <- history$u_stop[row] - u0
      if (u_start >= cap) break
      truncated_stop <- min(u_stop, cap)
      if (truncated_stop <= u_start) next
      event <- as.integer(history$event[row] == 1L && u_stop < cap)
      n_piece <- n_piece + 1L
      piece <- history[row, , drop = FALSE]
      piece$u_start <- u_start
      piece$u_stop <- truncated_stop
      piece$pseudo_event <- event
      piece$ipcw_time <- original_start
      pieces[[n_piece]] <- piece
      if (event == 1L || truncated_stop < u_stop) break
      if (history$random_censor[row] == 1L ||
          history$administrative_censor[row] == 1L) break
    }
    if (n_piece) outcome_rows[[j]] <- do.call(rbind, pieces[seq_len(n_piece)])
  }
  outcome_data <- do.call(rbind, outcome_rows[!vapply(outcome_rows, is.null, logical(1))])
  if (is.null(outcome_data) || !nrow(outcome_data) ||
      !any(outcome_data$pseudo_event == 1L)) {
    stop("No transformed failures are available after artificial censoring.",
         call. = FALSE)
  }
  if (!is.null(covariates)) {
    if (!is.data.frame(covariates) || !"id" %in% names(covariates) ||
        anyNA(covariates$id) || anyDuplicated(covariates$id) ||
        length(setdiff(unique(outcome_data$id), covariates$id))) {
      stop("covariates must have one row per subject and include every landmark risk-set id.",
           call. = FALSE)
    }
    add <- setdiff(names(covariates), "id")
    if (any(add %in% names(outcome_data))) {
      stop("covariates cannot overwrite columns in the transformed history.",
           call. = FALSE)
    }
    outcome_data <- cbind(
      outcome_data,
      covariates[match(outcome_data$id, covariates$id), add, drop = FALSE]
    )
  }

  censor_fit <- NULL
  ipcw <- rep(1, nrow(outcome_data))
  if (any(history$random_censor == 1L)) {
    if (is.null(censoring_model)) {
      stop("Random loss to follow-up requires a full-history censoring_model.",
           call. = FALSE)
    }
    censor_fit <- tvcoxph(
      censoring_model, data = history, id = "id",
      weights = unname(subject_weights[as.character(history$id)])
    )
    lp <- stats::predict(censor_fit, type = "lp")
    jumps <- censor_fit$jumps
    history_id <- as.character(history$id)
    outcome_id <- as.character(outcome_data$id)
    for (i in seq_len(nrow(outcome_data))) {
      times <- jumps$time[jumps$time < outcome_data$ipcw_time[i]]
      if (!length(times)) next
      dH <- jumps$dH0[jumps$time < outcome_data$ipcw_time[i]]
      row_lp <- numeric(length(times))
      for (k in seq_along(times)) {
        active <- which(history_id == outcome_id[i] &
                          history$tstart < times[k] &
                          history$tstop >= times[k])
        if (length(active) != 1L) {
          stop("Could not identify the full-history covariate row for an IPCW jump.",
               call. = FALSE)
        }
        row_lp[k] <- lp[active]
      }
      ipcw[i] <- exp(sum(dH * exp(row_lp)))
      if (!is.finite(ipcw[i])) stop("Full-history IPCW overflowed.", call. = FALSE)
    }
  }
  outcome_data$case_weight <- ipcw *
    unname(subject_weights[as.character(outcome_data$id)])
  if (any(!is.finite(outcome_data$case_weight) | outcome_data$case_weight <= 0)) {
    stop("Landmark case weights must be finite and positive.", call. = FALSE)
  }

  fit <- survival::coxph(
    formula, data = outcome_data, weights = case_weight, ties = "breslow",
    singular.ok = FALSE, robust = FALSE, x = TRUE, y = TRUE, model = TRUE,
    na.action = stats::na.fail,
    control = survival::coxph.control(timefix = FALSE)
  )
  if (anyNA(stats::coef(fit))) {
    stop("Landmark untreated Cox model has unidentified coefficients.",
         call. = FALSE)
  }
  baseline <- survival::basehaz(fit, centered = FALSE)
  event_times <- outcome_data$u_stop[outcome_data$pseudo_event == 1L]
  max_event <- max(event_times)
  if (!nrow(baseline) || !is.finite(max_event)) {
    stop("Landmark Cox model has no transformed failure support.", call. = FALSE)
  }
  covariates <- if (length(formula[[3L]])) all.vars(formula[[3L]]) else character()
  structure(list(
    kind = "cox", fit = fit, times = baseline$time,
    step = baseline$hazard, covariate_names = covariates,
    max_followup = max_event, landmark = landmark,
    censoring_fit = censor_fit, outcome_data = outcome_data,
    validation_status = "not validated"
  ), class = "tact_untreated_survival")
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
            class = "tact_untreated_survival")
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
  sum(diff(knots) * .ac_step_survival(
    model, utils::head(knots, -1L), multiplier
  )) /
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
  if (!inherits(model, "tact_untreated_survival")) {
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
          utils::tail(path$tstop, 1L) != t0 + tau ||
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
#' Applies the fitted SFTM time transformation and, when supplied, the
#' administrative-censoring lower-envelope rule used for absorbing treatment
#' initiation. The fitted effect value must be constant within each person's
#' observed history. Administrative follow-up ends are optional. Random loss
#' remains a separate censoring endpoint and can be adjusted by a full-history
#' model in [untreated_survival()].
#'
#' @param history A `build_tvh()` history used with [sftm()].
#' @param sftm_fit A numerically converged [sftm()] result.
#' @param administrative Optional data frame with one row per subject and
#'   `id` and finite positive `admin_end` columns. Use `NULL` when no
#'   administrative follow-up cutoff is part of the study design.
#' @return One row per subject with pseudo-time, pseudo-event, random-censoring,
#'   and artificial-censoring fields. The `transformed_history` attribute
#'   contains the interval-level transformed history used by
#'   [untreated_survival()]. When `administrative = NULL`, `admin_end` and
#'   `artificial_censor_time` are `Inf`, and no administrative artificial
#'   censoring is applied.
#' @seealso [untreated_survival()], [rmst_benefit()]
#' @examples
#' \dontrun{
#' pseudo <- artificial_censor(history, sftm_fit, administrative = NULL)
#' }
#' @export
artificial_censor <- function(history, sftm_fit, administrative = NULL) {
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
#' Fits a Kaplan-Meier curve for a one-row-per-subject pseudo-outcome, or a
#' landmark Cox model on transformed start-stop histories. The landmark model
#' can estimate random-censoring survival from the complete original history
#' and use the resulting IPCW in the transformed-time outcome Cox model.
#'
#' @param pseudo Output from [artificial_censor()].
#' @param covariates Optional one-row-per-subject data frame containing `id`
#'   and baseline or landmark-specific predictors. In the transformed-interval
#'   model, these columns are copied onto each subject's risk intervals.
#' @param formula A one-sided formula for a baseline model, or a counting-
#'   process formula such as
#'   `survival::Surv(u_start, u_stop, pseudo_event) ~ x + landmark_marker` for
#'   a transformed-time landmark Cox model.
#' @param censoring_model Optional full-history counting-process formula for
#'   random loss, such as
#'   `survival::Surv(tstart, tstop, random_censor) ~ x + treatment`. It must
#'   model random censoring only; administrative censoring is not an event.
#'   It may be `NULL` when no random loss occurs, but is required when `pseudo`
#'   contains any random-censored subjects. It is independent of whether
#'   `artificial_censor()` was given administrative ends.
#' @param landmark Original follow-up time for the transformed-time landmark
#'   Cox model.
#' @param subject_weights Optional positive finite weights named by subject ID.
#' @return A `tact_untreated_survival` object containing the fitted survival model,
#'   model support, and formula metadata.
#' @seealso [artificial_censor()], [rmst_benefit()]
#' @examples
#' pseudo <- data.frame(
#'   id = 1:4, pseudo_time = c(2, 3, 4, 5),
#'   pseudo_event = c(1, 0, 1, 0)
#' )
#' untreated_survival(pseudo)
#' \dontrun{
#' untreated <- untreated_survival(
#'   pseudo, covariates = landmark_covariates,
#'   formula = survival::Surv(u_start, u_stop, pseudo_event) ~ age + marker,
#'   censoring_model = survival::Surv(tstart, tstop, random_censor) ~
#'     age + marker + treatment,
#'   landmark = 2
#' )
#' }
#' @export
untreated_survival <- function(pseudo, covariates = NULL, formula = ~ 1,
                               censoring_model = NULL, landmark = 0,
                               subject_weights = NULL) {
  if (is.data.frame(pseudo) && "random_censored" %in% names(pseudo) &&
      any(pseudo$random_censored == 1L) && is.null(censoring_model)) {
    stop("Random loss to follow-up requires a full-history censoring_model.",
         call. = FALSE)
  }
  if (inherits(formula, "formula") && length(formula) == 3L) {
    if (is.null(attr(pseudo, "transformed_history"))) {
      stop("A counting-process formula requires output from artificial_censor().",
           call. = FALSE)
    }
    return(.fit_landmark_untreated_survival(
      pseudo, formula, censoring_model, landmark, subject_weights, covariates
    ))
  }
  if (!is.null(censoring_model)) {
    stop("censoring_model requires a transformed-time counting-process formula.",
         call. = FALSE)
  }
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop("formula must be one-sided or a counting-process Cox formula.",
         call. = FALSE)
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
  class(result) <- "tact_untreated_survival"
  result$validation_status <- "not validated"
  result
}

#' Print an untreated survival fit
#'
#' Displays the outcome model type, landmark, random-censoring adjustment,
#' follow-up support, and validation status. Cox model coefficients are also
#' shown when present.
#'
#' @param x An object returned by [untreated_survival()].
#' @param ... Reserved for future methods; currently unused.
#' @return `x`, invisibly.
#' @seealso [untreated_survival()]
#' @examples
#' pseudo <- data.frame(
#'   id = 1:4, pseudo_time = c(2, 3, 4, 5),
#'   pseudo_event = c(1, 0, 1, 0)
#' )
#' print(untreated_survival(pseudo))
#' @export
print.tact_untreated_survival <- function(x, ...) {
  model_type <- if (identical(x$kind, "km")) {
    "Kaplan-Meier"
  } else if (identical(x$kind, "cox") && !is.null(x$landmark)) {
    "landmark Cox"
  } else if (identical(x$kind, "cox")) {
    "Cox"
  } else {
    "unknown"
  }
  cat("TACT untreated survival fit\n")
  cat("Outcome model: ", model_type, "\n", sep = "")
  if (is.null(x$landmark)) {
    cat("Landmark: none\n")
  } else {
    cat("Landmark (original time): ", x$landmark, "\n", sep = "")
  }
  censoring_status <- if (is.null(x$censoring_fit)) {
    "not fitted"
  } else {
    "full-history IPCW fitted"
  }
  cat("Random-censoring adjustment: ", censoring_status, "\n", sep = "")
  if (!is.null(x$max_followup)) {
    cat("Maximum supported transformed follow-up: ", x$max_followup,
        "\n", sep = "")
  }
  validation_status <- if (is.null(x$validation_status)) {
    "not recorded"
  } else {
    x$validation_status
  }
  cat("Estimator validation status: ", validation_status, "\n", sep = "")
  if (identical(model_type, "Cox") || identical(model_type, "landmark Cox")) {
    coefficients <- stats::coef(x$fit)
    if (length(coefficients)) {
      cat("Outcome model coefficients:\n")
      print(coefficients)
    }
  }
  invisible(x)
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
#'   profile. For a landmark Cox fit from [untreated_survival()], it must equal
#'   the landmark used to fit that model.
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
  if (!inherits(untreated_fit, "tact_untreated_survival")) {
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
  landmark_fit <- !is.null(untreated_fit$landmark)
  if (landmark_fit && any(t0 != untreated_fit$landmark)) {
    stop("t0 must match the landmark used to fit untreated_fit.",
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
  profiles$t0 <- if (landmark_fit) 0 else t0

  if (untreated_fit$kind == "cox" && !landmark_fit) {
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
  result$t0 <- t0
  result$eta <- profiles$eta
  result$validation_status <- "not validated"
  result
}

.check_sftm_fit <- function(x) {
  if (!inherits(x, "tact_sftm_fit") || !isTRUE(x$converged) ||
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
