# General estimating-equation fit for time-varying SFTM effect modifiers.
# This function is intentionally separate from scalar-special-case code, whose
# affine scalar/vector implementation is faster for the Yang special case.

.solve_sftm_equation <- function(score_function, initial, tol = 1e-7,
                                 maxit = 40L, jacobian_function = NULL) {
  beta <- as.numeric(initial)
  p <- length(beta)
  n_score <- 0L
  n_jacobian <- 0L
  n_newton_steps <- 0L
  eval_score <- function(x) {
    n_score <<- n_score + 1L
    score_function(x)
  }
  eval_jacobian <- function(x) {
    n_jacobian <<- n_jacobian + 1L
    if (is.null(jacobian_function)) {
      out <- matrix(NA_real_, p, p)
      for (j in seq_len(p)) {
        h <- 1e-5 * (1 + abs(x[j]))
        plus <- minus <- x
        plus[j] <- plus[j] + h
        minus[j] <- minus[j] - h
        out[, j] <- (eval_score(plus) - eval_score(minus)) / (2 * h)
      }
      out
    } else jacobian_function(x)
  }
  value <- eval_score(beta)
  trace <- list()
  newton_termination <- "iteration_limit"
  if (!is.null(jacobian_function) &&
      isTRUE(getOption("sftm.check_analytic_jacobian", FALSE))) {
    jac_analytic <- jacobian_function(beta)
    jac_numeric <- matrix(NA_real_, nrow = p, ncol = p)
    for (j in seq_len(p)) {
      h <- 1e-5 * (1 + abs(beta[j]))
      plus <- minus <- beta
      plus[j] <- plus[j] + h
      minus[j] <- minus[j] - h
      jac_numeric[, j] <- (eval_score(plus) - eval_score(minus)) / (2 * h)
    }
    scale <- max(1, abs(jac_numeric), na.rm = TRUE)
    discrepancy <- max(abs(jac_analytic - jac_numeric), na.rm = TRUE)
    if (!is.finite(discrepancy) || discrepancy > 1e-4 * scale) {
      stop("Analytic SFTM score Jacobian check failed (maximum difference = ",
           signif(discrepancy, 5), ").", call. = FALSE)
    }
  }
  for (iter in seq_len(maxit)) {
    if (any(!is.finite(value))) {
      newton_termination <- "nonfinite_score"
      break
    }
    norm0 <- max(abs(value))
    trace[[length(trace) + 1L]] <- data.frame(
      phase = "newton", iteration = iter - 1L,
      residual_norm = norm0, step_norm = NA_real_,
      accepted_fraction = NA_real_, stringsAsFactors = FALSE)
    if (norm0 <= tol) {
      break
    }
    n_newton_steps <- n_newton_steps + 1L
    jac <- eval_jacobian(beta)
    step <- tryCatch(as.vector(solve(jac, value)), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) {
      newton_termination <- "singular_or_nonfinite_newton_step"
      break
    }
    accepted <- FALSE
    fraction <- 1
    accepted_fraction <- NA_real_
    for (j in seq_len(25L)) {
      candidate <- beta - fraction * step
      candidate_score <- eval_score(candidate)
      if (all(is.finite(candidate_score)) &&
          max(abs(candidate_score)) < norm0) {
        beta <- candidate
        value <- candidate_score
        accepted <- TRUE
        accepted_fraction <- fraction
        break
      }
      fraction <- fraction / 2
    }
    trace[[length(trace)]]$step_norm <- sqrt(sum(step^2))
    trace[[length(trace)]]$accepted_fraction <- accepted_fraction
    if (!accepted) {
      newton_termination <- "line_search_failed"
      break
    }
  }

  value <- eval_score(beta)
  norm0 <- if (all(is.finite(value))) max(abs(value)) else Inf
  converged <- is.finite(norm0) && norm0 <= tol
  opt <- NULL
  optimizer_error <- NULL
  if (!converged) {
    objective_scale <- max(1, max(abs(value), na.rm = TRUE))
    objective <- function(candidate) {
      z <- eval_score(candidate)
      if (any(!is.finite(z))) return(.Machine$double.xmax / 16)
      z <- z / objective_scale
      if (max(abs(z)) > sqrt(.Machine$double.xmax / (16 * p))) {
        return(.Machine$double.xmax / 16)
      }
      sum(z^2)
    }
    gradient <- function(candidate) {
      z <- eval_score(candidate)
      if (any(!is.finite(z))) return(rep(0, p))
      j <- eval_jacobian(candidate)
      if (any(!is.finite(j))) return(rep(0, p))
      grad <- 2 * drop(crossprod(j / objective_scale,
                                 z / objective_scale))
      if (any(!is.finite(grad))) rep(0, p) else grad
    }
    opt <- tryCatch(stats::optim(beta, objective, gr = gradient, method = "BFGS",
      control = list(maxit = maxit * 10L, reltol = tol^2)), error = identity)
    if (inherits(opt, "error")) {
      optimizer_error <- conditionMessage(opt)
    } else {
      beta <- opt$par
      value <- eval_score(beta)
      norm0 <- if (all(is.finite(value))) max(abs(value)) else Inf
      converged <- is.finite(norm0) && norm0 <= tol
      trace[[length(trace) + 1L]] <- data.frame(
        phase = "bfgs", iteration = unname(opt$counts[1L]),
        residual_norm = norm0, step_norm = NA_real_,
        accepted_fraction = NA_real_, stringsAsFactors = FALSE)
    }
  }
  jac_final <- tryCatch(eval_jacobian(beta), error = function(e) NULL)
  svd_final <- if (!is.null(jac_final) && all(is.finite(jac_final))) {
    tryCatch(svd(jac_final), error = function(e) NULL)
  } else NULL
  list(root = beta, score = value, residual_norm = norm0,
       iterations = n_newton_steps, newton_steps = n_newton_steps,
       converged = converged, status = if (converged) "converged" else
         if (!is.null(optimizer_error)) "optimizer_error" else
           "residual_tolerance_not_met",
       newton_termination = newton_termination,
       trace = if (length(trace)) do.call(rbind, trace) else data.frame(),
       jacobian = jac_final,
       jacobian_singular_values = if (is.null(svd_final)) NULL else svd_final$d,
       jacobian_condition = if (is.null(svd_final) || min(svd_final$d) == 0) Inf else
         max(svd_final$d) / min(svd_final$d),
       jacobian_right_singular_vectors = if (is.null(svd_final)) NULL else svd_final$v,
       function_evaluations = n_score, jacobian_evaluations = n_jacobian,
       optim = if (is.null(opt) || inherits(opt, "error")) NULL else
         list(convergence = opt$convergence, message = opt$message,
              objective = opt$value, counts = opt$counts),
       optimizer_error = optimizer_error,
       optimizer_function_evaluations = if (is.null(opt) ||
         inherits(opt, "error")) NA_integer_ else unname(opt$counts[1L]),
       optimizer_gradient_evaluations = if (is.null(opt) ||
         inherits(opt, "error")) NA_integer_ else unname(opt$counts[2L]))
}


# Return the linear map from a response vector to the coefficients produced by
# qr.coef() for a fixed QR decomposition. This lets the augmented score cache
# the regression operation without materializing an n-by-n projection matrix.
.qr_response_operator <- function(qr_fit, response_multiplier) {
  n <- nrow(qr_fit$qr)
  p <- ncol(qr_fit$qr)
  rank <- qr_fit$rank
  operator <- matrix(0, nrow = p, ncol = n)
  if (rank > 0L) {
    q <- qr.Q(qr_fit)[, seq_len(rank), drop = FALSE]
    r <- qr.R(qr_fit)[seq_len(rank), seq_len(rank), drop = FALSE]
    operator[qr_fit$pivot[seq_len(rank)], ] <- backsolve(r, t(q))
  }
  sweep(operator, 2L, response_multiplier, `*`)
}

#' Prepare reusable treatment and censoring nuisance fits
#'
#' Fit the treatment-switch and censoring Cox models once for reuse across
#' effect or outcome-regression variants. The cache is tied to the history rows
#' and covariates used to fit those models.
#'
#' @param history Output from [build_tvh()].
#' @param treatment_covariates Covariates in the treatment-switch Cox model.
#' @param censoring_covariates Covariates in the censoring Cox model.
#' @return A reusable nuisance-fit object accepted by
#'   the internal score preparation code.
#' @keywords internal
prepare_sftm_nuisance <- function(history,
                                  treatment_covariates = character(),
                                  censoring_covariates = treatment_covariates) {
  required <- c("id", "tstart", "tstop", "event", "switch_event", "treatment")
  missing <- setdiff(required, names(history))
  if (length(missing)) stop("history is missing columns: ",
                            paste(missing, collapse = ", "), call. = FALSE)
  covariates <- unique(c(treatment_covariates, censoring_covariates))
  absent <- setdiff(covariates, names(history))
  if (length(absent)) stop("Unknown nuisance-model covariates: ",
                            paste(absent, collapse = ", "), call. = FALSE)
  if (anyNA(history$id) || anyNA(history$treatment) ||
      any(!history$treatment %in% c(0, 1))) {
    stop("id must be complete and treatment must be coded 0/1.", call. = FALSE)
  }
  if (any(history$tstop <= history$tstart) ||
      any(!is.finite(history$tstart)) || any(!is.finite(history$tstop))) {
    stop("History intervals must have finite tstart < tstop.", call. = FALSE)
  }
  index <- split(seq_len(nrow(history)), as.character(history$id))
  ids <- names(index)
  terminal <- vapply(index, function(ii) ii[which.max(history$tstop[ii])], integer(1))
  terminal_time <- history$tstop[terminal]
  terminal_event <- as.integer(history$event[terminal])
  switch_time <- vapply(index, function(ii) {
    jj <- ii[history$switch_event[ii] == 1L]
    if (length(jj)) history$tstop[jj[1L]] else Inf
  }, numeric(1))
  v_time <- pmin(terminal_time, switch_time)

  censor_event <- integer(nrow(history))
  censor_event[terminal] <- 1L - terminal_event
  censor_history <- history
  censor_history$censor_event <- censor_event
  th <- history[history$tstart < v_time[match(as.character(history$id), ids)],,
                drop = FALSE]
  th$tstop <- pmin(th$tstop, v_time[match(as.character(th$id), ids)])
  th$switch_event <- as.integer(th$switch_event == 1L &
                                  th$tstop == v_time[match(as.character(th$id), ids)])
  switch_fit <- .fit_counting_process_cox(th, "switch_event", treatment_covariates)
  censor_fit <- .fit_counting_process_cox(censor_history, "censor_event",
                                          censoring_covariates)

  kc <- stats::predict(censor_fit, type = "survival", side = "left")
  if (any(!is.finite(kc)) || any(kc <= 0)) {
    stop("Censoring survival estimates are nonpositive or non-finite.",
         call. = FALSE)
  }
  key_columns <- unique(c(required, covariates))
  structure(list(
    history_key = history[, key_columns, drop = FALSE],
    treatment_covariates = treatment_covariates,
    censoring_covariates = censoring_covariates,
    index = index,
    ids = ids,
    terminal = terminal,
    terminal_time = terminal_time,
    terminal_event = terminal_event,
    switch_time = switch_time,
    v_time = v_time,
    treatment_history = th,
    censor_history = censor_history,
    switch_fit = switch_fit,
    censor_fit = censor_fit,
    censor_survival = kc
  ), class = "tact_sftm_nuisance_cache")
}

#' Prepare the SFTM estimating equation without solving it
#'
#' Uses the same model arguments as the internal fit helper, excluding
#' `initial` and `root_tol`. Nuisance fitting and risk-set preparation occur
#' once. The returned functions accept a coefficient vector in the order
#' given by `coefficient_names`. The score is normalized by subject count.
#'
#' @return A `tact_sftm_score` list with `score`, analytic `jacobian`, and
#'   `transformed_outcome` functions, coefficient names, nuisance fits,
#'   censoring survival, and model settings. Transformed outcomes are named
#'   by subject ID; align by ID when comparing with other interfaces.
#' @keywords internal
prepare_sftm_score <- function(history,
                                 effect_covariates = character(),
                                 treatment_covariates = character(),
                                 censoring_covariates = treatment_covariates,
                                 outcome_model_covariates = character(),
                                 initial_treatment = NULL,
                                 instrument = c("simple", "optimal"),
                                 estimate_outcome_model = TRUE,
                                 outcome_regression = c("weighted_least_squares",
                                                        "inverse_weighted_response"),
                                 score_engine = c("cached_linear", "direct"),
                                 nuisance_cache = NULL) {
  required <- c("id", "tstart", "tstop", "event", "switch_event", "treatment")
  missing <- setdiff(required, names(history))
  if (length(missing)) stop("history is missing columns: ",
                            paste(missing, collapse = ", "), call. = FALSE)
  if (!is.null(initial_treatment) &&
      (length(initial_treatment) != 1L || !initial_treatment %in% c(0, 1))) {
    stop("initial_treatment must be NULL, 0, or 1.", call. = FALSE)
  }
  instrument <- match.arg(instrument)
  outcome_regression <- match.arg(outcome_regression)
  score_engine <- match.arg(score_engine)
  all_covariates <- unique(c(effect_covariates, treatment_covariates,
                             censoring_covariates, outcome_model_covariates))
  absent <- setdiff(all_covariates, names(history))
  if (length(absent)) stop("Unknown model covariates: ",
                           paste(absent, collapse = ", "), call. = FALSE)
  if (anyNA(history$id) || anyNA(history$treatment) ||
      any(!history$treatment %in% c(0, 1))) {
    stop("id must be complete and treatment must be coded 0/1.", call. = FALSE)
  }
  if (any(history$tstop <= history$tstart) ||
      any(!is.finite(history$tstart)) || any(!is.finite(history$tstop))) {
    stop("History intervals must have finite tstart < tstop.", call. = FALSE)
  }

  effect_formula <- if (length(effect_covariates)) {
    stats::reformulate(effect_covariates)
  } else stats::as.formula("~ 1")
  effect_design <- stats::model.matrix(effect_formula, data = history)
  if (nrow(effect_design) != nrow(history) || any(!is.finite(effect_design))) {
    stop("Effect-modifier design contains missing or non-finite values.",
         call. = FALSE)
  }
  coefficient_names <- colnames(effect_design)
  p <- ncol(effect_design)

  index <- split(seq_len(nrow(history)), as.character(history$id))
  ids <- names(index)
  initial_states <- vapply(index, function(ii) {
    ii[which.min(history$tstart[ii])][1L]
  }, integer(1))
  initial_states <- history$treatment[initial_states]
  if (length(unique(initial_states)) != 1L) {
    stop("All subjects must share the same treatment state at time zero.",
         call. = FALSE)
  }
  inferred_initial <- unname(initial_states[1L])
  if (is.null(initial_treatment)) {
    initial_treatment <- inferred_initial
  } else if (as.integer(initial_treatment) != inferred_initial) {
    stop("initial_treatment conflicts with the observed history at time zero.",
         call. = FALSE)
  }
  if (is.null(nuisance_cache)) {
    nuisance_cache <- prepare_sftm_nuisance(
      history,
      treatment_covariates = treatment_covariates,
      censoring_covariates = censoring_covariates
    )
  }
  if (!inherits(nuisance_cache, "tact_sftm_nuisance_cache")) {
    stop("nuisance_cache must be created by prepare_sftm_nuisance().",
         call. = FALSE)
  }
  key_columns <- unique(c(required, treatment_covariates, censoring_covariates))
  if (!identical(nuisance_cache$treatment_covariates, treatment_covariates) ||
      !identical(nuisance_cache$censoring_covariates, censoring_covariates) ||
      !identical(nuisance_cache$history_key,
                 history[, key_columns, drop = FALSE])) {
    stop("nuisance_cache does not match this history and nuisance specification.",
         call. = FALSE)
  }
  index <- nuisance_cache$index
  ids <- nuisance_cache$ids
  terminal <- nuisance_cache$terminal
  terminal_time <- nuisance_cache$terminal_time
  terminal_event <- nuisance_cache$terminal_event
  switch_time <- nuisance_cache$switch_time
  v_time <- nuisance_cache$v_time
  th <- nuisance_cache$treatment_history
  switch_fit <- nuisance_cache$switch_fit
  censor_fit <- nuisance_cache$censor_fit
  kc <- nuisance_cache$censor_survival

  outcome_formula <- if (length(outcome_model_covariates)) {
    stats::reformulate(outcome_model_covariates)
  } else stats::as.formula("~ 1")
  outcome_design <- stats::model.matrix(outcome_formula, data = history)
  if (nrow(outcome_design) != nrow(history) || any(!is.finite(outcome_design))) {
    stop("Outcome-model design contains missing or non-finite values.",
         call. = FALSE)
  }
  switch_times <- switch_fit$jumps$time
  switch_info <- lapply(switch_times, function(at) {
    risk <- v_time >= at
    risk_ids <- ids[risk]
    trows <- .history_row_at(th, switch_fit$index, risk_ids,
                             rep(at, length(risk_ids)))
    yrows <- .history_row_at(history, index, risk_ids,
                             rep(at, length(risk_ids)))
    if (any(trows == 0L) || any(yrows == 0L)) {
      stop("Could not map a treatment risk-set history row.", call. = FALSE)
    }
    lp <- stats::predict(switch_fit, newdata = th[trows, , drop = FALSE],
                          type = "lp")
    c_state <- as.numeric(history$treatment[yrows] == initial_treatment)
    if (instrument == "optimal") c_state <- c_state * exp(-lp)
    if (estimate_outcome_model) {
      train <- risk & terminal_event == 1L
      train_ids <- ids[train]
      train_rows <- .history_row_at(history, index, train_ids,
                                    rep(at, length(train_ids)))
      risk_outcome_design <- outcome_design[yrows, , drop = FALSE]
      train_ipcw <- 1 / kc[match(train_ids, ids)]
      train_sqrt_weight <- if (outcome_regression == "weighted_least_squares") {
        sqrt(train_ipcw)
      } else rep(1, length(train_ipcw))
      train_response_multiplier <- if (outcome_regression == "weighted_least_squares") {
        train_sqrt_weight
      } else train_ipcw
      train_outcome_qr <- if (length(train_ids)) {
        qr(outcome_design[train_rows, , drop = FALSE] * train_sqrt_weight)
      } else NULL
    } else {
      train_ids <- character()
      train_rows <- integer()
      risk_outcome_design <- train_outcome_qr <- NULL
      train_sqrt_weight <- train_response_multiplier <- numeric()
    }
    list(time = at, risk = risk, risk_ids = risk_ids, trows = trows,
         yrows = yrows, lp = lp, c_state = c_state,
         dN = as.numeric(switch_time[match(risk_ids, ids)] == at),
         dH0 = switch_fit$jumps$dH0[match(at, switch_fit$jumps$time)],
         dM = as.numeric(switch_time[match(risk_ids, ids)] == at) -
           exp(lp) * switch_fit$jumps$dH0[match(at, switch_fit$jumps$time)],
         train_ids = train_ids, train_rows = train_rows,
         risk_effect_design = effect_design[yrows, , drop = FALSE],
         risk_outcome_design = risk_outcome_design,
         train_outcome_qr = train_outcome_qr,
         train_sqrt_weight = train_sqrt_weight,
         train_response_multiplier = train_response_multiplier)
  })
  event_weight <- ifelse(terminal_event == 1L,
                         1 / kc[match(ids, names(kc))], 0)
  duration <- history$tstop - history$tstart
  treatment <- history$treatment
  id_index <- lapply(index, function(ii) ii)
  subject_group <- match(as.character(history$id), ids)
  aggregate_intervals <- function(x) {
    out <- rowsum(as.matrix(x), subject_group, reorder = TRUE)
    out[as.character(seq_along(ids)), , drop = FALSE]
  }

  # Without outcome regression the score is linear in U(psi). Aggregate the
  # martingale-design weights once rather than traversing every risk set at
  # every root iteration.
  if (!estimate_outcome_model) {
    martingale_design <- matrix(0, nrow = length(ids), ncol = p)
    for (z in switch_info) {
      rows <- match(z$risk_ids, ids)
      contribution <- z$risk_effect_design * (z$dM * z$c_state)
      martingale_design[rows, ] <- martingale_design[rows, , drop = FALSE] +
        contribution
    }
    switch_info <- NULL
  }

  use_cached_score_map <- estimate_outcome_model &&
    score_engine == "cached_linear"
  if (use_cached_score_map) {
    score_map <- matrix(0, nrow = p, ncol = length(ids))
    for (z in switch_info) {
      risk_index <- match(z$risk_ids, ids)
      score_weight <- event_weight[risk_index] * z$dM * z$c_state
      score_map[, risk_index] <- score_map[, risk_index, drop = FALSE] +
        t(z$risk_effect_design * score_weight)
      if (length(z$train_ids)) {
        outcome_operator <- .qr_response_operator(
          z$train_outcome_qr, z$train_response_multiplier
        )
        outcome_projection <- crossprod(
          z$risk_effect_design,
          z$risk_outcome_design * score_weight
        ) %*% outcome_operator
        train_index <- match(z$train_ids, ids)
        score_map[, train_index] <- score_map[, train_index, drop = FALSE] -
          outcome_projection
      }
    }
  }

  score_function <- function(beta) {
    eta <- drop(effect_design %*% beta)
    if (any(!is.finite(eta)) || any(abs(eta) > 700)) return(rep(NA_real_, p))
    integrand <- exp(eta * treatment)
    transformed <- drop(aggregate_intervals(duration * integrand))
    names(transformed) <- ids
    if (use_cached_score_map) {
      return(drop(score_map %*% transformed / length(ids)))
    }
    if (!estimate_outcome_model) {
      return(drop(crossprod(event_weight * transformed, martingale_design) /
                    length(ids)))
    }
    individual <- matrix(0, nrow = length(ids), ncol = p)
    for (s in seq_along(switch_info)) {
      z <- switch_info[[s]]
      mean_u <- rep(0, length(z$risk_ids))
      if (estimate_outcome_model && length(z$train_ids)) {
        y <- transformed[match(z$train_ids, names(transformed))]
        coef <- tryCatch(qr.coef(z$train_outcome_qr,
                                 y * z$train_response_multiplier),
                         error = function(e) NULL)
        if (!is.null(coef) && length(coef)) {
          coef[!is.finite(coef)] <- 0
          mean_u <- drop(z$risk_outcome_design %*% coef)
        }
      }
      residual <- transformed[match(z$risk_ids, names(transformed))] - mean_u
      multiplier <- residual * z$dM * z$c_state
      individual[match(z$risk_ids, ids), ] <-
        individual[match(z$risk_ids, ids), , drop = FALSE] +
        z$risk_effect_design * multiplier
    }
    drop(crossprod(event_weight, individual) / length(ids))
  }

  jacobian_function <- function(beta) {
    eta <- drop(effect_design %*% beta)
    if (any(!is.finite(eta)) || any(abs(eta) > 700)) {
      return(matrix(NA_real_, nrow = p, ncol = p))
    }
    integrand <- exp(eta * treatment)
    interval_gradient <- effect_design *
      (duration * integrand * treatment)
    transformed_gradient <- aggregate_intervals(interval_gradient)
    if (use_cached_score_map) {
      return(score_map %*% transformed_gradient / length(ids))
    }
    if (!estimate_outcome_model) {
      jac <- matrix(0, nrow = p, ncol = p)
      for (k in seq_len(p)) {
        jac[, k] <- drop(crossprod(event_weight * transformed_gradient[, k],
                                  martingale_design) / length(ids))
      }
      return(jac)
    }

    jac <- matrix(0, nrow = p, ncol = p)
    for (z in switch_info) {
      residual_gradient <- transformed_gradient[match(z$risk_ids, ids), ,
                                                drop = FALSE]
      if (length(z$train_ids)) {
        train_gradient <- transformed_gradient[match(z$train_ids, ids), ,
                                               drop = FALSE]
        coef_gradient <- tryCatch(
          qr.coef(z$train_outcome_qr,
                  train_gradient * z$train_response_multiplier),
          error = function(e) NULL
        )
        if (!is.null(coef_gradient)) {
          coef_gradient <- as.matrix(coef_gradient)
          coef_gradient[!is.finite(coef_gradient)] <- 0
          residual_gradient <- residual_gradient -
            z$risk_outcome_design %*% coef_gradient
        }
      }
      score_weight <- event_weight[match(z$risk_ids, ids)] * z$dM * z$c_state /
        length(ids)
      jac <- jac + crossprod(z$risk_effect_design,
                             residual_gradient * score_weight)
    }
    jac
  }

  transformed_outcome <- function(beta) {
    eta <- drop(effect_design %*% beta)
    out <- drop(aggregate_intervals(duration * exp(eta * treatment)))
    stats::setNames(out, ids)
  }
  structure(list(score = score_function, jacobian = jacobian_function,
    transformed_outcome = transformed_outcome,
    coefficient_names = coefficient_names, effect_design = effect_design,
    instrument = instrument, estimate_outcome_model = estimate_outcome_model,
    outcome_regression = outcome_regression, score_engine = score_engine,
    switch_model = switch_fit$fit, censor_model = censor_fit$fit,
    censor_survival = kc, n = length(ids)), class = "tact_sftm_score")
}

#' Fit a continuous-time SFTM with time-varying effect modifiers
#'
#' The current implementation evaluates the full transformed outcome for each
#' candidate coefficient vector. Effect modifiers may change within a subject.
#' The treatment and censoring Cox models may use separate time-varying
#' covariates from those modifying the SFTM effect. The full estimator has not
#' been validated; the score, augmentation target, and root-selection behavior
#' remain under review.
#'
#' @param history Output from [build_tvh()].
#' @param effect_covariates Covariates in `eta(t)`, each of which may vary over
#'   time. The model includes an intercept.
#' @param treatment_covariates Covariates in the treatment-switch Cox model.
#' @param censoring_covariates Covariates in the censoring Cox model.
#' @param outcome_model_covariates Covariates for the weighted regression of
#'   the transformed outcome among observed failures at risk at each switch
#'   time. Set to `character()` to use an intercept-only regression.
#' @param initial_treatment Treatment state before time zero (0 for initiation,
#'   1 for discontinuation). If `NULL`, infer it from the first history row for
#'   each subject; all subjects must have the same initial state.
#' @param instrument `simple` uses the predictable pre-switch state as the
#'   scalar martingale weight; `optimal` multiplies it by the inverse relative
#'   treatment hazard.
#' @param estimate_outcome_model Include the conditional transformed-outcome
#'   regression augmentation.
#' @param outcome_regression `weighted_least_squares` fits observed transformed
#'   outcomes with inverse-censoring weights. `inverse_weighted_response`
#'   regresses the inverse-censoring-weighted outcome, as stated in the paper
#'   supplement.
#' @param score_engine `cached_linear` precomputes the augmented score as a
#'   linear map of the transformed outcome. `direct` evaluates the score by
#'   traversing switch-time risk sets and is retained as a reference path.
#' @param nuisance_cache Optional object from [prepare_sftm_nuisance()] to
#'   reuse treatment and censoring fits across analyses on the same history.
#' @param initial Starting values for the coefficient vector. Defaults to zero.
#' @param root_tol Residual tolerance for the estimating equation.
#'
#' @return A list with the named coefficient vector, transformed outcomes,
#'   nuisance model fits, censoring survival estimates, and root diagnostics.
#' @keywords internal
# Fit using exactly the same prepared equation exposed for diagnostics.
fit_sftm_gestimation <- function(history,
                                 effect_covariates = character(),
                                 treatment_covariates = character(),
                                 censoring_covariates = treatment_covariates,
                                 outcome_model_covariates = character(),
                                 initial_treatment = NULL,
                                 instrument = c("simple", "optimal"),
                                 estimate_outcome_model = TRUE,
                                 outcome_regression = c("weighted_least_squares",
                                                        "inverse_weighted_response"),
                                 score_engine = c("cached_linear", "direct"),
                                 nuisance_cache = NULL,
                                 initial = NULL,
                                 root_tol = 1e-7) {
  instrument <- match.arg(instrument)
  outcome_regression <- match.arg(outcome_regression)
  score_engine <- match.arg(score_engine)
  equation <- prepare_sftm_score(history, effect_covariates, treatment_covariates,
    censoring_covariates, outcome_model_covariates, initial_treatment,
    instrument, estimate_outcome_model, outcome_regression, score_engine,
    nuisance_cache)
  p <- length(equation$coefficient_names)
  if (is.null(initial)) initial <- rep(0, p)
  if (length(initial) != p || any(!is.finite(initial))) {
    stop("initial must have one finite value per effect coefficient.", call. = FALSE)
  }
  root <- .solve_sftm_equation(equation$score, initial, tol = root_tol,
                               jacobian_function = equation$jacobian)
  if (!root$converged) {
    condition <- structure(
      list(message = paste0("SFTM estimating equation did not converge; maximum residual = ",
                            signif(root$residual_norm, 6), "."),
           call = NULL, root_diagnostics = root),
      class = c("tact_sftm_nonconvergence", "error", "condition"))
    stop(condition)
  }
  names(root$root) <- equation$coefficient_names
  eta <- drop(equation$effect_design %*% root$root)
  list(psi = root$root, exp_psi = exp(root$root[1L]), exp_eta = exp(eta),
       transformed_outcome = equation$transformed_outcome(root$root),
       score_at_estimate = root$score, root_diagnostics = root,
       instrument = instrument, estimate_outcome_model = estimate_outcome_model,
       outcome_regression = outcome_regression,
       switch_model = equation$switch_model, censor_model = equation$censor_model,
       censor_survival = equation$censor_survival, n = equation$n)
}
