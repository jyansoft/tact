# Shared Cox fitting and prediction for supplied start-stop histories.
# Covariate expansion belongs to data preparation (for example tmerge/tdc).

# Locate the row active immediately before t, using (tstart, tstop] intervals.
.history_row_at <- function(history, indices_by_id, ids, times) {
  out <- integer(length(ids))
  id_chr <- as.character(ids)
  if (length(times) && all(times == times[1L])) {
    active <- which(history$tstart < times[1L] & history$tstop >= times[1L])
    selected <- active[match(id_chr, as.character(history$id[active]))]
    selected[is.na(selected)] <- 0L
    return(as.integer(selected))
  }
  for (key in unique(id_chr)) {
    pos <- which(id_chr == key)
    rows <- indices_by_id[[key]]
    if (is.null(rows)) next
    rows <- rows[order(history$tstart[rows], history$tstop[rows])]
    stops <- history$tstop[rows]
    left <- findInterval(times[pos], stops)
    j <- pmax(1L, left)
    at_boundary <- left > 0L & times[pos] == stops[j]
    advance <- left > 0L & !at_boundary
    j[advance] <- j[advance] + 1L
    j <- pmin(j, length(rows))
    valid <- times[pos] > history$tstart[rows[j]] &
      times[pos] <= history$tstop[rows[j]]
    out[pos[valid]] <- rows[j[valid]]
  }
  out
}

.tvcoxph_intervals <- function(data, id, start, stop) {
  missing <- setdiff(c(id, start, stop), names(data))
  if (length(missing)) {
    stop("Missing history columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  intervals <- data.frame(id = as.character(data[[id]]),
                          tstart = data[[start]], tstop = data[[stop]])
  if (!nrow(intervals) || anyNA(intervals$id) ||
      !is.numeric(intervals$tstart) || !is.numeric(intervals$tstop) ||
      any(!is.finite(intervals$tstart)) || any(!is.finite(intervals$tstop)) ||
      any(intervals$tstart < 0 | intervals$tstart >= intervals$tstop)) {
    stop("Histories need nonmissing IDs and finite intervals with 0 <= start < stop.",
         call. = FALSE)
  }
  index <- split(seq_len(nrow(intervals)), intervals$id)
  index <- lapply(index, function(ii) {
    ii <- ii[order(intervals$tstart[ii], intervals$tstop[ii])]
    if (length(ii) > 1L &&
        any(intervals$tstart[ii[-1L]] < intervals$tstop[ii[-length(ii)]])) {
      stop("History intervals overlap within a subject.", call. = FALSE)
    }
    ii
  })
  list(data = intervals, index = index)
}

#' Fit a Cox model to a supplied time-varying covariate history
#'
#' Wraps survival::coxph() with Breslow ties. Both SFTM nuisance models use
#' this function; their risk-set histories are prepared by their callers.
#' Fitting retains exact input times (timefix = FALSE), matching prediction
#' and SFTM risk sets. Intended ties must have equal input times.
#'
#' @param formula A survival::Surv(start, stop, event) formula with three
#'   column names on the left and ordinary covariate terms on the right.
#'   Transformations, interactions, and factors on the right are supported.
#' @param data One row per `(start, stop]` interval. Covariates are held
#'   constant within each row; an update at a boundary applies to the interval
#'   beginning at that boundary. Missing model values fail.
#' @param id Name of the subject identifier column.
#' @param ties Currently only "breslow", as required by the SFTM score.
#' @param weights Optional positive finite case weights, one per input row.
#'
#' @return A `tact_tvcoxph` object with the coxph fit, uncentered baseline hazard
#'   increments in jumps, and history metadata. Baseline hazards are obtained
#'   from survival::basehaz(), rather than a second implementation of Breslow
#'   estimation. No extrapolation or covariate expansion is performed here.
#'
#' @seealso [build_tvh()] for constructing interval histories and
#'   [predict.tact_tvcoxph()] for linear predictor, cumulative hazard, and survival
#'   predictions.
#'
#' @examples
#' intervals <- data.frame(
#'   id = 1:4,
#'   tstart = 0,
#'   tstop = c(2, 3, 4, 5),
#'   failed = c(1, 0, 1, 0),
#'   marker = c(0, 1, 1, 0)
#' )
#' fit <- tvcoxph(survival::Surv(tstart, tstop, failed) ~ marker, intervals)
#' coef(fit)
#' predict(fit, type = "survival", side = "left")
#'
#' @export
tvcoxph <- function(formula, data, id = "id", ties = "breslow",
                    weights = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.data.frame(data) || length(id) != 1L || !is.character(id) ||
      is.na(id)) {
    stop("Supply a two-sided formula, a data frame, and an ID column name.",
         call. = FALSE)
  }
  response <- formula[[2L]]
  if (!is.call(response) || length(response) != 4L ||
      !(identical(response[[1L]], quote(Surv)) ||
        identical(response[[1L]], quote(survival::Surv))) ||
      !all(vapply(as.list(response)[-1L], is.symbol, logical(1)))) {
    stop("Use Surv(start, stop, event) with three column names.", call. = FALSE)
  }
  columns <- vapply(as.list(response)[-1L], as.character, character(1))
  missing <- setdiff(c(columns, id), names(data))
  if (length(missing)) {
    stop("Missing model columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  special <- intersect(all.names(formula[[3L]]),
                       c("strata", "cluster", "offset", "tt", "frailty"))
  if (length(special)) {
    stop("Unsupported Cox special terms: ", paste(special, collapse = ", "),
         ". Supply expanded covariates for this unstratified model.", call. = FALSE)
  }
  if (!identical(ties, "breslow")) {
    stop("tvcoxph currently requires Breslow ties.", call. = FALSE)
  }
  if (!is.null(weights) &&
      (!is.numeric(weights) || length(weights) != nrow(data) ||
       any(!is.finite(weights) | weights <= 0))) {
    stop("weights must be NULL or one positive finite value per input row.",
         call. = FALSE)
  }
  event <- data[[columns[3L]]]
  if (!(is.numeric(event) || is.logical(event)) || anyNA(event) ||
      any(!event %in% c(0, 1))) {
    stop("The event indicator must be 0/1 with no missing values.", call. = FALSE)
  }
  if (!any(event == 1L)) stop("No events available for Cox estimation.", call. = FALSE)
  history <- .tvcoxph_intervals(data, id, columns[1L], columns[2L])

  # Supply Surv locally without attaching survival or altering the caller's
  # formula environment. All other formula variables retain their scope.
  formula_environment <- new.env(parent = environment(formula))
  formula_environment$Surv <- survival::Surv
  environment(formula) <- formula_environment
  fit_args <- list(
    formula = formula, data = data, ties = ties, x = TRUE, y = TRUE,
    model = TRUE, singular.ok = FALSE, na.action = stats::na.fail,
    control = survival::coxph.control(timefix = FALSE)
  )
  if (!is.null(weights)) fit_args$weights <- weights
  fit <- do.call(survival::coxph, fit_args)
  if (!identical(attr(fit$y, "type"), "counting")) {
    stop("A counting-process survival response is required.", call. = FALSE)
  }
  # Keep supplied times exact in fitting, prediction, and the SFTM risk sets.
  # coxph's default timefix can otherwise merge distinct nearby events.
  # Intended ties must be represented by equal times in the input history.
  event_rows <- which(event == 1L)
  event_times <- sort(unique(history$data$tstop[event_rows]))
  baseline <- survival::basehaz(fit, centered = FALSE)
  increments <- c(baseline$hazard[1L], diff(baseline$hazard))
  at <- match(event_times, baseline$time)
  jumps <- data.frame(time = event_times, dH0 = increments[at])
  if (anyNA(at) || any(!is.finite(jumps$dH0)) || any(jumps$dH0 <= 0)) {
    stop("Nonpositive or non-finite baseline hazard increments.", call. = FALSE)
  }
  terminal <- vapply(history$index, function(ii) max(history$data$tstop[ii]),
                     numeric(1))
  structure(list(
    fit = fit, jumps = jumps, baseline_hazard = baseline,
    index = history$index, intervals = history$data, data = data,
    id_column = id, start_column = columns[1L], stop_column = columns[2L],
    event_column = columns[3L], event_rows = event_rows,
    event_times = event_times, terminal = terminal, ties = ties,
    weights = weights
  ), class = "tact_tvcoxph")
}

#' Predict from a fitted time-varying Cox model
#'
#' @param object A `tact_tvcoxph` object returned by [tvcoxph()].
#' @param newdata Interval data, or NULL for the fitted histories. For hazard
#'   predictions, include ID, start, stop, and model covariates. The event
#'   column is not required.
#' @param type "lp" returns one zero-reference linear predictor per row.
#'   "cumhaz" and "survival" return one named value per subject, integrating
#'   baseline jumps over that subject's supplied at-risk intervals. Gaps in
#'   the supplied histories contribute no exposure. No future covariate path
#'   is invented.
#' @param times Evaluation times. Default: each subject's final stop. Supply
#'   one common time, one time per subject in names(object$index) order (or
#'   the newdata ID order after splitting), or a named vector matched by ID.
#' @param side "right" includes jumps at times; "left" excludes them.
#'   SFTM censoring weights use the latter, G_C(T-).
#' @param ... Reserved; additional arguments are rejected.
#'
#' @seealso [tvcoxph()] for fitting and [build_tvh()] for constructing
#'   start-stop histories.
#'
#' @examples
#' intervals <- data.frame(
#'   id = 1:4,
#'   tstart = 0,
#'   tstop = c(2, 3, 4, 5),
#'   failed = c(1, 0, 1, 0),
#'   marker = c(0, 1, 1, 0)
#' )
#' fit <- tvcoxph(survival::Surv(tstart, tstop, failed) ~ marker, intervals)
#' predict(fit, type = "cumhaz", side = "left")
#'
#' @export
predict.tact_tvcoxph <- function(object, newdata = NULL,
                            type = c("lp", "cumhaz", "survival"),
                            times = NULL, side = c("right", "left"), ...) {
  type <- match.arg(type)
  side <- match.arg(side)
  if (length(list(...))) stop("Unused prediction arguments.", call. = FALSE)
  if (is.null(newdata)) newdata <- object$data
  lp <- if (length(stats::coef(object$fit))) {
    as.numeric(stats::predict(object$fit, newdata = newdata, type = "lp",
                               reference = "zero", na.action = stats::na.fail))
  } else rep(0, nrow(newdata))
  if (any(!is.finite(lp))) stop("Non-finite Cox linear predictions.", call. = FALSE)
  if (type == "lp") return(lp)
  history <- .tvcoxph_intervals(newdata, object$id_column,
                                object$start_column, object$stop_column)
  ids <- names(history$index)
  terminal <- vapply(history$index, function(ii) max(history$data$tstop[ii]),
                     numeric(1))
  entry <- vapply(history$index, function(ii) min(history$data$tstart[ii]),
                  numeric(1))
  if (is.null(times)) times <- terminal
  if (!is.numeric(times) || any(!is.finite(times))) {
    stop("Prediction times must be finite numbers.", call. = FALSE)
  }
  if (!is.null(names(times))) {
    if (anyDuplicated(names(times)) || !setequal(names(times), ids)) {
      stop("Named prediction times must match the subject IDs.", call. = FALSE)
    }
    times <- times[ids]
  } else if (length(times) == 1L) {
    times <- rep(times, length(ids))
  }
  if (length(times) != length(ids) || any(times < entry | times > terminal)) {
    stop("Supply one time per subject within their observed history.", call. = FALSE)
  }
  cumulative <- stats::setNames(numeric(length(ids)), ids)
  for (i in seq_along(ids)) {
    use <- if (side == "left") object$jumps$time < times[i] else
      object$jumps$time <= times[i]
    at <- object$jumps$time[use]
    rows <- .history_row_at(history$data, history$index,
                            rep(ids[i], length(at)), at)
    observed <- rows > 0L
    cumulative[i] <- sum(object$jumps$dH0[use][observed] * exp(lp[rows[observed]]))
  }
  if (type == "survival") exp(-cumulative) else cumulative
}

#' @export
coef.tact_tvcoxph <- function(object, ...) stats::coef(object$fit, ...)

#' @export
vcov.tact_tvcoxph <- function(object, ...) stats::vcov(object$fit, ...)

# Character-column adapter retained for the SFTM's covariate-list interface.
# Both nuisance models dispatch to the same public fitting function.
.fit_counting_process_cox <- function(history, event_column, covariates) {
  formula <- stats::reformulate(
    if (length(covariates)) sprintf("`%s`", covariates) else "1",
    response = sprintf("survival::Surv(tstart, tstop, `%s`)", event_column)
  )
  model <- tvcoxph(formula, data = history, id = "id")
  model$covariates <- covariates
  model
}
