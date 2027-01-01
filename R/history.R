#' Build a time-varying history for SFTM analyses
#'
#' Creates start-stop intervals from one subject-level record per person and
#' an optional long table of time-varying covariate updates. Covariate values
#' are carried forward from each measurement time. Intervals use the
#' `(start, stop]` convention: an update at an interval endpoint applies
#' after that endpoint. A treatment initiation tied with the terminal event
#' time is treated as unobserved (terminal-first ordering). The resulting
#' covariate paths are piecewise constant; smooth paths such as `log(time)`
#' are not represented exactly by this builder.
#'
#' The subject-level input may contain any baseline covariates; all columns
#' other than the selected identifier, follow-up time, event, and treatment
#' time are retained. In the long covariate table, every column other than the
#' identifier and measurement-time column is treated as a time-varying
#' covariate.
#'
#' @param data A data frame with exactly one row per subject. It contains the
#'   selected identifier, terminal follow-up time, event indicator, treatment
#'   initiation time, and any baseline covariates.
#' @param id Identifier column in `data` and `covariate_history`. Supply a
#'   column name as a string or an unquoted column name.
#' @param time Follow-up end time column in `data`. Values must be finite and
#'   positive. Supply a string or an unquoted column name.
#' @param event Terminal event indicator column in `data`, coded `0` or `1`
#'   without missing values. Supply a string or an unquoted column name.
#' @param treatment_time First treatment initiation time column in `data`.
#'   Use `NA` when initiation does not occur during observed follow-up. A time
#'   equal to follow-up is retained as a terminal tie and does not create an
#'   observed initiation. Supply a string or an unquoted column name.
#' @param covariate_history Optional long data frame with one row per
#'   measurement, the same identifier column, a measurement-time column, and
#'   one or more time-varying covariates. Measurements after terminal follow-up
#'   are ignored by the interval construction. Values are held constant
#'   between measurement times.
#' @param covariate_times Measurement-time column in `covariate_history`.
#'   Supply a string or an unquoted column name. Defaults to `"time"`.
#'
#' @return A data frame with `id`, `tstart`, `tstop`, `event`, `treatment`,
#'   `switch_event`, and `switch_terminal_tie`, together with the supplied
#'   baseline and time-varying covariates. Rows are sorted by identifier and
#'   interval start. `event` marks terminal events and `switch_event` marks an
#'   observed first treatment initiation.
#'
#' @seealso [survival::tmerge()] for the counting-process interval conventions
#'   used to construct the result.
#'
#' @examples
#' subjects <- data.frame(
#'   subject = 1:3,
#'   followup = c(8, 6, 5),
#'   failed = c(1, 0, 1),
#'   treated_at = c(3, 6, NA),
#'   age_group = c("older", "younger", "older")
#' )
#' updates <- data.frame(
#'   subject = c(1, 1, 2, 2, 3),
#'   measured_at = c(0, 5, 0, 2, 0),
#'   marker = c(1.2, 1.8, 0.9, 1.1, 1.5)
#' )
#' tvh <- build_tvh(subjects, subject, followup, failed, treated_at,
#'   covariate_history = updates, covariate_times = measured_at)
#' head(tvh)
#'
#' @export
build_tvh <- function(data, id, time, event, treatment_time,
                      covariate_history = NULL, covariate_times = NULL) {
  id_name <- .tvh_column_name(substitute(id), "id")
  time_name <- .tvh_column_name(substitute(time), "time")
  event_name <- .tvh_column_name(substitute(event), "event")
  treatment_time_name <- .tvh_column_name(
    substitute(treatment_time), "treatment_time"
  )
  measurement_time_expr <- substitute(covariate_times)
  measurement_time_name <- if (identical(measurement_time_expr, quote(NULL))) {
    "time"
  } else {
    .tvh_column_name(measurement_time_expr, "covariate_times")
  }
  if (is.null(covariate_history) &&
      !identical(measurement_time_expr, quote(NULL))) {
    stop("covariate_times can only be used with covariate_history.",
         call. = FALSE)
  }

  .tvh_validate_frame(data, "data")
  required <- c(id_name, time_name, event_name, treatment_time_name)
  if (anyDuplicated(required)) {
    stop("id, time, event, and treatment_time must name distinct columns.",
         call. = FALSE)
  }
  missing <- setdiff(required, names(data))
  if (length(missing)) {
    stop("data is missing selected columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  if (!nrow(data)) {
    stop("data must contain at least one subject.", call. = FALSE)
  }
  if (anyNA(data[[id_name]]) || anyDuplicated(data[[id_name]])) {
    stop("data must contain one nonmissing row per id.", call. = FALSE)
  }
  followup <- data[[time_name]]
  if (!is.numeric(followup) || anyNA(followup) ||
      any(!is.finite(followup)) || any(followup <= 0)) {
    stop("time must contain finite positive follow-up times.", call. = FALSE)
  }
  event_status <- data[[event_name]]
  if (!(is.numeric(event_status) || is.logical(event_status)) ||
      anyNA(event_status) || any(!event_status %in% c(0, 1))) {
    stop("event must be coded 0/1 with no missing values.", call. = FALSE)
  }
  treatment_at <- data[[treatment_time_name]]
  if (!is.numeric(treatment_at)) {
    stop("treatment_time must be numeric, with NA for no observed initiation.",
         call. = FALSE)
  }
  observed_treatment <- !is.na(treatment_at)
  if (any(!is.finite(treatment_at[observed_treatment])) ||
      any(treatment_at[observed_treatment] < 0) ||
      any(treatment_at[observed_treatment] > followup[observed_treatment])) {
    stop("Nonmissing treatment_time values must fall within [0, time].",
         call. = FALSE)
  }

  output_reserved <- c("id", "tstart", "tstop", "event", "treatment",
                       "switch_event", "switch_terminal_tie")
  baseline_columns <- setdiff(names(data), c(id_name, event_name))
  conflicts <- intersect(baseline_columns, output_reserved)
  if (length(conflicts)) {
    stop("data contains columns reserved for the history output: ",
         paste(conflicts, collapse = ", "), call. = FALSE)
  }

  base <- data
  if (id_name != "id") {
    base$id <- base[[id_name]]
    base[[id_name]] <- NULL
  }
  base$.tvh_event_status <- as.integer(event_status)
  base$.tvh_treatment_time <- treatment_at
  base$.tvh_time <- followup
  if (event_name != ".tvh_event_status") {
    base[[event_name]] <- NULL
  }
  base$.tvh_terminal_tie <- !is.na(treatment_at) & treatment_at == followup

  history <- survival::tmerge(
    data1 = base,
    data2 = base,
    id = id,
    event = event(.tvh_time, .tvh_event_status),
    tstart = 0,
    tstop = .tvh_time
  )

  switches <- base[!is.na(base$.tvh_treatment_time) &
                     !base$.tvh_terminal_tie,
                   c("id", ".tvh_treatment_time"), drop = FALSE]
  if (nrow(switches)) {
    switches$.tvh_switch_value <- 1L
    switches$.tvh_switch_event <- 1L
    names(switches)[names(switches) == ".tvh_treatment_time"] <- "time"
    history <- survival::tmerge(
      data1 = history,
      data2 = switches,
      id = id,
      switch_event = event(time, .tvh_switch_event),
      treatment = tdc(time, .tvh_switch_value, init = 0L)
    )
  } else {
    history$treatment <- 0L
    history$switch_event <- 0L
  }

  if (!is.null(covariate_history)) {
    .tvh_validate_frame(covariate_history, "covariate_history")
    history_required <- c(id_name, measurement_time_name)
    history_missing <- setdiff(history_required, names(covariate_history))
    if (length(history_missing)) {
      stop("covariate_history is missing selected columns: ",
           paste(history_missing, collapse = ", "), call. = FALSE)
    }
    covariate_names <- setdiff(names(covariate_history),
                               c(id_name, measurement_time_name))
    if (!length(covariate_names)) {
      stop("covariate_history must contain at least one covariate column.",
           call. = FALSE)
    }
    conflicts <- intersect(covariate_names, names(history))
    if (length(conflicts)) {
      stop("Covariate names conflict with existing history columns: ",
           paste(conflicts, collapse = ", "), call. = FALSE)
    }
    update_ids <- covariate_history[[id_name]]
    update_times <- covariate_history[[measurement_time_name]]
    if (anyNA(update_ids) || any(!update_ids %in% data[[id_name]])) {
      stop("covariate_history must use nonmissing ids present in data.",
           call. = FALSE)
    }
    if (!is.numeric(update_times) || anyNA(update_times) ||
        any(!is.finite(update_times)) || any(update_times < 0)) {
      stop("covariate_times must contain finite nonnegative measurement times.",
           call. = FALSE)
    }
    update_key <- data.frame(id = update_ids, time = update_times)
    if (anyDuplicated(update_key)) {
      stop("At most one covariate record per id and measurement time is supported.",
           call. = FALSE)
    }

    updates <- covariate_history[c(id_name, measurement_time_name,
                                   covariate_names)]
    names(updates)[names(updates) == id_name] <- "id"
    names(updates)[names(updates) == measurement_time_name] <- "time"
    update_ops <- stats::setNames(lapply(covariate_names, function(name) {
      substitute(tdc(time, VALUE), list(VALUE = as.name(name)))
    }), covariate_names)
    update_call <- as.call(c(
      list(quote(survival::tmerge)),
      list(data1 = quote(history), data2 = quote(updates), id = quote(id)),
      update_ops
    ))
    history <- eval(update_call, envir = environment())
  }

  names(history)[names(history) == ".tvh_event_status"] <- "event_status"
  history$event_status <- NULL
  names(history)[names(history) == ".tvh_terminal_tie"] <- "switch_terminal_tie"
  history$.tvh_treatment_time <- NULL
  history$.tvh_time <- NULL
  history <- history[order(history$id, history$tstart, history$tstop), ,
                     drop = FALSE]
  rownames(history) <- NULL
  history
}

.tvh_column_name <- function(expr, argument) {
  if (is.character(expr) && length(expr) == 1L && !is.na(expr)) {
    name <- expr
  } else if (is.symbol(expr)) {
    name <- as.character(expr)
  } else {
    stop("`", argument, "` must be a single column name or string.",
         call. = FALSE)
  }
  if (!nzchar(name)) {
    stop("`", argument, "` must not be an empty column name.", call. = FALSE)
  }
  name
}

.tvh_validate_frame <- function(x, argument) {
  if (!is.data.frame(x)) {
    stop("`", argument, "` must be a data frame.", call. = FALSE)
  }
  if (anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x))) {
    stop("`", argument, "` must have unique, nonempty column names.",
         call. = FALSE)
  }
  invisible(x)
}
