#' Transform observed follow-up to untreated time
#'
#' Computes the continuous-time SFTM transformation
#' `U(psi) = integral exp(eta(t) * treatment(t)) dt` over piecewise-constant
#' start-stop histories. The interval integral is exact when effect modifiers
#' and treatment are constant within each interval, as in [build_tvh()].
#'
#' This internal calculation is a model component. It does not fit or validate
#' the SFTM estimating equation.
#'
#' @param history Output from [build_tvh()]. It must be sorted by subject,
#'   interval start, and interval end.
#' @param psi A uniquely named finite numeric coefficient vector. Use
#'   `"(Intercept)"` or `"intercept"` for the intercept; other names must
#'   match numeric columns in `history`.
#' @param treatment_column Name of the binary treatment column in `history`.
#' @param id_column Name of the subject identifier column in `history`.
#'
#' @return A data frame with one row per subject and columns `id` and `U_psi`.
#'
#' @keywords internal
.sftm_transform_time <- function(history,
                                 psi,
                                 treatment_column = "treatment",
                                 id_column = "id") {
  required <- c(id_column, "tstart", "tstop", treatment_column)
  missing <- setdiff(required, names(history))
  if (length(missing)) {
    stop("history is missing columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  if (is.null(names(psi)) || anyNA(names(psi)) || any(!nzchar(names(psi))) ||
      anyDuplicated(names(psi))) {
    stop("psi must be a uniquely named numeric vector.", call. = FALSE)
  }
  if (!is.numeric(psi) || any(!is.finite(psi))) {
    stop("psi must contain finite numeric coefficients.", call. = FALSE)
  }
  treatment <- history[[treatment_column]]
  if (anyNA(treatment) || any(!treatment %in% c(0, 1))) {
    stop("Treatment history must be fully observed and coded 0/1.",
         call. = FALSE)
  }
  if (!is.numeric(history$tstart) || !is.numeric(history$tstop) ||
      any(!is.finite(history$tstart)) || any(!is.finite(history$tstop)) ||
      any(history$tstop <= history$tstart)) {
    stop("Each history interval must have finite tstart < tstop.",
         call. = FALSE)
  }

  id <- history[[id_column]]
  if (anyNA(id)) {
    stop("history identifiers must not be missing.", call. = FALSE)
  }
  ord <- order(id, history$tstart, history$tstop)
  if (!identical(ord, seq_along(ord))) {
    stop("history must be sorted by id, tstart, and tstop.", call. = FALSE)
  }
  by_id <- split(seq_len(nrow(history)), id, drop = TRUE)
  intercept_names <- intersect(names(psi), c("(Intercept)", "intercept"))
  covariates <- setdiff(names(psi), intercept_names)
  absent <- setdiff(covariates, names(history))
  if (length(absent)) {
    stop("No history columns found for coefficients: ",
         paste(absent, collapse = ", "), call. = FALSE)
  }
  if (length(covariates) &&
      any(!vapply(history[covariates], is.numeric, logical(1)))) {
    stop("Effect-modifier columns must be numeric.", call. = FALSE)
  }
  if (length(covariates) &&
      any(!is.finite(as.matrix(history[covariates])))) {
    stop("Effect-modifier history contains missing or non-finite values.",
         call. = FALSE)
  }

  intercept <- if (length(intercept_names)) unname(psi[intercept_names[1L]]) else 0
  eta <- rep(intercept, nrow(history))
  if (length(covariates)) {
    eta <- eta + drop(as.matrix(history[covariates]) %*% psi[covariates])
  }
  integrand <- exp(eta * treatment)
  if (any(!is.finite(integrand))) {
    stop("SFTM integrand overflowed; inspect psi and covariate scales.",
         call. = FALSE)
  }
  duration <- history$tstop - history$tstart
  transformed <- vapply(
    by_id,
    function(index) sum(duration[index] * integrand[index]),
    numeric(1)
  )
  data.frame(id = names(transformed), U_psi = unname(transformed),
             stringsAsFactors = FALSE, row.names = NULL)
}
