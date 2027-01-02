test_that("SFTM formula expansion retains model-matrix terms", {
  history <- data.frame(
    tstart = c(0, 1, 0), tstop = c(1, 2, 2), event = c(0, 1, 1),
    switch_event = c(1, 0, 0), x = factor(c("a", "b", "a")),
    z = c(1, 2, 3)
  )
  design <- tact:::.sftm_expand_formula(
    ~ x + I(z^2), history, "effect", response = FALSE,
    require_intercept = TRUE
  )

  expect_equal(length(design$columns), 2L)
  expect_equal(design$labels, c("(Intercept)", "xb", "I(z^2)"))
  expect_true(all(vapply(design$data[design$columns], is.numeric, logical(1))))
  expect_true(tact:::.sftm_is_surv_response(
    quote(survival::Surv(tstart, tstop, switch_event))
  ))
  intercept_only <- tact:::.sftm_expand_formula(
    ~ 1, history, "outcome", response = FALSE
  )
  expect_length(intercept_only$columns, 0L)
})

test_that("SFTM controls keep solver settings explicit", {
  control <- sftm_control(
    initial = c(0, 0), root_tol = 1e-6,
    outcome_regression = "inverse_weighted_response"
  )

  expect_s3_class(control, "tact_sftm_control")
  expect_equal(control$initial, c(0, 0))
  expect_equal(control$root_tol, 1e-6)
  expect_equal(control$outcome_regression, "inverse_weighted_response")
  expect_error(sftm_control(root_tol = 0), "finite positive")
})
