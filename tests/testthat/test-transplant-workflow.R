test_that("public transplant workflow carries fitted formula designs", {
  history <- data.frame(
    id = 1:6, tstart = 0, tstop = c(2, 3, 2, 4, 3, 5),
    event = c(1, 0, 1, 0, 1, 0), switch_event = 0,
    treatment = 0, modifier = c(-1, 0, 1, -1, 0, 1)
  )
  effect <- tact:::.sftm_expand_formula(
    ~ modifier, history, "effect", response = FALSE,
    require_intercept = TRUE
  )
  sftm_fit <- structure(list(
    converged = TRUE, psi = c("(Intercept)" = 0, "modifier" = 0.1),
    effect_terms = effect$terms, effect_xlevels = effect$xlevels,
    effect_contrasts = effect$contrasts, validation_status = "not validated"
  ), class = c("sftm_fit", "list"))
  administrative <- data.frame(id = 1:6, admin_end = history$tstop)

  pseudo <- artificial_censor(history, sftm_fit, administrative)
  untreated <- untreated_survival(pseudo)
  profiles <- data.frame(
    id = 1:3, modifier = c(-1, 0, 1)
  )
  benefit <- rmst_benefit(sftm_fit, untreated, profiles,
                          t0 = 0, horizon = 1)

  expect_s3_class(untreated, "untreated_survival")
  expect_equal(nrow(pseudo), 6L)
  expect_equal(nrow(benefit), 3L)
  expect_equal(benefit$validation_status, rep("not validated", 3))
  expect_equal(benefit$eta, c(-0.1, 0, 0.1))
  expect_true(all(is.finite(benefit$benefit)))
})

test_that("untreated_survival supports a baseline Cox formula", {
  pseudo <- data.frame(
    id = 1:8, pseudo_time = c(1, 2, 2, 3, 3, 4, 4, 5),
    pseudo_event = c(1, 1, 0, 1, 0, 1, 0, 0)
  )
  covariates <- data.frame(id = 1:8, marker = c(-2, -1, 0, 1, 2, -1, 0, 1))

  model <- untreated_survival(pseudo, covariates, formula = ~ marker)

  expect_s3_class(model, "untreated_survival")
  expect_equal(model$kind, "cox")
  expect_equal(length(model$covariate_names), 1L)
  expect_equal(model$validation_status, "not validated")
})
