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
  ), class = c("tact_sftm_fit", "list"))
  administrative <- data.frame(id = 1:6, admin_end = history$tstop)

  pseudo <- artificial_censor(history, sftm_fit, administrative)
  untreated <- untreated_survival(pseudo)
  profiles <- data.frame(
    id = 1:3, modifier = c(-1, 0, 1)
  )
  benefit <- rmst_benefit(sftm_fit, untreated, profiles,
                          t0 = 0, horizon = 1)

  expect_s3_class(untreated, "tact_untreated_survival")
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

  expect_s3_class(model, "tact_untreated_survival")
  expect_equal(model$kind, "cox")
  expect_equal(length(model$covariate_names), 1L)
  expect_equal(model$validation_status, "not validated")
})

test_that("random loss is retained and adjusted with full-history IPCW", {
  history <- data.frame(
    id = c(1, 2, 2, 3, 3, 4, 4),
    tstart = c(0, 0, 2, 0, 2, 0, 2),
    tstop = c(1, 2, 3, 2, 4, 2, 4),
    event = c(0, 0, 1, 0, 1, 0, 0),
    switch_event = 0, treatment = 0
  )
  design <- tact:::.sftm_expand_formula(
    ~ 1, history, "effect", response = FALSE, require_intercept = TRUE
  )
  sftm_fit <- structure(list(
    converged = TRUE, psi = c("(Intercept)" = 0),
    effect_terms = design$terms, effect_xlevels = design$xlevels,
    effect_contrasts = design$contrasts
  ), class = c("tact_sftm_fit", "list"))
  administrative <- data.frame(id = 1:4, admin_end = rep(4, 4))

  pseudo <- artificial_censor(history, sftm_fit, administrative)
  expect_equal(pseudo$random_censored, c(1L, 0L, 0L, 0L))
  expect_equal(pseudo$administratively_censored, c(0L, 0L, 0L, 1L))
  expect_equal(pseudo$pseudo_time[1], 1)
  landmark_covariates <- data.frame(
    id = 1:4, marker = c(0, -1, 1, 0.5)
  )

  untreated <- untreated_survival(
    pseudo,
    covariates = landmark_covariates,
    formula = survival::Surv(u_start, u_stop, pseudo_event) ~ 1,
    censoring_model = survival::Surv(tstart, tstop, random_censor) ~ 1,
    landmark = 0
  )
  expect_error(
    untreated_survival(
      pseudo,
      formula = survival::Surv(u_start, u_stop, pseudo_event) ~ 1
    ),
    "full-history censoring_model"
  )
  after_censor_jump <- untreated$outcome_data$id == 2 &
    untreated$outcome_data$ipcw_time == 2
  expect_equal(untreated$censoring_fit$jumps$time, 1)
  expect_equal(untreated$outcome_data$case_weight[after_censor_jump],
               exp(1 / 4), tolerance = 1e-10)
  expect_equal(untreated$outcome_data$marker[after_censor_jump], -1)

  benefit <- rmst_benefit(
    sftm_fit, untreated, data.frame(id = 2, marker = -1),
    t0 = 0, horizon = 1
  )
  expect_equal(benefit$benefit, 0, tolerance = 1e-10)
})
