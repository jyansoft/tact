test_that("the interval transform is exact for piecewise-constant histories", {
  history <- data.frame(
    id = c(1L, 1L, 1L, 2L),
    tstart = c(0, 2, 4, 0),
    tstop = c(2, 4, 7, 3),
    treatment = c(0, 1, 1, 0),
    x = c(0, 0, 1, 2)
  )
  psi <- c("(Intercept)" = log(2), x = log(3))

  transformed <- tact:::.sftm_transform_time(history, psi)

  expect_equal(transformed$id, c("1", "2"))
  expect_equal(transformed$U_psi, c(24, 3))
})

test_that("zero effect coefficients return observed follow-up time", {
  history <- data.frame(
    id = c(1L, 1L, 2L),
    tstart = c(0, 2, 0),
    tstop = c(2, 5, 4),
    treatment = c(0, 1, 0),
    x = c(1, 3, 2)
  )

  transformed <- tact:::.sftm_transform_time(
    history, c("(Intercept)" = 0, x = 0)
  )

  expect_equal(transformed$U_psi, c(5, 4))
})
