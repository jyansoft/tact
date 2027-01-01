test_that("tvcoxph returns hand-calculable Breslow hazard increments", {
  history <- data.frame(
    id = c(1L, 2L, 3L),
    tstart = c(0, 0, 0),
    tstop = c(2, 5, 4),
    event = c(1L, 0L, 1L)
  )
  fit <- tvcoxph(survival::Surv(tstart, tstop, event) ~ 1, history)

  expect_equal(fit$jumps$time, c(2, 4))
  expect_equal(fit$jumps$dH0, c(1 / 3, 1 / 2))
  expect_null(coef(fit))
})

test_that("tvcoxph cumulative hazard predictions respect history and jump sides", {
  history <- data.frame(
    id = c(1L, 2L, 3L),
    tstart = c(0, 0, 0),
    tstop = c(2, 5, 4),
    event = c(1L, 0L, 1L)
  )
  fit <- tvcoxph(survival::Surv(tstart, tstop, event) ~ 1, history)

  expect_equal(unname(predict(fit, type = "cumhaz")),
               c(1 / 3, 5 / 6, 5 / 6))
  times <- c("1" = 2, "2" = 5, "3" = 4)
  left <- predict(fit, type = "cumhaz", times = times,
                  side = "left")
  expect_equal(unname(left), c(0, 5 / 6, 1 / 3))
  expect_equal(unname(predict(fit, type = "survival", times = times,
                              side = "right")),
               exp(-c(1 / 3, 5 / 6, 5 / 6)))
})

test_that("tvcoxph rejects malformed counting-process histories", {
  history <- data.frame(
    id = c(1L, 1L), tstart = c(0, 1), tstop = c(2, 3), event = c(0L, 1L)
  )
  overlapping <- rbind(history, history[1, ])

  expect_error(
    tvcoxph(survival::Surv(tstart, tstop, event) ~ 1, overlapping),
    "overlap"
  )
  no_events <- transform(history, event = 0L)
  expect_error(
    tvcoxph(survival::Surv(tstart, tstop, event) ~ 1, no_events),
    "No events"
  )
})
