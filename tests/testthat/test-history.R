test_that("build_tvh reproduces the reviewed start-stop history conventions", {
  subjects <- data.frame(
    id = 1:5,
    time = c(8, 6, 5, 7, 4),
    event = c(1, 0, 1, 0, 1),
    treatment_time = c(3, 6, NA, 2, 4),
    x = c(0, 1, 0, 1, 0)
  )
  updates <- data.frame(
    id = c(1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5),
    time = c(0, 3, 5, 8, 0, 2, 6, 0, 2, 5, 0, 2, 4, 7, 0, 4),
    z = c(-1, 2, 4, 99, 1, 3, 99, 0, 1, 99, 2, 0, -1, 99, -2, 99)
  )
  expected <- data.frame(
    id = c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L, 5L),
    tstart = c(0, 3, 5, 0, 2, 0, 2, 0, 2, 4, 0),
    tstop = c(3, 5, 8, 2, 6, 2, 5, 2, 4, 7, 4),
    event = c(0L, 0L, 1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 1L),
    treatment = c(0, 1, 1, 0, 0, 0, 0, 0, 1, 1, 0),
    switch_event = c(1L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 0L, 0L, 0L),
    switch_terminal_tie = c(
      FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE
    ),
    x = c(0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0),
    z = c(-1, 2, 4, 1, 3, 0, 1, 2, 0, -1, -2)
  )

  history <- build_tvh(
    subjects, id, time, event, treatment_time,
    covariate_history = updates
  )
  observed <- as.data.frame(history)[names(expected)]
  rownames(observed) <- NULL

  expect_identical(observed, expected)
  expect_s3_class(history, "data.frame")
  expect_false(any(history$z == 99))
  expect_true(all(history$switch_event[history$switch_terminal_tie] == 0L))

  shuffled <- build_tvh(
    subjects[5:1, ], id, time, event, treatment_time,
    covariate_history = updates[nrow(updates):1, ]
  )
  shuffled <- as.data.frame(shuffled)[names(expected)]
  rownames(shuffled) <- NULL
  expect_identical(shuffled, expected)
})

test_that("build_tvh accepts explicit column strings and a custom update-time name", {
  subjects <- data.frame(
    person = c("a", "b"), followup = c(4, 3), failed = c(1, 0),
    started = c(2, NA), baseline = c(10, 20)
  )
  updates <- data.frame(
    person = c("a", "a", "b"), measured = c(0, 2, 0), value = c(1, 2, 3)
  )

  history <- build_tvh(
    subjects, "person", "followup", "failed", "started",
    covariate_history = updates, covariate_times = "measured"
  )

  expect_equal(history$id, c("a", "a", "b"))
  expect_equal(history$tstart, c(0, 2, 0))
  expect_equal(history$tstop, c(2, 4, 3))
  expect_equal(history$treatment, c(0, 1, 0))
  expect_equal(history$value, c(1, 2, 3))
})

test_that("a treatment initiation at time zero starts treated follow-up", {
  subjects <- data.frame(id = 1:2, time = c(2, 3), event = c(0, 1),
                       treatment_time = c(0, NA))
  history <- build_tvh(subjects, id, time, event, treatment_time)

  expect_equal(history$treatment, c(1L, 0L))
  # A time-zero update sets the initial state but has no (0, 0] event interval.
  expect_equal(history$switch_event, c(0L, 0L))
})

test_that("a missing initial covariate value stays visible in the history", {
  subjects <- data.frame(id = 1L, time = 5, event = 1L,
                       treatment_time = NA_real_)
  updates <- data.frame(id = 1L, time = c(2, 4), z = c(NA_real_, 3))
  history <- build_tvh(subjects, id, time, event, treatment_time,
                       covariate_history = updates)

  expect_equal(history$tstart, c(0, 4))
  expect_true(is.na(history$z[1]))
  expect_equal(history$z[2], 3)
})

test_that("build_tvh rejects malformed or inconsistent histories", {
  subjects <- data.frame(id = 1:2, time = c(4, 3), event = c(0, 1),
                       treatment_time = c(2, NA))
  updates <- data.frame(id = c(1, 1), time = c(0, 2), z = c(1, 2))

  expect_error(build_tvh(subjects[-1, ], id, time, event, treatment_time,
                         covariate_history = updates), "ids present in data")
  expect_error(build_tvh(rbind(subjects, subjects[1, ]), id, time, event,
                         treatment_time), "one nonmissing row per id")
  bad_time <- subjects
  bad_time$time[1] <- Inf
  expect_error(build_tvh(bad_time, id, time, event, treatment_time),
               "finite positive")
  bad_treatment <- subjects
  bad_treatment$treatment_time[1] <- 5
  expect_error(build_tvh(bad_treatment, id, time, event, treatment_time),
               "within \\[0, time\\]")
  expect_error(build_tvh(subjects, id, time, event, treatment_time,
                         covariate_history = rbind(updates, updates[1, ])),
               "one covariate record per id and measurement time")
  expect_error(build_tvh(subjects, id, time, event, treatment_time,
                         covariate_times = time),
               "only be used with covariate_history")
})
