test_that("all four models retain defaults and expose optimisation diagnostics", {
  for (model in list(stm, otm, dstm, dotm)) {
    fit <- model(AirPassengers, level=NULL)
    expect_identical(model(AirPassengers, level=NULL, control=list()), fit)
    short <- model(AirPassengers, level=NULL, control=list(maxit=5))
    expect_equal(short$convergence, 1)
    expect_named(short$counts, c("function", "gradient"))
    expect_lt(short$counts[["function"]], fit$counts[["function"]])
    expect_match(short$message, "maxit")
    expect_output(print(summary(short)), "Optimiser code 1")
    fixed <- model(AirPassengers, level=NULL, estimation=FALSE)
    expect_true(is.na(fixed$convergence))
    expect_true(all(is.na(fixed$counts)))
    expect_null(fixed$message)
  }
})

test_that("bounded optimisation forwards control and preserves the optimiser message", {
  fit <- dotm(AirPassengers, level=NULL, opt.method="L-BFGS-B",
              control=list(maxit=1, parscale=c(100, 1, 1)))
  expect_equal(fit$convergence, 1)
  expect_true(nzchar(fit$message))
  expect_identical(summary(fit)$counts, fit$counts)
  expect_identical(summary(fit)$message, fit$message)
  expect_error(stm(AirPassengers, control=list(10)), "named list")
  expect_error(otm(AirPassengers, control=list(fnscale=-1)), "positive")
})
