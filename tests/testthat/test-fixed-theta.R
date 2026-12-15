test_that("standard models fix theta", {
  for (model in list(stm, dstm)) {
    fit <- model(AirPassengers, h=3, level=NULL)
    expect_identical(unname(fit$par["theta", 1]), 2)
    expect_identical(fit$states[[1]]$theta, 2)
  }
})

test_that("fixed theta preserves regressor positions", {
  x <- cbind(sin(1:147), cos(1:147))
  for (model in list(stm, dstm)) {
    fit <- model(AirPassengers, h=3, level=NULL, xreg=x, opt.method="L-BFGS-B")
    expect_identical(unname(fit$par["theta", 1]), 2)
    manual <- model(AirPassengers, h=3, level=NULL, xreg=x,
                    par_ini=c(50, .4, 3, -2), estimation=FALSE)
    expect_equal(as.numeric(manual$par), c(50, .4, 2, 3, -2))
    expect_equal(manual$states[[1]]$beta, c(3, -2))
  }
})

test_that("all standard bootstrap components use exactly theta = 2", {
  set.seed(42)
  for (model in list(bagged_stm, bagged_dstm)) {
    fit <- model(AirPassengers, h=3, num_bootstrap=3)
    expect_identical(vapply(fit$states, function(s) s$theta, 0), rep(2, 3))
  }
})
