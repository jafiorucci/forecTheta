test_that("only automatic near-zero powers are set to zero", {
  for (fn in list(stm, otm, dstm, dotm)) {
    fit <- fn(AirPassengers, lambda="auto", level=NULL)
    logfit <- fn(AirPassengers, lambda=0, level=NULL)
    expect_identical(fit$lambda, 0)
    expect_equal(fit$mean, logfit$mean)
    expect_identical(fn(AirPassengers, lambda=0.005, level=NULL)$lambda, 0.005)
  }
})

test_that("bagged models use the original training power for every fit", {
  power <- forecast::BoxCox.lambda(Nile, lower=0, upper=1)
  for (fn in list(bagged_stm, bagged_otm, bagged_dstm, bagged_dotm)) {
    set.seed(42)
    fit <- fn(Nile, lambda="auto", num_bootstrap=3)
    expect_equal(fit$bootstrap$lambda, rep(power, 3))
    set.seed(42)
    fixed <- fn(Nile, lambda=power, num_bootstrap=3)
    expect_equal(fit$mean, fixed$mean)
    expect_equal(fit$lower, fixed$lower)
    expect_equal(fit$upper, fixed$upper)
  }
})
