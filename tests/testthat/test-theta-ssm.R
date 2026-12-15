test_that("dynamic states agree with expanding least squares", {
  y <- c(10, 12, 11, 15, 14, 18, 17, 21, 20, 23)
  initial <- list(alpha=.4, theta=2, dynamic=TRUE, ell=5)
  for (n in 2:length(y)) {
    t <- seq_len(n)
    fit <- theta_ssm(initial, y=y[t])
    expect_equal(c(fit$state$A, fit$state$B), unname(coef(lm(y[t] ~ t))))
    expect_equal(fit$state$avg, mean(y[t]))
  }
})
test_that("simulation and projection obey the same state equations", {
  y <- ts(c(10, 12, 11, 15, 14, 18, 17, 21, 20, 23))
  # Reference forecasts from direct OLS trend fits with zero future noise.
  fixed <- c(22.19959, 22.90565, 23.61171, 24.31777)
  updating <- c(22.19959, 22.81169, 23.39085, 23.94117)
  for (model in list(otm, dotm)) {
    fit <- model(y, h=4, par_ini=c(5,.4,2), estimation=FALSE, level=NULL)
    state <- fit$states[[1]]
    expected <- if (state$dynamic) updating else fixed
    expect_equal(round(as.numeric(fit$mean), 5), expected)
    state$sd <- 0
    expect_equal(theta_ssm(state, h=4, draws=3), matrix(as.numeric(fit$mean), 4, 3))
  }
})
test_that("static paths propagate earlier innovations only through the level", {
  fit <- otm(AirPassengers, h=4, level=NULL, s_test=FALSE,
             par_ini=c(5,.4,2), estimation=FALSE)
  set.seed(2026)
  e <- rnorm(4, sd=fit$states[[1]]$sd)
  expected <- as.numeric(fit$mean) + e + .4*c(0,cumsum(e)[1:3])
  set.seed(2026)
  expect_equal(as.numeric(theta_ssm(fit$states[[1]], 4, draws=1)), expected)
})
