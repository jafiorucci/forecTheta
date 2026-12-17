test_that("compiled recursion reproduces the 3.2.0 R reference and RNG stream", {
  y <- as.numeric(AirPassengers)
  for (dynamic in c(FALSE, TRUE)) for (theta in c(1, 2, 1e10))
    for (alpha in c(.1, .5, .99)) {
      initial <- list(n=length(y), alpha=alpha, theta=theta, dynamic=dynamic,
                      A=90, B=2.5, ell=56)
      ref <- theta_ssm_reference(initial, y=y)
      fit <- theta_ssm(initial, y=y)
      expect_equal(fit, ref, tolerance=1e-12)
      state <- fit$state
      state$sd <- 2.5
      for (draws in c(0L, 1L, 100L)) {
        set.seed(84)
        expected <- theta_ssm_reference(state, h=18, draws=draws)
        rng <- .Random.seed
        set.seed(84)
        actual <- theta_ssm(state, h=18, draws=draws)
        expect_identical(.Random.seed, rng)
        expect_equal(actual, expected, tolerance=1e-12)
      }
    }
})

test_that("native interface checks dimensions before reading data", {
  p <- rep(1, 7)
  expect_error(.Call(C_theta_ssm, p, c(5L, 4L, 0L, 1L), as.double(1:5)),
               "Invalid series")
  expect_error(.Call(C_theta_ssm, p, c(1L, 1L, -1L, 1L), NULL),
               "Invalid series")
  expect_error(.Call(C_theta_ssm, p[1:4], c(1L, 1L, 0L, 1L), NULL),
               "Invalid state")
})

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
  expect_equal(as.numeric(simulate(fit, 4, seed=2026)), expected)
})
