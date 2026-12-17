test_that("dynamic selection uses the fitted likelihood and simulates only the winner", {
  set.seed(84)
  fit <- auto.theta(AirPassengers, h=12)
  tab <- fit$selection
  expect_identical(tab$model, c("dstm","dotm"))
  expect_false(fit$approximate)
  expect_equal(tab$n, c(142,142))
  expect_equal(tab$df, c(3,4))
  expect_equal(tab$AICc, tab$AIC + 2*tab$df*(tab$df+1)/(tab$n-tab$df-1))
  expect_identical(fit$selected, tab$model[which.min(tab$AICc)])
  expect_equal(tab$logLik[tab$selected], as.numeric(logLik(fit)))
  set.seed(84)
  direct <- get(fit$selected)(AirPassengers, h=12)
  expect_identical(fit$matForec.sample, direct$matForec.sample)
  expect_identical(fit$mean, direct$mean)
  expect_equal(forecast::forecast(fit, h=3)$mean, window(fit$mean, end=c(1961,3)))
  expect_identical(auto.theta(AirPassengers, ic="BIC", level=NULL)$selected,
                   tab$model[which.min(tab$BIC)])
})

test_that("static selection preserves the full sample and shares the transformation", {
  fit <- auto.theta(AirPassengers, models=c("STM","OTM"), lambda="auto",
                    level=NULL, ic="aic")
  tab <- fit$selection
  expect_equal(tab$n, c(144,144))
  expect_null(fit$matForec.sample)
  expect_equal(fit$lambda, 0)
  expect_equal(tab$AIC[tab$selected], AIC(fit))
  expect_equal(tab$BIC[tab$selected], BIC(fit))
  expect_identical(fit$selected, tab$model[which.min(tab$AIC)])
})

test_that("mixed selection scores a common window without changing the fit", {
  expect_warning(fit <- auto.theta(Nile, models="all", level=NULL), "approximate")
  tab <- fit$selection
  expect_true(fit$approximate)
  expect_equal(tab$n, rep(98,4))
  expect_equal(sum(tab$selected), 1)
  for (i in 1:4) {
    control <- if (tab$retried[i]) list(maxit=5000) else list()
    f <- get(tab$model[i])(Nile, level=NULL, control=control)
    expect_equal(tab$convergence[i], f$convergence)
    e <- residuals(f)[3:100]
    expect_equal(tab$logLik[i], -49*(log(2*pi*mean(e^2))+1))
    if (tab$selected[i]) {
      expect_identical(logLik(fit), logLik(f))
      expect_identical(fit$par, f$par)
    }
  }
  x <- cbind(sin(1:149))
  expect_warning(b <- auto.theta(AirPassengers, models=c("stm","dstm"),
    s_test=TRUE, lambda=0, xreg=x, level=NULL), "approximate")
  raw <- log(AirPassengers)
  seasonal <- decompose(raw, type="multiplicative")$seasonal
  f <- stm(AirPassengers, s_test=TRUE, lambda=0, xreg=x, level=NULL)
  e <- ((raw-log(f$fitted))/seasonal)[3:144]
  expect_equal(b$selection$logLik[1], -71*(log(2*pi*mean(e^2))+1))
})

test_that("selection handles retries, invalid candidates and undefined scores", {
  fit <- auto.theta(Nile, control=list(maxit=1), level=NULL)
  expect_true(all(fit$selection$retried))
  expect_equal(fit$convergence, 0)
  expect_error(auto.theta(Nile, control=list(maxit=1), retry=FALSE), "No converged")
  expect_error(auto.theta(Nile, models="bagged_dotm"), "distinct")
  expect_error(auto.theta(Nile, models=c("stm","STM")), "distinct")
  expect_error(auto.theta(Nile, estimation=FALSE), "estimation")
  expect_error(auto.theta(Nile, retry=NA), "retry")
  expect_error(auto.theta(Nile, ic="mse"))
  expect_error(auto.theta(Nile, bogus=1), "named arguments")
  f <- dstm(Nile, level=NULL)
  f$likelihood$n <- 4
  expect_equal(theta_scores(f,FALSE,NULL)$AICc, Inf)
})
