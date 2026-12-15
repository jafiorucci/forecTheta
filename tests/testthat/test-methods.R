test_that("methods preserve horizon, scale and model dynamics", {
  for (f in list(stm,dstm,otm,dotm)) {
    x <- f(AirPassengers,h=2,lambda=0,level=95)
    expect_equal(nobs(x),144L)
    expect_equal(fitted(x)+residuals(x),AirPassengers)
    expect_true(is.finite(as.numeric(logLik(x))))
    expect_equal(forecast::forecast(x)$mean,x$mean)
    expect_equal(forecast::forecast(x,h=5,level=NULL)$mean,
                 f(AirPassengers,h=5,lambda=0,level=NULL)$mean)
    expect_equal(simulate(x,4,seed=2),simulate(x,4,seed=2))
    expect_equal(nrow(generics::augment(x)),144L)
    expect_equal(generics::tidy(x)$term,names(coef(x)))
    expect_equal(generics::glance(x)$nobs,144L)
    expect_equal(nrow(forecast::accuracy(x,c(450,420))),2L)
  }
})
test_that("future regressors enter forecasts and simulations", {
  x <- stm(ts(1:20+sin(1:20)),h=2,par_ini=c(1,.4,3),
           xreg=matrix(0,22),estimation=FALSE)
  expect_equal(as.numeric(forecast::forecast(x,xreg=matrix(1,2))$mean-x$mean),c(3,3))
  expect_equal(as.numeric(simulate(x,2,1,matrix(1,2))-simulate(x,2,1)),c(3,3))
  expect_error(forecast::forecast(x,h=3),"xreg")
})
test_that("bootstrap uses the block size and supports extension", {
  bag <- function(k) {
    set.seed(8)
    bagged_dotm(AirPassengers, h=2,num_bootstrap=3,bs_bootstrap=k)
  }
  x <- bag(3)
  expect_false(isTRUE(all.equal(x$mean,bag(10)$mean)))
  expect_equal(length(forecast::forecast(x,h=4)$mean),4L)
  expect_error(logLik(x),"likelihood")
  expect_equal(length(forecast::forecast(stheta(AirPassengers),h=7)$mean),7L)
  expect_error(dotm(AirPassengers,h=0),"positive")
  expect_false(seasonal_test(ts(1:15,frequency=12)))
})
test_that("terminal states continue fixed and dynamic trends on the same scale", {
  for (f in list(stm,dstm,otm,dotm)) {
    fit <- f(AirPassengers,h=3,level=NULL)
    expect_equal(forecast::forecast(fit,h=6)$mean,
                 f(AirPassengers,h=6,level=NULL)$mean)
    info <- fit$likelihood
    expect_equal(as.numeric(logLik(fit)),sum(dnorm(
      tail(fit$residuals,info$n) / tail(decompose(AirPassengers,type="multiplicative")$seasonal,info$n),
      sd=sqrt(info$mse),log=TRUE)),tolerance=1e-6)
  }
  expect_equal(coef(dotm(AirPassengers,lambda=0,level=NULL,
                         par_ini=c(1,.3,4),estimation=FALSE))[["ell0"]],1)
})
