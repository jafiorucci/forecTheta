test_that("individual fits retain the original point and report simulation variance", {
  for (fn in list(stm, otm, dstm, dotm)) {
    set.seed(42)
    f <- fn(AirPassengers, h=3, lambda=0)
    expect_identical(f$median, f$mean)
    expect_equal(as.numeric(f$variance), unname(apply(f$matForec.sample, 1, var)))
    expect_equal(tsp(f$variance), tsp(f$mean))
    expect_null(fn(AirPassengers, level=NULL)$variance)
    expect_warning(fn(AirPassengers, lambda=-0.1, level=NULL), "Negative lambda")
  }
  expect_length(bagged_dotm(AirPassengers, num_bootstrap=2)$variance, 5)
})

test_that("keyed models reproduce forecasts and diagnostics from the ts interface", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  x <- tsibble::as_tsibble(rbind(data.frame(d,id=1),data.frame(d,id=2)),
                           key=id,index=index)
  m <- fabletools::model(x, stm=TD_stm(value), otm=TD_otm(value),
                        dstm=TD_dstm(value), dotm=TD_dotm(value), .safely=FALSE)
  fc <- fabletools::forecast(m, h=6)
  expect_s3_class(fc, "fbl_ts")
  expect_equal(nrow(fc), 48)
  g <- generics::glance(m)
  expect_equal(nrow(g), 8)
  expect_true(all(g$evaluations > 0))
  for (name in c("stm","otm","dstm","dotm")) {
    ref <- get(name)(AirPassengers, h=6, level=NULL)
    rows <- fc$.model==name & fc$id==1
    expect_identical(fc$.mean[rows], as.numeric(ref$mean))
    expect_equal(g$convergence[g$.model==name], rep(ref$convergence,2))
  }
  expect_equal(nrow(generics::tidy(m)), 24)
  expect_equal(nrow(generics::augment(m)), 8*nrow(d))
  expect_equal(nrow(fabletools::hilo(fc,level=95)), 48)
})

test_that("medians recover the original Box-Cox point and log limits are positive", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  for (k in list(NULL, 0, .5, 1, "auto")) {
    m <- fabletools::model(d, a=TD_dotm(value, lambda=k), .safely=FALSE)
    set.seed(42)
    fc <- fabletools::forecast(m, h=12, point_forecast=list(.median=stats::median,.mean=mean))
    set.seed(42)
    f <- dotm(AirPassengers, h=12, lambda=k)
    expect_equal(fc$.median, as.numeric(f$mean), tolerance=1e-10)
    if (is.null(k)) expect_equal(distributional::variance(fc$value), as.numeric(f$variance))
    if (identical(k,0)) {
      v <- apply(log(f$matForec.sample),1,var)
      expect_equal(fc$.mean, unname(fc$.median*exp(v/2)))
      expect_true(all(quantile(fc$value, .025)>0))
    }
  }
  expect_error(TD_stm(value, lambda=-0.1), "non-negative")
  expect_error(TD_dotm(log(value), lambda=0), "untransformed")
  expect_error(TD_otm(value,h=1), "forecast")
})

test_that("formula regressors use training and future observations separately", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  z <- sin(1:147)
  d$z <- z[1:144]
  future <- tsibble::new_data(d,n=3)
  future$z <- z[145:147]
  m <- fabletools::model(d,a=TD_stm(value ~ z, opt.method="L-BFGS-B"),.safely=FALSE)
  fc <- fabletools::forecast(m,new_data=future)
  ref <- stm(AirPassengers,h=3,xreg=z,level=NULL,opt.method="L-BFGS-B")
  expect_equal(fc$.mean,as.numeric(ref$mean))
  expect_equal(nrow(fabletools::generate(m,new_data=future,times=2)),6)
  expect_equal(nrow(fabletools::refit(m,d)),1)
})

test_that("model arguments, gaps and evaluation on held-out data are handled", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  m <- fabletools::model(d[1:132,], a=TD_otm(value,control=list(maxit=5)),.safely=FALSE)
  expect_equal(generics::glance(m)$convergence,1)
  fc <- fabletools::forecast(m,h=12)
  expect_true(is.finite(fabletools::accuracy(fc,d)$MAE))
  expect_error(fabletools::model(d[-5,],a=TD_stm(value),.safely=FALSE),"gaps")
  future <- tsibble::new_data(d[1:132,],n=4)
  expect_error(fabletools::forecast(m,new_data=future[c(1,3),]),"without gaps")
  d$value[4] <- NA
  expect_error(fabletools::model(d,a=TD_stm(value),.safely=FALSE),"finite")
})
