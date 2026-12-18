test_that("bootstrap diagnostics retain every component and its initial settings", {
  for (fn in list(bagged_stm, bagged_otm, bagged_dstm, bagged_dotm)) {
    set.seed(42)
    x <- fn(AirPassengers, h=3, num_bootstrap=3, control=list(maxit=5))
    d <- x$bootstrap
    expect_identical(d$component, 1:3)
    expect_identical(d$original, c(TRUE,FALSE,FALSE))
    expect_equal(d$convergence, rep(1,3))
    expect_equal(d$evaluations[1], unname(x$counts[1]))
    expect_equal(d$theta, vapply(x$states, function(s) s$theta, 0))
    expect_equal(tsp(x$variance), tsp(x$mean))
    expect_null(x$matForec.sample)
  }
  expect_equal(theta_draws(7), 1429)
  expect_equal(theta_draws(100), 100)
  expect_equal(theta_draws(6000), 2)
  expect_error(bagged_stm(AirPassengers, bs_bootstrap=150), "Block size")
})

test_that("pooled paths reproduce the traditional bagged forecasts", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  for (m in c("stm","otm","dstm","dotm")) {
    fn <- get(paste0("bagged_",m))
    td <- get(paste0("TD_bagged_",m))
    for (k in list(NULL, 0, "auto")) {
      set.seed(42)
      method <- if (is.null(k)) "default" else "auto"
      base <- fn(AirPassengers,h=4,lambda=k,num_bootstrap=3,bs_bootstrap=6,bs_method=method)
      set.seed(42)
      models <- fabletools::model(d,a=td(value,lambda=k,num_bootstrap=3,
                                         bs_bootstrap=6,bs_method=method),.safely=FALSE)
      fc <- fabletools::forecast(models,h=4,
        point_forecast=list(.mean=mean,.median=stats::median))
      expect_equal(fc$.mean,as.numeric(base$mean))
      expect_equal(fc$.median,as.numeric(base$median))
      expect_equal(quantile(fc$value,.025),as.numeric(base$lower[,3]))
      expect_equal(quantile(fc$value,.975),as.numeric(base$upper[,3]))
      paths <- distributional::parameters(fc$value)$x
      expect_equal(lengths(paths),rep(10002,4))
      expect_equal(vapply(paths, var, 0),as.numeric(base$variance))
      expect_equal(generics::tidy(models)$estimate,
        as.numeric(t(as.matrix(base$bootstrap[c("ell0","alpha","theta")]))))
    }
  }
})

test_that("the same ensemble supports different horizons, keys and diagnostics", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(cbind(mdeaths,fdeaths))
  set.seed(123)
  models <- fabletools::model(d,
    individual=TD_dotm(value),
    ensemble=TD_bagged_dotm(value,num_bootstrap=3,control=list(maxit=5)),
    .safely=FALSE)
  g <- generics::glance(models)
  z <- g[g$.model=="ensemble",]
  expect_equal(z$non_converged,c(3,3))
  expect_equal(z$convergence_rate,c(0,0))
  expect_true(all(is.na(z$AIC) & is.na(z$BIC)))
  expect_equal(nrow(generics::augment(models)),2*nrow(d))
  expect_equal(nrow(fabletools::forecast(models,h=1)),4)
  expect_equal(nrow(fabletools::forecast(models,h=6)),24)
  expect_equal(nrow(fabletools::generate(models,h=2,times=3)),24)
  expect_equal(nrow(fabletools::refit(models,d)),2)
  expect_identical(generics::glance(models),g)
  expect_error(TD_bagged_dotm(value ~ x), "regressors")
  expect_error(TD_bagged_stm(value, lambda=-0.1), "non-negative")
  expect_error(TD_bagged_otm(value, nSample=1000), "named")
})

test_that("one history uses the individual distribution and fixed fits have no code", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  a <- fabletools::model(d, x=TD_bagged_stm(value,num_bootstrap=1,lambda=0),.safely=FALSE)
  b <- fabletools::model(d, x=TD_stm(value,lambda=0),.safely=FALSE)
  set.seed(1)
  fa <- fabletools::forecast(a,h=4)
  set.seed(1)
  expect_equal(fa,fabletools::forecast(b,h=4))
  fixed <- fabletools::model(d, x=TD_bagged_otm(value,estimation=FALSE,
                                  num_bootstrap=2),.safely=FALSE)
  expect_true(is.na(generics::glance(fixed)$convergence_rate))
})
