test_that("automatic models select per key and forecast with the winner", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(cbind(mdeaths, fdeaths))
  fits <- fabletools::model(d, Auto=TD_auto_theta(value), .safely=FALSE)
  g <- generics::glance(fits)
  fc <- fabletools::forecast(fits, h=6)
  expect_equal(nrow(g), 2)
  expect_equal(nrow(fc), 12)
  expect_equal(g$ic, rep("aicc",2))
  expect_false(any(g$approximate))
  for (key in c("mdeaths","fdeaths")) {
    a <- auto.theta(get(key), h=6, level=NULL)
    i <- g$key==key
    expect_equal(g$selected[i], a$selected)
    expect_equal(g$selection_score[i], a$selection$AICc[a$selection$selected])
    expect_equal(g$selection_n[i], length(get(key))-2)
    expect_equal(fc$.mean[fc$key==key], as.numeric(a$mean))
  }
})

test_that("selection diagnostics distinguish approximate scores from fit likelihoods", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(Nile)
  expect_warning(m <- fabletools::model(d,
    Auto=TD_auto_theta(value, models="all", ic="bic", control=list(maxit=1)),
    .safely=FALSE), "approximate")
  a <- suppressWarnings(auto.theta(Nile, models="all", ic="bic",
                                   control=list(maxit=1), level=NULL))
  g <- generics::glance(m)
  expect_true(g$approximate)
  expect_equal(g$selected, a$selected)
  expect_equal(g$selection_score, a$selection$BIC[a$selection$selected])
  expect_equal(g$BIC, BIC(a))
  expect_equal(generics::tidy(m)$estimate, as.numeric(a$par))
  expect_output(fabletools::report(m), "retried")
})

test_that("refitting repeats selection and transformed forecasts recover medians", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  m <- fabletools::model(d[1:120,], Auto=TD_auto_theta(value,
    models=c("stm","otm"), ic="aic", lambda="auto"), .safely=FALSE)
  updated <- fabletools::refit(m, d)
  ref <- auto.theta(AirPassengers, models=c("stm","otm"), ic="aic",
                    lambda="auto", level=NULL)
  g <- generics::glance(updated)
  expect_equal(g$selected, ref$selected)
  expect_equal(g$selection_score, AIC(ref))
  expect_equal(g$selection_n, 144)
  fc <- fabletools::forecast(updated, h=5, point_forecast=list(.median=median))
  expect_equal(fc$.median, as.numeric(ref$mean))
  expect_equal(nrow(fabletools::generate(updated,h=3,times=2)),6)
})

test_that("automatic models use formula regressors and validate options", {
  skip_if_not_installed("fabletools", "0.6.1")
  d <- tsibble::as_tsibble(AirPassengers)
  z <- sin(1:147)
  d$z <- z[1:144]
  future <- tsibble::new_data(d,n=3)
  future$z <- z[145:147]
  m <- fabletools::model(d, Auto=TD_auto_theta(value ~ z, opt.method="L-BFGS-B"),
                         .safely=FALSE)
  ref <- auto.theta(AirPassengers, h=3, level=NULL, xreg=z, opt.method="L-BFGS-B")
  expect_equal(fabletools::forecast(m,new_data=future)$.mean, as.numeric(ref$mean))
  expect_error(TD_auto_theta(value, lambda=-1), "non-negative")
  expect_error(TD_auto_theta(value, h=2), "forecast")
  expect_error(TD_dotm(value, models="all"), "named model options")
  expect_error(TD_auto_theta(value, num_bootstrap=3), "named model options")
})
