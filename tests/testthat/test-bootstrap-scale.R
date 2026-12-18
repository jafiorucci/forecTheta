test_that("centred log histories agree with maximum-shifted histories", {
  for (y in list(AirPassengers, Nile)) {
    z <- log(y)
    set.seed(42)
    b <- forecast::bld.mbb.bootstrap(z-max(z), num=5, block_size=6)
    ref <- lapply(b[-1], function(x) exp(x+max(z)))
    set.seed(42)
    actual <- theta_bootstrap(y, 5, 6, "log")
    expect_identical(actual[[1]], y)
    expect_equal(actual[-1], ref, tolerance=1e-11)
    expect_true(all(unlist(actual) > 0))
  }
})

test_that("automatic log resampling follows the original seasonal adjustment", {
  boot <- function(y, ...) {
    set.seed(42)
    theta_bootstrap(y, 4, NULL, ...)
  }
  y <- AirPassengers
  expect_identical(boot(y), boot(y, "log"))
  set.seed(42)
  direct <- forecast::bld.mbb.bootstrap(y, 4)
  expect_identical(boot(y, "default"), direct)
  expect_identical(boot(y, s_test=FALSE), direct)
  expect_identical(boot(y, s_type="additive"), direct)
  expect_identical(boot(y/200, lambda=0, s_test=TRUE), boot(y/200, "default"))
  expect_identical(boot(y-104, "log"), boot(y-104, "default"))
  expect_identical(boot(Nile), boot(Nile, "default"))
  expect_error(bagged_stm(y, bs_method="unknown"), "arg")
})

test_that("unsafe multiplicative adjustments switch to additive", {
  y <- AirPassengers
  tiny <- y
  tiny[cycle(y)==1] <- 0.001
  for (x in list(y-104, y-200, tiny)) {
    fit <- dotm(x, level=NULL, s_test=TRUE)
    expect_identical(fit$s_type, "additive")
    expect_false(fit$states[[1]]$multiply)
    expect_equal(fit$mean, dotm(x, level=NULL, s_test=TRUE, s_type="additive")$mean)
  }
  expect_identical(stheta(y-104, s_test=TRUE)$s_type, "additive")
  expect_identical(stm(y/200, lambda=0, s_test=TRUE, level=NULL)$s_type, "additive")
  expect_true(dotm(y, level=NULL)$states[[1]]$multiply)
})

test_that("innovation scales use scored errors and the original history", {
  for (name in c("stm","otm","dstm","dotm")) {
    single <- get(name)(Nile, level=NULL)
    e <- as.numeric(single$residuals)
    if (single$states[[1]]$dynamic) e <- e[-(1:2)]
    expect_equal(single$states[[1]]$sd, sd(e))
    expect_equal(single$likelihood$mse, mean(e^2))
    set.seed(42)
    fit <- get(paste0("bagged_", name))(Nile, bs_method="log", num_bootstrap=3)
    expect_equal(vapply(fit$states, function(s) s$sd, 0), rep(sd(e), 3))
    expect_false(identical(fit$states[[1]]$ell, fit$states[[2]]$ell))
  }
})
