test_that("interval scores use holdout observations and training scale", {
  train <- ts(1:10,frequency=2)
  expect_equal(PI_eval(train,c(2,5),c(1,2),c(3,4),"MSIS",.2),3.5)
  expect_equal(PI_eval(train,c(2,5),c(1,2),c(3,4),"ACD",.2),.3)
  expect_error(PI_eval(rep(1,10),2,1,3),"scale")
  expect_error(PI_eval(train,1:2,1,3),"matching")
})
