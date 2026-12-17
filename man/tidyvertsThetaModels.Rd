\name{tidyvertsThetaModels}
\alias{TD_stm}
\alias{TD_otm}
\alias{TD_dstm}
\alias{TD_dotm}
\title{Fit and compare Theta models with tidyverts}
\description{
Use \code{model()} to fit one or more Theta models to each series in a
tsibble. Use \code{forecast()} to choose the forecast horizon after fitting.
The models use the same estimation routines as \code{\link{stm}},
\code{\link{otm}}, \code{\link{dstm}} and \code{\link{dotm}}.
Install \pkg{tsibble}, \pkg{fabletools} and \pkg{distributional} to use
this interface.
}
\usage{
TD_stm(formula, ...)
TD_otm(formula, ...)
TD_dstm(formula, ...)
TD_dotm(formula, ...)
}
\arguments{
  \item{formula}{A numeric response column, optionally followed by
    \code{~} and regressors, as in \code{sales ~ price + temperature}.
    No intercept is added by default. Use \code{lambda} for Box-Cox
    transformations. A formula such as \code{log(sales)} delegates the
    transformation to fabletools and cannot be combined with \code{lambda}.}
  \item{...}{Named fitting options passed to the corresponding forecTheta
    function, including \code{s_type}, \code{s_test}, \code{lambda},
    \code{par_ini}, \code{estimation}, \code{lower}, \code{upper},
    \code{opt.method} and \code{control}. See \code{\link{dotm}} for
    their defaults. The additional option \code{period} specifies a
    single seasonal period in observations.}
}
\details{
\strong{Choosing a model.} The four specifications differ in how they
estimate the trend and the Theta parameter.
\tabular{lll}{
  Function \tab Trend \tab Theta parameter \cr
  \code{TD_stm()}  \tab Static  \tab Fixed at 2 \cr
  \code{TD_otm()}  \tab Static  \tab Estimated \cr
  \code{TD_dstm()} \tab Dynamic \tab Fixed at 2 \cr
  \code{TD_dotm()} \tab Dynamic \tab Estimated
}

For automatic selection per series, see \code{\link{TD_auto_theta}}.

\strong{Preparing the data.} Each key identifies a separate series with
a regular index and complete, finite observations. For example, a product
key and a monthly index yield one fit per product and model. By default
fabletools infers the smallest seasonal period from the index. If the
index is an integer counting months, use \code{TD_dotm(sales, period = 12)}.

\strong{Moving from the traditional interface.} For a monthly tsibble,
the equivalent of \code{dotm(y, h = 12, level = 95)} involves three steps.
Fit \code{TD_dotm(value)} inside \code{model()}, request \code{h = 12}
in \code{forecast()}, then extract the interval with \code{hilo(level = 95)}.
You can change the horizon without re-estimating the model and request
several interval levels from the same forecasts.

\strong{Using regressors.} Replace the traditional \code{xreg} matrix
with predictors in the formula. Supply their future values in a tsibble
via \code{forecast(new_data = ...)}. Include all keys and consecutive
dates immediately following the training data. The number of future
rows per key determines the horizon.
}
\value{
A model definition for \code{fabletools::model()}. The resulting model
table (mable) has one row per key and one column per model. Calling
\code{forecast()} returns a fable with a predictive distribution for
each key, model and future date. The \code{.model} column identifies the
model and \code{.mean} gives the predictive mean by default.
}
\section{Inspecting and evaluating fits}{
\describe{
  \item{\code{glance(fit)}}{Check \code{convergence} and \code{evaluations}
    for each fit. Code 1 indicates that the optimiser reached its limit.
    Try \code{control = list(maxit = 2000)} and compare forecasts on the
    same validation dates.}
  \item{\code{tidy(fit)} and \code{augment(fit)}}{Inspect coefficients or
    match fitted values and residuals to their original dates.
    \code{.resid} is on the response scale and \code{.innov} is on the
    model scale.}
  \item{\code{accuracy(fc, data)}}{Compare forecasts against observations
    on the forecast dates. Supply the complete series, including training
    observations for scaled errors such as MASE.}
  \item{\code{generate(fit, h = 12, times = 5)}}{Simulate five future
    paths of length 12 with Gaussian innovations. For regression models,
    supply \code{new_data} in place of \code{h}.}
}
}
\section{Predictive distributions and Box-Cox transformations}{
The point projection starts from the fitted terminal state. Each call
to \code{forecast()} estimates a standard deviation per horizon from
10000 simulated paths after restoring seasonality. Set a seed before
forecasting to reproduce the distributions. The intervals use normal
quantiles on the modelling scale and can differ slightly from the
empirical intervals of the traditional functions.

With \code{lambda = "auto"}, estimates below 0.01 are set to zero.
With \code{lambda = 0}, positive data give lognormal forecasts with
strictly positive interval bounds. Positive powers use the signed
inverse of \code{\link[forecast]{BoxCox}} and can produce negative values.
Negative powers are unsupported because the inverse has a finite domain
boundary.

After a nonlinear transformation the predictive mean can differ from the
traditional point forecast. Request \code{point_forecast = list(.median = median)}
to reproduce the point forecasts in \code{fit$mean} from the corresponding
individual model. Without a transformation the mean and median coincide.
}
\seealso{
\code{\link{TD_bagged_dotm}},
\code{\link{dotm}}, \code{\link{thetaMethods}},
\code{vignette("tidyverts", package = "forecTheta")}.
}
\examples{
if (requireNamespace("fabletools", quietly = TRUE) &&
    requireNamespace("tsibble", quietly = TRUE) &&
    requireNamespace("distributional", quietly = TRUE)) {
  library(tsibble)
  library(fabletools)

  # 1. Which model predicts the last year of AirPassengers most accurately?
  passengers <- as_tsibble(AirPassengers)
  train <- passengers[1:132, ]  # January 1949 to December 1959
  fit <- model(train,
    STM = TD_stm(value), OTM = TD_otm(value),
    DSTM = TD_dstm(value), DOTM = TD_dotm(value)
  )
  print(glance(fit)[, c(".model", "convergence", "evaluations")])
  set.seed(42)
  fc <- forecast(fit, h = 12)
  scores <- accuracy(fc, passengers)
  print(scores[order(scores$MAE), c(".model", "MAE", "RMSE", "MASE")])

  # Where did each model miss the observed passenger counts?
  errors <- sapply(split(fc$.mean, fc$.model),
                   function(x) passengers$value[133:144] - x)
  cols <- c("#0072B2", "#D55E00", "#008060", "#904F99")
  barplot(t(errors), beside = TRUE, names.arg = month.abb, col = cols,
          border = NA, xlab = "1960", ylab = "Observed - forecast (thousands)",
          main = "Monthly forecast errors")
  abline(h = 0, col = "grey60")
  legend("topleft", colnames(errors), fill = cols, border = NA, bty = "n")

  # Compare DOTM with ETS on the same dates if fable is installed.
  if (requireNamespace("fable", quietly = TRUE)) {
    rivals <- model(train, DOTM = TD_dotm(value), ETS = fable::ETS(value))
    comparison <- accuracy(forecast(rivals, h = 12), passengers)
    print(comparison[, c(".model", "MAE")])
  }

  # 2. Recover the traditional forecast and extract two interval levels.
  logged <- model(passengers, DOTM = TD_dotm(value, lambda = 0))
  set.seed(42)
  pred <- forecast(logged, h = 12,
                   point_forecast = list(.mean = mean, .median = median))
  print(head(hilo(pred, level = c(80, 95)), 3), width = Inf)
  original <- dotm(AirPassengers, h = 12, lambda = 0, level = NULL)
  print(all.equal(pred$.median, as.numeric(original$mean)))

  # 3. Fit two models to each of two monthly series in one call.
  deaths <- as_tsibble(cbind(mdeaths, fdeaths))
  both <- model(deaths, OTM = TD_otm(value), DOTM = TD_dotm(value))
  print(glance(both)[, c("key", ".model", "convergence")])
  print(forecast(both, h = 3), width = Inf)

  # 4. Use a predictor known in advance, the number of days in a month.
  days <- function(x) as.numeric(as.Date(x + 1L) - as.Date(x))
  passengers$days <- days(passengers$index)
  reg <- model(passengers, STM = TD_stm(value ~ days))
  future <- new_data(passengers, n = 3)
  future$days <- days(future$index)
  print(forecast(reg, new_data = future), width = Inf)
}
}
