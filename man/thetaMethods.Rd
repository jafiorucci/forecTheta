\name{thetaMethods}
\alias{thetaMethods}
\alias{forecast.thetaModel}
\alias{accuracy.thetaModel}
\alias{coef.thetaModel}
\alias{nobs.thetaModel}
\alias{logLik.thetaModel}
\alias{fitted.thetaModel}
\alias{residuals.thetaModel}
\alias{simulate.thetaModel}
\alias{tidy.thetaModel}
\alias{glance.thetaModel}
\alias{augment.thetaModel}
\title{Extract, evaluate and extend Theta forecasts}
\description{Call the generic functions below on a fitted \code{thetaModel}
object. R selects the corresponding method automatically.}
\usage{
\method{forecast}{thetaModel}(object, h = length(object$mean),
  level = object$level, xreg = NULL, ...)
\method{accuracy}{thetaModel}(object, ...)
\method{coef}{thetaModel}(object, ...)
\method{nobs}{thetaModel}(object, ...)
\method{logLik}{thetaModel}(object, ...)
\method{fitted}{thetaModel}(object, ...)
\method{residuals}{thetaModel}(object, ...)
\method{simulate}{thetaModel}(object, nsim = length(object$mean),
  seed = NULL, xreg = NULL, ...)
\method{tidy}{thetaModel}(x, ...)
\method{glance}{thetaModel}(x, ...)
\method{augment}{thetaModel}(x, ...)
}
\arguments{
\item{object,x}{A fitted thetaModel.}
\item{h,nsim}{Number of future observations.}
\item{level}{Percentage levels or NULL for points only.}
\item{xreg}{Future rows only, in the original column order. Defaults to stored future rows.}
\item{seed}{Optional simulation seed.}
\item{...}{Additional arguments passed on by accuracy, otherwise unused.}
}
\details{Forecasts reuse stored results when possible. New horizons or levels use
the fitted terminal states, without re-estimation. Simulation generates one
future Gaussian path, choosing a single component uniformly for a mixture.
The conditional Gaussian log likelihood uses working-scale errors from time
three for dynamic fits and time one for static fits. It conditions on the
preprocessing and trend and counts the innovation variance and estimated
recursion and regression coefficients. Compare only fits using the same
scale, conditioning and sample. It is unavailable for STheta and mixtures.
For bagged models coefficients, in-sample diagnostics and training accuracy
refer to the original series component. Test accuracy uses the ensemble.}
\value{A forecast object, accuracy matrix, named coefficients, observation count,
logLik object, fitted or residual time series, one simulated time series, or a
tibble of coefficients, model statistics or observations, respectively.}
\seealso{\code{\link{dotm}}, \code{\link{bagged_dotm}}}
\examples{
# Reserve the last year for testing. Fit the model only once.
train <- window(AirPassengers, end = c(1959, 12))
test <- window(AirPassengers, start = c(1960, 1))
set.seed(123)
m <- dotm(train, h = 12, level = 95)

# Inspect the training sample, parameters and conditional log likelihood.
stats::nobs(m)
stats::coef(m)
stats::logLik(m)

# On the original scale, observed = fitted + residual.
tail(cbind(observed = train, fitted = stats::fitted(m),
           residual = stats::residuals(m)))

# Reuse the stored forecasts and compare them with the observed year.
fc <- forecast::forecast(m)
forecast::accuracy(m)        # training sample only
forecast::accuracy(m, test)  # training and test samples

# A simulated path is one possible future for the same 12 months.
path <- stats::simulate(m, nsim = 12, seed = 42)
cbind(observed = test, forecast = fc$mean, simulated = path)

# Extend the horizon from the same forecast origin without refitting.
extended <- forecast::forecast(m, h = 18, level = c(80, 95))
tail(extended$mean)
tail(extended$lower)
tail(extended$upper)

# Three tabular views of the same fit.
generics::tidy(m)           # one row per parameter
generics::glance(m)         # one row for the model
tail(generics::augment(m))  # one row per training observation
}
