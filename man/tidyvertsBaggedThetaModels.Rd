\name{TD_bagged_dotm}
\alias{TD_bagged_dotm}
\alias{TD_bagged_dstm}
\alias{TD_bagged_otm}
\alias{TD_bagged_stm}
\title{Bagged Theta models for tsibbles}
\description{
Fit bagged Theta models by key with \code{\link[fabletools]{model}}.
Use the predictive sample to compare means, medians and intervals without
specifying a parametric distribution for the ensemble.
}
\usage{
TD_bagged_stm(formula, ...)
TD_bagged_otm(formula, ...)
TD_bagged_dstm(formula, ...)
TD_bagged_dotm(formula, ...)
}
\arguments{
  \item{formula}{Response column, e.g. \code{value}. Regressors are not
    supported. For a log transformation use \code{lambda = 0}.}
  \item{...}{Named fitting options of \code{\link{bagged_dotm}} or its
    counterpart, including \code{num_bootstrap} (default 100),
    \code{bs_bootstrap}, \code{bs_method}, \code{lambda} and \code{control}. Use
    \code{period} to override the seasonal period inferred from the index.
    Supply \code{h} or \code{new_data} to \code{forecast()} and interval
    levels to \code{hilo()}. Negative Box-Cox powers are unsupported.
    With \code{lambda = "auto"}, each series shares one power across
    its bootstrap fits. Estimates below 0.01 are set to zero.}
}
\details{
With \eqn{B} histories, component 1 uses the observed series and the
remaining components use block bootstrap histories. The models are fitted
once. Each call to \code{forecast()} simulates new futures from the stored
states using the innovation standard deviation of the original fit for
all histories. Set a seed before fitting and again before forecasting to reproduce
both steps independently.

For \eqn{B>1}, each component supplies \code{max(2, ceiling(10000 / B))}
paths. Each horizon retains a pooled sample on the response scale,
including when \code{lambda = 0}. The mean and median both summarise this
sample. Memory usage grows with the horizon and number of series.
For \code{num_bootstrap = 1}, the distribution follows the corresponding
individual model (see \code{\link{TD_dotm}}). For complete trajectories,
\code{generate()} selects one component per replicate and retains it over
the entire horizon.

Use \code{glance()} to check convergence across histories. A nonzero
optimiser code does not remove a component. Inspect \code{tidy()} for
parameters, Box-Cox powers, convergence codes and function evaluation
counts by component. Fitted values and residuals refer to the observed
series only.
}
\value{
A model definition for \code{fabletools::model()}. Forecasting the fitted
model table returns a fable with one predictive distribution per horizon.
}
\seealso{\code{\link{bagged_dotm}}, \code{\link{TD_dotm}},
  \code{vignette("tidyverts", package = "forecTheta")}.}
\examples{
if (requireNamespace("tsibble", quietly = TRUE) &&
    requireNamespace("fabletools", quietly = TRUE) &&
    requireNamespace("distributional", quietly = TRUE)) {
  library(tsibble)
  library(fabletools)
  passengers <- as_tsibble(AirPassengers)
  train <- passengers[1:132, ]

  # Compare the two point forecasts on the same twelve months.
  set.seed(42)
  fit <- model(train, bag = TD_bagged_dotm(value, num_bootstrap = 10,
               lambda = 0, control = list(maxit = 1000)))
  set.seed(123)
  fc <- forecast(fit, h = 12,
                 point_forecast = list(.mean = mean, .median = median))
  print(head(hilo(fc, level = c(80, 95)), 3), width = Inf)
  actual <- passengers$value[133:144]
  print(c(MAE_mean = mean(abs(actual - fc$.mean)),
          MAE_median = mean(abs(actual - fc$.median))))

  # Compare the observed counts with the empirical prediction intervals.
  q <- sapply(c(0.025, 0.10, 0.90, 0.975), function(p) quantile(fc$value, p))
  months <- 1:12
  plot(months, actual, type = "n", ylim = range(actual, q), xaxt = "n",
       xlab = "1960", ylab = "Passengers (thousands)", main = "Bagged DOTM")
  axis(1, months, month.abb)
  x <- c(months, rev(months))
  polygon(x, c(q[, 1], rev(q[, 4])), col = "#DCEEF8", border = NA)
  polygon(x, c(q[, 2], rev(q[, 3])), col = "#91C5DF", border = NA)
  lines(months, fc$.median, col = "#005A8C", lwd = 2)
  lines(months, actual, type = "b", pch = 16)
  legend("topleft", c("Observed", "Median", "80\%", "95\%"),
         col = c("black", "#005A8C", "#91C5DF", "#DCEEF8"),
         pch = c(16, NA, 15, 15), lty = c(1, 1, NA, NA), bty = "n")

  # Check the whole ensemble, then inspect theta for each history.
  print(glance(fit)[, c("num_bootstrap", "converged", "non_converged")])
  pars <- tidy(fit)
  print(pars[pars$term == "theta", ], width = Inf)
}
}
