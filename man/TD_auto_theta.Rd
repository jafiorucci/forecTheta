\name{TD_auto_theta}
\alias{TD_auto_theta}
\title{Select a Theta Model for Each Series in a Tsibble}
\description{
Use \code{TD_auto_theta()} inside \code{fabletools::model()} to run
\code{\link{auto.theta}} separately for each key. By default, AICc selects
between DSTM (fixed theta of 2) and DOTM (estimated theta).
}
\usage{
TD_auto_theta(formula, ...)
}
\arguments{
  \item{formula}{A response column, optionally with regressors, for example
    \code{sales ~ price}. Provide future regressors in \code{new_data}.
    Use \code{lambda} for a Box-Cox transformation or \code{log(sales)}
    for a formula transformation. Specify only one transformation.}
  \item{...}{Named options for \code{\link{auto.theta}}, including
    \code{models}, \code{ic}, \code{retry}, \code{lambda} and \code{control}.
    Use \code{period} to override the inferred seasonal period. Set the
    horizon in \code{forecast()} and interval levels in \code{hilo()}.}
}
\details{
Choose a subset of \code{"stm"}, \code{"otm"}, \code{"dstm"} and
\code{"dotm"}, or use \code{models = "all"}. Mixing static and dynamic
families triggers a warning. Selection then uses approximate scores on
observations 3 to N, preserving the original fits. With \code{lambda = "auto"},
each series shares one Box-Cox power across its candidates. Negative powers
are unsupported.

Use \code{glance()} to see the winner (\code{selected}), criterion
(\code{ic}), winning score (\code{selection_score}), scoring sample size
(\code{selection_n}) and whether the comparison was approximate
(\code{approximate}). The AIC and BIC columns describe the original
winning fit and can differ from the mixed-family selection scores.
Use \code{report()} on one fit to inspect all candidates and \code{tidy()}
for the winner's coefficients. Calling \code{refit()} repeats selection.

Forecasts use the winning model's predictive distribution, as in
\code{\link{TD_dotm}}. With a Box-Cox transformation, request the median
to recover the point forecast from \code{\link{auto.theta}}.
}
\value{
A model definition for \code{fabletools::model()}. Fitting produces a
model table with one selected Theta model per key.
}
\examples{
if (requireNamespace("fabletools", quietly = TRUE) &&
    requireNamespace("tsibble", quietly = TRUE) &&
    requireNamespace("distributional", quietly = TRUE)) {
  library(tsibble)
  library(fabletools)

  # Select on the training data and compare with the last year.
  passengers <- as_tsibble(AirPassengers)
  fit <- model(passengers[1:132, ], Auto = TD_auto_theta(value))
  report(fit)
  set.seed(42)
  fc <- forecast(fit, h = 12)
  print(hilo(fc, level = 95))
  matplot(1:12, cbind(passengers$value[133:144], fc$.mean),
          type = "o", lty = 1:2, pch = c(16, 1), col = c("black", "#0072B2"),
          xlab = "Month in 1960", ylab = "Passengers (thousands)")
  legend("topleft", c("Observed", "Forecast"), lty = 1:2,
         pch = c(16, 1), col = c("black", "#0072B2"), bty = "n")

  # Choose a static model independently for each key.
  deaths <- as_tsibble(cbind(mdeaths, fdeaths))
  fits <- model(deaths, Auto = TD_auto_theta(value,
    models = c("stm", "otm"), ic = "bic", lambda = "auto"))
  print(glance(fits)[, c("key", "selected", "ic", "selection_score")])
}
}
\seealso{\code{\link{auto.theta}}, \code{\link{TD_dotm}},
\code{\link{TD_bagged_dotm}}}
