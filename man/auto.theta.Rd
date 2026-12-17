\name{auto.theta}
\alias{auto.theta}
\title{Automatic Selection of a Theta Model}
\description{
Select a Theta model by an information criterion. By default, compare
DSTM (fixed \eqn{\theta=2}) with DOTM (estimated \eqn{\theta}) by AICc.
Both update the trend as new observations arrive.
}
\usage{
auto.theta(y, h = 5, level = c(80, 90, 95), models = c("dstm", "dotm"),
           ic = c("aicc", "aic", "bic"), retry = TRUE, ...)
}
\arguments{
  \item{y}{A univariate time series of class \code{ts}.}
  \item{h}{Number of periods to forecast.}
  \item{level}{Prediction interval levels in percent. Use \code{NULL}
    for point forecasts only. Only the selected model simulates intervals.}
  \item{models}{Distinct names from \code{"stm"}, \code{"otm"},
    \code{"dstm"} and \code{"dotm"}, or \code{"all"} for all four.
    Names are case insensitive. Bagged models are excluded.}
  \item{ic}{Criterion to minimise. Choose corrected AIC (default), AIC or BIC.}
  \item{retry}{If a fit returns a nonzero convergence code, try once more
    with \code{control$maxit} raised to at least 5000.}
  \item{...}{Named arguments shared by the individual models, such as
    \code{s_test}, \code{s_type}, \code{lambda}, \code{xreg} and
    \code{control}. With \code{lambda = "auto"}, one power is selected
    for all candidates. Parameter vectors must suit every candidate.
    Selection requires estimation. See \code{\link{dotm}}.}
}
\details{
Within one family, selection uses the original Gaussian log likelihood.
Static models use all observations. Dynamic models score observations
3 to \eqn{N}. For \eqn{k} free parameters including the innovation variance
and \eqn{n} scored observations, the correction added to AIC is
\eqn{2k(k+1)/(n-k-1)}. AICc is infinite when \eqn{n \le k+1}.

Mixing static and dynamic models issues a warning. The selection table
then uses errors from observations 3 to \eqn{N} on the fitting scale for
every candidate, with variance equal to their mean squared error.
These criteria are approximate because static parameters were optimised
on the full sample. The original estimates and \code{logLik()} of the
selected model are preserved. For a static winner the table can therefore
differ from \code{logLik()}, \code{AIC()} and \code{BIC()} of the returned fit.

Only converged candidates with finite scores for the requested criterion
are eligible. Ties favour the first candidate. If none qualify, selection
stops with an error.
}
\value{
The selected \code{thetaModel}, with the usual forecasts and diagnostics
described in \code{\link{dotm}}, plus the following components.
\item{selected}{Lowercase name of the winning model.}
\item{ic}{Criterion used for selection.}
\item{approximate}{Whether the candidate set mixed both families.}
\item{selection}{One row per candidate with model name, effective sample
  size (\code{n}), parameter count (\code{df}), scoring log likelihood,
  AIC, AICc, BIC, final convergence code, retry and selection indicators.}
}
\examples{
set.seed(42)
fit <- auto.theta(AirPassengers, h = 12)
fit$selected
fit$selection
plot(fit)

# Compare static models on the same Box-Cox scale.
static <- auto.theta(AirPassengers, models = c("stm", "otm"),
                     ic = "bic", lambda = "auto", level = NULL)
static$selection

# Mixed families trigger a warning about approximate scores.
all_models <- auto.theta(Nile, models = "all", level = NULL)
all_models$selection
}
\seealso{\code{\link{TD_auto_theta}} for tsibbles, \code{\link{dotm}},
\code{\link{thetaMethods}}}
