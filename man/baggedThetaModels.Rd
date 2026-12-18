\encoding{UTF-8}
\name{Bagged Theta Models}
\alias{bagged_dotm}
\alias{bagged_dstm}
\alias{bagged_otm}
\alias{bagged_stm}

%- Also NEED an '\alias' for EACH other topic documented here.
\title{
	Bagged Theta Models
	%%  ~~function to do ... ~~
}
\description{
	%%  ~~ A concise (1-5 lines) description of what the function does. ~~
Bagged implementation (Bergmeir et al, 2016) of Dynamic Optimised Theta Model,
Dynamic Standard Theta Model, Optimised Theta Model and
Standard Theta Model (Fiorucci et al, 2016).
}
\usage{
bagged_dotm(y, h=5, level=c(80,90,95), num_bootstrap = 100, bs_bootstrap = NULL,
  s_type="multiplicative", s_test="default", lambda=NULL,
  par_ini=c(y[1]/2, 0.5, 2),	estimation=TRUE, lower=c(-1e+10, 0.1, 1.0),
  upper=c(1e+10, 0.99, 1e+10), opt.method="Nelder-Mead", control=list(),
  bs_method=c("auto", "default", "log"))

bagged_dstm(y, h=5, level=c(80,90,95), num_bootstrap = 100, bs_bootstrap = NULL,
  s_type="multiplicative", s_test="default", lambda=NULL, par_ini=c(y[1]/2, 0.5),
  estimation=TRUE, lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
  opt.method="Nelder-Mead", control=list(),
  bs_method=c("auto", "default", "log"))

bagged_otm(y, h=5, level=c(80,90,95), num_bootstrap = 100, bs_bootstrap = NULL,
  s_type="multiplicative", s_test="default", lambda=NULL, par_ini=c(y[1]/2, 0.5, 2),
  estimation=TRUE, lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
  opt.method="Nelder-Mead", control=list(),
  bs_method=c("auto", "default", "log"))

bagged_stm(y, h=5, level=c(80,90,95), num_bootstrap = 100, bs_bootstrap = NULL,
  s_type="multiplicative", s_test="default", lambda=NULL, par_ini=c(y[1]/2, 0.5),
  estimation=TRUE, lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
  opt.method="Nelder-Mead", control=list(),
  bs_method=c("auto", "default", "log"))
}

\arguments{
	\item{y}{
		Object of time series class.
	}
	\item{h}{
		Number of required forecasting periods.
	}
  \item{level}{Interval levels in percent. For more than one component,
    \code{NULL} selects the default levels of 80, 90 and 95 percent.}
  \item{num_bootstrap}{Positive integer giving the total number of histories,
    including the original. Use one for the original fit alone. Start with
    a small ensemble and check stability across seeds before increasing it.}
  \item{bs_bootstrap}{Moving block length in observations. \code{NULL} uses
    the default in \code{\link[forecast]{bld.mbb.bootstrap}}. Longer blocks
    retain longer runs of residuals but offer fewer distinct blocks.
    Compare candidate lengths on validation data. Ignored for one history.}
  \item{bs_method}{For strictly positive histories, \code{"auto"} resamples
    on the log scale when the original fit uses multiplicative seasonal
    adjustment. Use \code{"log"} for all positive histories.
    Otherwise, or with \code{"default"}, use
    \code{\link[forecast]{bld.mbb.bootstrap}} directly.}
  \item{s_type}{Choose \code{"additive"} for stable seasonal swings,
    \code{"multiplicative"} for proportional swings in positive series,
    or \code{"stl"} for evolving seasonality. Each history uses the
    multiplicative safeguards described in \code{\link{dotm}}.}
  \item{s_test}{Apply \code{"default"} or \code{"unit_root"} to each history.
    Use \code{TRUE} to force feasible adjustment or \code{FALSE} to skip it.
    This controls model fitting separately from bootstrap preprocessing.}
  \item{lambda}{Box-Cox power for model fitting. Use \code{NULL} for no
    transformation, \code{0} for logs of positive values or \code{"auto"}
    to select one power between zero and one on the original training
    series for all fits. Automatic estimates below 0.01 are set to zero.
    Explicit powers are unchanged.}
  \item{par_ini}{Common starting values for all histories. Supply
    \code{c(ell0, alpha)} for STM or DSTM and \code{c(ell0, alpha, theta)}
    for OTM or DOTM. The default level is half the original first observation
    after any Box-Cox transformation.}
  \item{estimation}{If \code{TRUE}, estimate each component separately.
    Otherwise use the supplied parameters for all histories.}
  \item{lower, upper}{Bounds in the same order as \code{par_ini}.
    Choose feasible starting values.}
  \item{opt.method}{Optimiser for each component. \code{"Nelder-Mead"} and
    \code{"SANN"} penalise infeasible values. \code{"L-BFGS-B"} uses box
    constraints. See \code{\link{dotm}} for advice on checking a fit.}
  \item{control}{Named list passed to \code{\link[stats]{optim}} for each
    history, e.g. \code{list(maxit = 1000)}.}

}
\details{
Each component of \code{bagged_stm} and \code{bagged_dstm} fixes
\eqn{\theta = 2} and optimises only the initial level and smoothing parameter
when estimation is enabled.

For \eqn{B > 1} histories, the bootstrap retains the observed series and
generates \eqn{B-1} alternatives. Log resampling subtracts the mean of the
log series to avoid a second power transformation, then reverses
both steps before fitting. The model power \code{lambda} is separate.

Simulations use the innovation standard deviation from the original fit
for all components, even when seasonal adjustments differ. Each fit retains
its own parameters, states and seasonal factors. Each fit contributes
\code{max(2, ceiling(10000 / B))} simulated paths. At each horizon, the
mean, median and interval quantiles use the pooled paths on the original
scale. Increasing \eqn{B} requires more fits. Compare accuracy and runtime
with the corresponding single model before using a larger ensemble.
}
\value{
  A \code{thetaModel} object. With one history the forecast is that of
  the original component. See \code{\link{dotm}} for the common fields.
  \item{$num_bootstrap}{Number of histories.}
  \item{$bootstrap}{One row per component with an original-series flag,
    parameters, Box-Cox power, convergence code and function evaluations.}
  \item{$variance}{Simulation variance on the original scale when paths
    are generated.}
  \item{$states}{One terminal state for each history.}
  \item{$par, $fitted, $residuals, $convergence}{Results for the original
    history only. The convergence code does not summarise the other fits.}
  \item{$mean}{Point forecasts, using pooled means for multiple histories.}
  \item{$median}{Pooled medians for multiple histories. With one history
    and a non-negative or absent Box-Cox power, this equals \code{$mean}.}
  \item{$lower, $upper}{Prediction interval bounds when requested.}
}

\references{
Assimakopoulos, V. and Nikolopoulos k. (2000). \emph{The theta model: a decomposition approach to forecasting}. International Journal of Forecasting 16 (4), 521--530, <doi:10.1016/S0169-2070(00)00066-2>.

Bergmeir, C., Hyndman, R.J. and Benítez, J. M. (2016). \emph{Bagging exponential smoothing methods using STL decomposition and Box–Cox transformation}. International journal of forecasting 32 (2), 303--312, <doi:10.1016/j.ijforecast.2015.07.002>.

Fiorucci J.A., Pellegrini T.R., Louzada F., Petropoulos F., Koehler, A. (2016). \emph{Models for optimising the theta method and their relationship to state space models},	International Journal of Forecasting, 32 (4), 1151--1161, <doi:10.1016/j.ijforecast.2016.02.005>.
}

\author{
	Jose Augusto Fiorucci, Francisco Louzada, Igor De Oliveira Barros Faluhelyi.
}

\seealso{
\code{\link{TD_bagged_dotm}}, \code{\link{thetaMethods}},
\code{\link[forecTheta]{forecTheta-package}}, \code{\link[forecTheta]{dotm}},
\code{\link[forecTheta]{dstm}}, \code{\link[forecTheta]{otm}},
\code{\link[forecTheta]{stm}}
}

\examples{


# Additive seasonal decomposition
x = sin(2*pi*seq(0,9,len=300)) + exp((1:300)/150) + rnorm(mean=100,sd=0.5,n=300)
y = ts(x, frequency=33)
out <- bagged_dotm(y, h=50, s_type='additive', num_bootstrap = 5)
summary(out)
plot(out)

# AirPassengers has proportional seasonal swings. Here "auto" uses "log".
set.seed(42)
air <- bagged_dotm(AirPassengers, h = 12, bs_method = "log", num_bootstrap = 20)
plot(air)

# Compare DOTM and Bagged DOTM on the last 12 observations
train <- window(AirPassengers, end = c(1959, 12))
test <- window(AirPassengers, start = 1960)

fit <- dotm(train, h = 12, level = NULL)

set.seed(42)
bag <- bagged_dotm(train, h = 12, num_bootstrap = 20)

head(bag$bootstrap[, c("component", "convergence", "evaluations")])

# Mean Absolute Error (MAE)
c(DOTM          = mean(abs(test - fit$mean)),
  Bagged_mean   = mean(abs(test - bag$mean)),
  Bagged_median = mean(abs(test - bag$median)))
}

% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{DOTM}
\keyword{DSTM}
\keyword{OTM}
\keyword{STM}
\keyword{time series forecasting} % __ONLY ONE__ keyword per line
