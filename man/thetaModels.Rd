\name{Theta Models}
\alias{dotm}
\alias{dstm}
\alias{otm}
\alias{stm}
\alias{stheta}

%- Also NEED an '\alias' for EACH other topic documented here.
\title{
	Theta Models
	%%  ~~function to do ... ~~
}
\description{
	%%  ~~ A concise (1-5 lines) description of what the function does. ~~
	Functions for forecast univariate time series using the Dynamic Optimised Theta Model, Dynamic Standard Theta Model,
	Optimised Theta Model and Standard Theta Model (Fiorucci et al, 2016).
	We also provide an implementation for the Standard Theta Method (STheta) of Assimakopoulos and Nikolopoulos (2000).
}
\usage{
dotm(y, h=5, level=c(80,90,95),	s_type="multiplicative", s_test="default",
  	lambda=NULL, par_ini=c(y[1]/2, 0.5, 2),	estimation=TRUE,
  	lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
    opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list())

dstm(y, h=5, level=c(80,90,95), s_type="multiplicative", s_test="default",
  	lambda=NULL, par_ini=c(y[1]/2, 0.5), estimation=TRUE,
  	lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
    opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list())

otm(y, h=5, level=c(80,90,95), s_type="multiplicative", s_test="default",
  	lambda=NULL, par_ini=c(y[1]/2, 0.5, 2), estimation=TRUE,
  	lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
    opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list())

stm(y, h=5, level=c(80,90,95), s_type="multiplicative", s_test="default",
  	lambda=NULL, par_ini=c(y[1]/2, 0.5), estimation=TRUE,
  	lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
    opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list())

stheta(y, h=5, s_type="multiplicative", s_test="default", s=NULL)
}

\arguments{
	\item{y}{
		Object of time series class.
	}
	\item{h}{
		Number of required forecasting periods.
	}
  \item{level}{Prediction interval levels in percent. Set \code{NULL} for
    point forecasts only. The following estimation controls apply to STM,
    OTM, DSTM and DOTM.}
  \item{s_type}{Use \code{"additive"} for stable seasonal amplitudes,
    \code{"multiplicative"} for proportional changes in positive data, or
    \code{"stl"} for evolving seasonality. Forecasts repeat the last cycle.
    Multiplicative adjustment switches to additive if any working-scale
    observation is non-positive or any seasonal factor is non-finite or
    below 0.01.}
  \item{s_test}{Use \code{"default"} for the seasonal autocorrelation test or
    \code{"unit_root"} when persistence could mimic seasonality. Use
    \code{TRUE} to force decomposition where feasible and \code{FALSE} to
    skip it, for example for a series already adjusted for seasonality.}
  \item{lambda}{Box-Cox power applied before seasonal adjustment.
    \code{NULL} leaves the scale unchanged. For positive data with increasing
    variability, try \code{0} (logarithm) or \code{"auto"} (a power selected
    between zero and one). Automatic estimates below 0.01 are set to zero.
    Explicit powers are unchanged. Negative powers can produce undefined
    forecasts and intervals. Use \code{lambda = 0} for strictly positive
    interval bounds with positive data.}
  \item{par_ini}{Starting values in the order \code{c(ell0, alpha)} for STM
    and DSTM or \code{c(ell0, alpha, theta)} for OTM and DOTM. Append one
    coefficient per regressor in column order, or omit all coefficients to
    start them at zero. The default level is half the first observation
    after any Box-Cox transformation. Supply an explicit level on that scale.}
  \item{estimation}{Use \code{TRUE} to minimise squared one-step errors.
    With \code{FALSE}, use \code{par_ini} directly, for example to reproduce
    a fit with known parameters.}
  \item{lower, upper}{Bounds in the same order as \code{par_ini}. Keep the
    starting values within the bounds. The default smoothing range
    \eqn{[0.1, 0.99]} limits very slow updating and avoids the endpoint one.
    The default lower bound for estimated \eqn{\theta} is one.}
  \item{opt.method}{Method passed to \code{\link[stats]{optim}}.
    \code{"Nelder-Mead"} (default) and \code{"SANN"} penalise proposals
    outside the bounds. Use \code{"L-BFGS-B"} for explicit box constraints.
    For the stochastic search \code{"SANN"}, set a seed for reproducibility.}
  \item{control}{Named options for \code{\link[stats]{optim}}, for example
    \code{control = list(maxit = 2000)}. Defaults are unchanged.
    Ignored when \code{estimation = FALSE}.}
	\item{xreg}{
		Numeric matrix with length(y) + h rows. Supply the training rows followed by known future values. Coefficients are estimated jointly by least squares on the transformed, seasonally adjusted scale.
	}
	\item{s}{
		The argument \code{s} is deprecated and has been replaced by \code{s_type} and \code{s_test} for improved functionality and clarity. While \code{s} is still supported in this version for backward compatibility, it may be removed in future releases. Users are strongly encouraged to update their code accordingly.
	}

}
\details{
Simulations use the sample standard deviation of the one-step errors on
the fitting scale, starting at observation one for STM and OTM and at
observation three for DSTM and DOTM.

STM and DSTM fix \eqn{\theta = 2}. The returned coefficients include this
fixed value, but it is excluded from optimisation and the parameter count
for information criteria. OTM and DOTM estimate \eqn{\theta} by default.

The default seasonal test uses an approximate 10\% significance level.
With \code{s_test = "unit_root"}, a KPSS rejection of level stationarity
at 5\% triggers differencing for the test only. Frequencies below three
skip adjustment. At higher frequencies the automatic tests skip series
shorter than two cycles and forcing adjustment then raises an error.
On borderline series compare forecasts with and without adjustment.

Point forecasts are back-transformed without bias correction. On a log scale,
exponentiating a fitted mean generally differs from the original-scale mean.
Fitted values and residuals are returned on the original scale.

If \code{summary()} reports a nonzero convergence code, inspect
\code{fit$message}. For code 1, try increasing \code{maxit} and compare
forecasts on the same validation data. Large values of \eqn{\theta}
can give similar forecasts because \eqn{1-1/\theta} approaches one.

For details of each model see Fiorucci et al, 2016.
If you are looking for the methods presented in the arXiv paper (Fiorucci et al, 2015), see \code{\link[forecTheta]{otm.arxiv}} function.

This version allows bagging to be used in conjunction with these models, see \code{\link[forecTheta]{bagged_dotm}},
	\code{\link[forecTheta]{bagged_dstm}},
	\code{\link[forecTheta]{bagged_otm}} and
	\code{\link[forecTheta]{bagged_stm}} functions.
}
\value{
	An object of \code{thetaModel} class with one list containing the elements:
	\item{$method}{The name of the model/method}
	\item{$y }{The original time series.}
  \item{$s_test, $s_type}{Seasonal test setting and decomposition type.}
  \item{$opt.method}{Optimisation method.}
  \item{$convergence}{Status from \code{\link[stats]{optim}} (0 on success,
    \code{NA} if estimation is disabled). STheta omits these diagnostics.}
  \item{$counts}{Function and gradient evaluation counts.}
  \item{$message}{Optimiser message, if available, or \code{NULL}.}
  \item{$par}{Model coefficients, including fixed theta for STM and DSTM
    and any regression coefficients. STheta reports its two smoothing parameters.}
	\item{$weights }{The estimated weights values.}
    \item{$fitted }{A time series element with the fitted points.}
    \item{$residuals }{A time series element with the residual points.}
  \item{$mean}{Traditional point forecasts, back-transformed without bias adjustment.}
  \item{$median}{Same point forecasts for STM, OTM, DSTM and DOTM with
    no transformation or non-negative power. These are the medians of
    the predictive distributions used by \code{\link{TD_dotm}}.}
  \item{$variance}{Sample variance across simulated paths at each horizon
    on the original scale, when intervals are requested for these four models.}
  \item{$matForec.sample}{Simulated paths, one per column, when available.}
	\item{$level}{The levels for prediction intervals.}
	\item{$lower}{Lower limits for prediction intervals.}
	\item{$upper}{Upper limits for prediction intervals.}
	\item{$tests}{The p.value of Teraesvirta Neural Network test applied on unseasoned time series and the p.value of Shapiro-Wilk test applied on unseasoned residuals.}
}
\references{
	Fiorucci J.A., Pellegrini T.R., Louzada F., Petropoulos F., Koehler, A. (2016). \emph{Models for optimising the theta method and their relationship to state space models},	International Journal of Forecasting, 32 (4), 1151--1161, <doi:10.1016/j.ijforecast.2016.02.005>.

	Assimakopoulos, V. and Nikolopoulos k. (2000). \emph{The theta model: a decomposition approach to forecasting}. International Journal of Forecasting 16 (4), 521--530, <doi:10.1016/S0169-2070(00)00066-2>.

}
\author{
	Jose Augusto Fiorucci, Francisco Louzada
}

\seealso{
  \code{\link{auto.theta}},
	\code{\link{thetaMethods}},
	\code{\link[forecTheta]{forecTheta-package}},
	\code{\link[forecTheta]{bagged_dotm}},
	\code{\link[forecTheta]{bagged_dstm}},
	\code{\link[forecTheta]{bagged_otm}},
	\code{\link[forecTheta]{bagged_stm}},
	\code{\link[forecTheta]{otm.arxiv}}
}

\examples{

# For a worked example of all S3 methods, run example("thetaMethods").

y1 = 2+ 0.15*(1:20) + rnorm(20)
y2 = y1[20]+ 0.3*(1:30) + rnorm(30)
y =  as.ts(c(y1,y2))
out <- dotm(y, h=10)
out$convergence
summary(out)
plot(out)

#### additive seasonal decomposition ###
x = sin(2*pi*seq(0,9,len=300)) + exp((1:300)/150) + rnorm(mean=0,sd=0.5,n=300)
y = ts(x, frequency=33)
out <- dotm(y, h=50, s_type='additive')
summary(out)
plot(out)

# OTM reaches the default evaluation limit (code 1) on M3 series N1586.
if (requireNamespace("Mcomp", quietly = TRUE)) {
  y <- Mcomp::M3[["N1586"]]$x
  fit <- otm(y, level = NULL)
  refit <- otm(y, level = NULL, control = list(maxit = 2000))
  print(c(default = fit$convergence, extended = refit$convergence)) # 1, 0
}

# Reproduce the M3 results for DOTM.
# errors <- lapply(Mcomp::M3, function(z) {
#   p <- dotm(z$x, h = z$h, level = NULL)$mean
#   scale <- mean(abs(diff(z$x, lag = frequency(z$x))))
#   data.frame(period = z$period,
#     sAPE = as.numeric(errorMetric(z$xx, p, "sAPE", "N")),
#     ASE = abs(as.numeric(z$xx - p)) / scale)
# })
# d <- do.call(rbind, errors)
# aggregate(cbind(sAPE, ASE) ~ period, d, mean)
# colMeans(d[c("sAPE", "ASE")])
}

% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{DOTM}
\keyword{DSTM}
\keyword{OTM}
\keyword{STM}
\keyword{STheta} % __ONLY ONE__ keyword per line
\keyword{time series forecasting} % __ONLY ONE__ keyword per line
