# forecTheta

Forecast univariate time series with the Theta method in R. Fit a model to a
`ts` object, select one automatically, or forecast multiple series in a
`tsibble`. Bagging combines predictive distributions across bootstrap samples
and returns both mean and median forecasts.

[Installation](#installation) · [Quick start](#quick-start) · [Models](#models) · [Bagging](#bagging) · [Tidyverts](#tidyverts) · [References](#references)

## Installation

The examples below target **forecTheta 3.2.0 and 3.2.1**. Both require
R 4.1.0 or later and forecast 9.0.1 or later. Version 3.2.1 moves the
Theta state updates to C for fitting, forecasting and simulation. The
public R functions are the same in both versions.

Choose **one** installation method. If forecTheta is already loaded,
restart R before switching versions.

### CRAN release

```r
install.packages("forecTheta")
```

Check the [version on CRAN](https://cran.r-project.org/package=forecTheta)
before running the examples. Releases earlier than 3.2.0 lack automatic
selection. When a compatible binary is available, R can install it without
a local compiler.

### Windows binary for 3.2.1

If you have a prebuilt `forecTheta_3.2.1.zip` for your R version and
architecture, select it with the file chooser. Leave the ZIP compressed.
This runs the compiled code without requiring Rtools. A GitHub **Download ZIP**
archive contains source files and cannot be installed this way.

```r
# Install dependencies from CRAN first if needed.
install.packages(c("forecast", "tseries", "generics", "tibble"))
install.packages(file.choose(), repos = NULL, type = "win.binary")
```

### Pure R implementation of the Theta recursion (3.2.0)

To run the original R implementation, install the
[3.2.0 commit](https://github.com/jafiorucci/forecTheta/commit/2d4c4c05ca6264b097551cd3f20a590aad1ae175).
This pins forecTheta to a specific revision even as the branch changes.

```r
install.packages("remotes")
remotes::install_github(
  "jafiorucci/forecTheta",
  ref = "2d4c4c05ca6264b097551cd3f20a590aad1ae175",
  upgrade = "never"
)
```

Version 3.2.0 needs no compiler for forecTheta itself. Some dependencies
contain compiled code and may need build tools if installed from source.
Version 3.2.1 uses the R recursion only in its tests.

### Development branch from source

```r
install.packages("remotes")
remotes::install_github("jafiorucci/forecTheta", ref = "rjournal-2026-84")
```

This installs the current tip of the branch. Building 3.2.1 from source
requires a C compiler and build tools. Use [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
matching your R version on Windows, [Xcode Command Line Tools](https://mac.r-project.org/tools/)
on macOS, or a C compiler, Make and R development headers on Linux.

## Quick start

Hold out the last year of monthly airline passenger counts. Choose a model
using only the training data, then compare the 12 forecasts with observations.

```r
library(forecTheta)
packageVersion("forecTheta")

train <- window(AirPassengers, end = c(1959, 12))
test <- window(AirPassengers, start = c(1960, 1))

set.seed(42)
fit <- auto.theta(train, h = 12, level = c(80, 95))
fit$selected
fit$selection
plot(fit, xlim = c(1957, 1961),
     ylim = range(window(train, start = 1957), test, fit$lower, fit$upper),
     ylab = "Passengers (thousands)", xlab = "Year")
points(test, pch = 16, col = "#B34800")
forecast::accuracy(fit, test)
```

The blue line shows the point forecasts, the shaded bands show prediction
intervals and the orange dots show the held-out observations.

![AirPassengers forecasts for 1960 with 80% and 95% prediction intervals and observed monthly counts](man/figures/README-forecast.png)

## Models

| Trend | Theta | Single series | Bagging | Tidyverts | Tidyverts with bagging |
|---|---|---|---|---|---|
| Static | Fixed at 2 | `stm()` | `bagged_stm()` | `TD_stm()` | `TD_bagged_stm()` |
| Static | Estimated | `otm()` | `bagged_otm()` | `TD_otm()` | `TD_bagged_otm()` |
| Dynamic | Fixed at 2 | `dstm()` | `bagged_dstm()` | `TD_dstm()` | `TD_bagged_dstm()` |
| Dynamic | Estimated | `dotm()` | `bagged_dotm()` | `TD_dotm()` | `TD_bagged_dotm()` |

Static models fit a single linear trend. Dynamic models update the trend
as observations arrive. Use `stheta()` for the classical two-line method.

By default, `auto.theta()` and `TD_auto_theta()` select between DSTM and DOTM
by AICc. The following example selects between STM and OTM by BIC.

```r
static <- auto.theta(AirPassengers, h = 12, models = c("stm", "otm"),
                     ic = "bic", level = NULL)
static$selection
```

With `models = "all"` or any mix of static and dynamic models, selection
uses observations 3 to N for every candidate. The scores are approximate
because the static models were fitted on the full sample. The original
fits and their `logLik()` values are preserved. See `?auto.theta` for
convergence checks and retry behaviour.

## Bagging

Combine 100 histories, including the observed series, and compare the
mean and median of the pooled predictive distribution.

```r
set.seed(42)
bag <- bagged_dotm(AirPassengers, h = 12, num_bootstrap = 100,
                   lambda = "auto", level = c(80, 95))
cbind(mean = bag$mean, median = bag$median)
table(bag$bootstrap$convergence)
```

`lambda = "auto"` estimates one Box-Cox power on the original training
series and shares it across all histories. Use `lambda = NULL` (the default)
to leave the scale unchanged. Set a seed before simulation or bagging to
reproduce the random draws.

## Tidyverts

Install the optional packages with
`install.packages(c("tsibble", "fabletools", "distributional"))`.
Select a model separately for each series and request the horizon after fitting.

```r
library(tsibble)
library(fabletools)

deaths <- as_tsibble(cbind(mdeaths, fdeaths))
fits <- model(deaths, Auto = TD_auto_theta(value))
glance(fits)[, c("key", "selected", "ic", "selection_score")]

set.seed(42)
fc <- forecast(fits, h = 6)
hilo(fc, level = 95)
```

With Box-Cox transformations, the predictive mean and median can differ.
For individual models, use `point_forecast = list(.median = median)` in
`forecast()` to recover the point forecast from the traditional interface.

## Vignettes

| Guide | What you will learn |
|---|---|
| [Getting started with Theta models](vignettes/getting-started.Rmd) | Choose a trend, try automatic selection and Box-Cox, and evaluate point forecasts and intervals with and without bagging. |
| [Using forecTheta with the forecast package](vignettes/forecast-integration.Rmd) | Check residuals, compare Theta with ETS and ARIMA, plot forecasts and evaluate accuracy by horizon with `tsCV()`. |
| [Theta models with tidyverts](vignettes/tidyverts.Rmd) | Select a model per key, recover medians after transformation and supply future regressors. |

Open the rendered guides in R after installing 3.2.1 with vignettes.
For a GitHub installation, add `build_vignettes = TRUE` to the
`remotes::install_github()` call.

```r
vignette("getting-started", package = "forecTheta")
vignette("forecast-integration", package = "forecTheta")
vignette("tidyverts", package = "forecTheta")
```

## Further reading

- [ChangeLog](ChangeLog) describes the changes in each version.
- [Report a bug](https://github.com/jafiorucci/forecTheta/issues) with a reproducible example and `sessionInfo()`.

## References

- Assimakopoulos, V., & Nikolopoulos, K. (2000). [The theta model: a decomposition approach to forecasting](https://doi.org/10.1016/S0169-2070(00)00066-2). *International Journal of Forecasting*, 16(4), 521–530.
- Fiorucci, J. A., Pellegrini, T. R., Louzada, F., Petropoulos, F., & Koehler, A. B. (2016). [Models for optimising the theta method and their relationship to state space models](https://doi.org/10.1016/j.ijforecast.2016.02.005). *International Journal of Forecasting*, 32(4), 1151–1161.
- Bergmeir, C., Hyndman, R. J., & Benítez, J. M. (2016). [Bagging exponential smoothing methods using STL decomposition and Box–Cox transformation](https://doi.org/10.1016/j.ijforecast.2015.07.002). *International Journal of Forecasting*, 32(2), 303–312.
