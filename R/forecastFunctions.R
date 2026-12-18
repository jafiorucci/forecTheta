
## included in version 2.7.1
#' Statistical test for seasonal behavior
#' @aliases seasonal_test
#' @param y Object of time series class
#' @param s_test If \code{"default"} time series is tested for statistically seasonal behaviour. If \code{"unit_root"}, difference before testing when KPSS rejects stationarity. TRUE forces and FALSE skips decomposition for frequencies of at least three.
#' @return A logical result indicating whether or not seasonal behavior was detected.
#' @references
#' Fiorucci J.A., Pellegrini T.R., Louzada F., Petropoulos F., Koehler, A. (2016). Models for optimising the theta method and their relationship to state space models, International Journal of Forecasting, 32 (4), 1151–1161, <doi:10.1016/j.ijforecast.2016.02.005>.
#' Assimakopoulos, V. and Nikolopoulos k. (2000). The theta model: a decomposition approach to forecasting. International Journal of Forecasting 16, 4, 521–530, <doi:10.1016/S0169-2070(00)00066-2>.
#' @details
#' By default, the 10\% significance seasonal Z-test, used by Assimakopoulos and Nikolopoulos (2000), is applied for frequencies of at least three with at least two cycles.
#' The possibility of first checking the unit root was included because it was pointed out that this test presents many flaws for time series with this characteristic (Fiorucci et al, 2016)).
#' In this case, the KPSS test is performed with a significance level of 5\% and in the case of a unit root, then the series is differentiated before checking for seasonal behavior.
#' @examples
#' \donttest{
#' seasonal_test(AirPassengers)
#' seasonal_test(AirPassengers, "unit_root")
#' }
#' @export
seasonal_test = function(y, s_test = c("default","unit_root")){

  fq = frequency(y)

  if (fq >= 3 && length(y)<2*fq) {
    if (isTRUE(s_test)) stop("Seasonal decomposition requires two complete cycles.")
    return(FALSE)
  }
  run_s_decomp = FALSE
  if( fq >= 3 ){

    if( "logical" %in% class(s_test)){
      run_s_decomp = s_test
    }else{
      s_test = match.arg(arg=s_test, choices=c("default","unit_root"))

      yy = y
      if( s_test == "unit_root" ){
        if( kpss.test(y)$p.value < 0.05){
          yy = diff(y)
        }
      }

      xacf = acf(yy, lag.max=fq+1, plot = FALSE)$acf[-1, 1, 1]
      clim = 1.64/sqrt(length(yy)) * sqrt(cumsum(c(1, 2 * xacf^2)))
      run_s_decomp = abs(xacf[fq]) > clim[fq]

      s_test = paste0(s_test,": ", run_s_decomp)

      rm(yy)
    }

  }

  return( run_s_decomp )
}


## compute quantiles according to the level,
## as level=c(80, 90) will compute lo 80, Hi 80, Lo 90, Hi 90
#
# bs_series: boostrap series distruted in columns
# level: a vector with covers probabilities
bootstrap_quantiles <- function( bs_series, level ){

  nn = length(level)
  qq = (1-0.01*level)/2
  probs = numeric(2*nn)
  probs[2*(1:nn)-1] = qq
  probs[2*(1:nn)] = 1-qq

  quantiles = t( apply(X=bs_series, MARGIN=1, FUN=quantile, probs=probs) )
  colnames(quantiles) = unlist( lapply(X=1:nn, FUN=function(X) paste(c('Lo','Hi'), level[X]) ) )

  return( quantiles )
}


theta_season <- function(y, s_type) {
  if (s_type == "stl") mstl(y)[,3] else decompose(y, type=s_type)$seasonal
}

# Check divisors on the fitting scale, independently for each history.
theta_decomposition <- function(y, s_type) {
  type <- match.arg(s_type, c("additive", "multiplicative", "stl"))
  if (type == "multiplicative" && any(y <= 0)) type <- "additive"
  season <- theta_season(y, type)
  if (type == "multiplicative" && any(!is.finite(season) | season < 0.01)) {
    type <- "additive"
    season <- theta_season(y, type)
  }
  list(type=type, season=season,
       adjusted=if (type == "multiplicative") y/season else y-season)
}

# Simulate on the fitting scale and restore quantiles before returning.
theta_intervals <- function(out, level, draws) {
  state <- out$states[[1]]
  h <- length(out$mean)
  season <- if (length(state$season)) rep_len(state$season, h)
  lambda <- state$lambda
  state$season <- state$lambda <- NULL
  restore <- function(x) ts(theta_restore(x, season, state$multiply, lambda),
                            start=start(out$mean), frequency=frequency(out$y))
  paths <- theta_project(state, h, draws)
  bounds <- restore(bootstrap_quantiles(paths, level))
  out$level <- level
  out$lower <- bounds[, 2*seq_along(level)-1, drop=FALSE]
  out$upper <- bounds[, 2*seq_along(level), drop=FALSE]
  colnames(paths) <- paste0("sample", seq_len(draws))
  out$matForec.sample <- restore(paths)
  if (is.null(lambda) || lambda >= 0) out$median <- out$mean
  out$variance <- ts(apply(out$matForec.sample, 1, stats::var),
                     start=start(out$mean), frequency=frequency(out$y))
  out
}

twoTL <- function(y, h, level, s_type, s_test, par_ini, estimation, lower, upper,
                  opt.method, dynamic, xreg=NULL, lambda=NULL, nSample=10000, s=NULL,
                  standard=FALSE, control=list()) {
  if (!is.ts(y)) stop("ERROR in twoTL function: y must be an object of time series class.")
  theta_horizon(h)
  level <- theta_levels(level)
  if (!opt.method %in% c("Nelder-Mead", "L-BFGS-B", "SANN"))
    stop("Unknown optimisation method.")
  if (is.logical(s)) s_test <- s
  if (identical(s, "additive")) s_type <- s

  original <- y
  n <- length(y)
  fq <- frequency(y)
  if (!is.null(lambda)) {
    if (lambda < 0)
      warning("Negative lambda can produce undefined forecasts and intervals. Consider lambda = 0.",
              call.=FALSE)
    y <- BoxCox(y, lambda)
  }
  npar <- if (standard) 2L else 3L
  if (!is.null(xreg)) {
    xreg <- as.matrix(xreg)
    if (nrow(xreg) != n+h) stop("xreg must have length(y) + h rows.")
    extend <- function(x, default) {
      if (length(x) == npar) x <- c(x, rep(default, ncol(xreg)))
      if (length(x) != npar+ncol(xreg)) stop("Wrong parameter vector length for xreg.")
      x
    }
    par_ini <- extend(par_ini, 0)
    lower <- extend(lower, -1e100)
    upper <- extend(upper, 1e100)
  }
  if (length(par_ini)!=length(lower) || length(lower)!=length(upper) ||
      any(par_ini < lower) || any(par_ini > upper)) stop("par_ini out of range")

  season <- NULL
  if (fq < 3) s_type <- "None"
  if (seasonal_test(y, s_test)) {
    dec <- theta_decomposition(y, s_type)
    s_type <- dec$type
    season <- dec$season
    y <- dec$adjusted
  }
  nonlinear <- terasvirta.test(y)$p.value
  # The static trend is fitted before removing the regression contribution.
  B <- 6*(2*mean(seq_len(n)*y) - (1+n)*mean(y))/(n^2-1)
  A <- mean(y) - (n+1)*B/2
  response <- as.numeric(y)
  scale <- mean(abs(y))
  scored <- if (dynamic) 3:n else seq_len(n)
  # Keep theta out of optim() for STM and DSTM, but retain the common state layout.
  full_par <- function(p) if (standard) append(p, 2, after=2L) else p
  fit <- function(par) {
    state <- list(n=n, alpha=par[2], theta=par[3], dynamic=dynamic,
                  A=A, B=B, ell=par[1])
    reg <- if (is.null(xreg)) 0 else as.numeric(xreg %*% par[-(1:3)])[seq_len(n)]
    ans <- theta_ssm(state, y=response-reg)
    ans$mu <- ans$mu + reg
    ans
  }
  sse <- function(par) {
    if (any(par < lower) || any(par > upper)) return(1e300)
    errors <- (response - fit(full_par(par))$mu)/scale
    sum(errors[scored]^2)
  }
  par <- par_ini
  if (estimation) {
    if (!is.list(control) || (length(control) &&
        (is.null(names(control)) || anyNA(names(control)) || any(!nzchar(names(control))))))
      stop("control must be a named list of optim options.")
    if (!is.null(control$fnscale) && control$fnscale <= 0)
      stop("control$fnscale must be positive for least squares.")
    opt <- if (opt.method == "L-BFGS-B")
      optim(par_ini, sse, method=opt.method, lower=lower, upper=upper, control=control)
    else optim(par_ini, sse, method=opt.method, control=control)
    par <- opt$par
  }

  par <- full_par(par)
  fitted <- fit(par)
  errors <- y - fitted$mu
  normality <- shapiro.test(errors[tail(3:n, 4999)])$p.value
  state <- fitted$state
  state$sd <- sd(errors[scored])
  state$beta <- par[-(1:3)]
  state["future"] <- list(if (!is.null(xreg)) xreg[-seq_len(n), , drop=FALSE])

  point <- as.numeric(theta_project(state, h))
  if (length(season)) {
    state$season <- as.numeric(tail(season, fq))
    state$multiply <- s_type == "multiplicative"
  }
  state$lambda <- lambda
  future_series <- function(x) {
    factors <- if (length(season)) rep_len(state$season, h)
    ts(theta_restore(x, factors, state$multiply, lambda),
       start=end(original)+c(0,1), frequency=fq)
  }
  values <- theta_restore(fitted$mu, season, state$multiply, lambda)
  omega <- 1 - 1/par[3]
  terms <- c("ell0", "alpha", "theta", if (!is.null(xreg)) paste0("p", seq_len(ncol(xreg))))
  out <- list(
    states=list(state),
    likelihood=list(n=length(scored), mse=mean(errors[scored]^2),
                    df=1L + if (estimation) sum(upper>lower) else 0L),
    convergence=if (estimation) opt$convergence else NA_integer_,
    method="Two Theta Lines Model", y=original, s_type=s_type, s_test=s_test,
    opt.method=if (estimation) opt.method else "none",
    par=matrix(par, ncol=1, dimnames=list(terms, "MLE"))
  )
  out$lambda <- lambda
  out$weights <- matrix(c(omega, 1-omega), ncol=1,
                        dimnames=list(c("omega_1","omega_2"), "Estimative"))
  out$fitted <- ts(values, start=start(original), frequency=fq)
  out$residuals <- ts(original-values, start=start(original), frequency=fq)
  out$mean <- future_series(point)
  # Preserve the name assigned by the original seasonal ts arithmetic.
  if (length(season) && h == 1L) names(out$mean) <- "s_forec"
  if (length(level)) out <- theta_intervals(out, level, nSample)
  else if (is.null(lambda) || lambda >= 0) out$median <- out$mean
  out$tests <- matrix(c(nonlinear, normality), ncol=1,
                      dimnames=list(c("tnn-test","shapiro-test"), "p.value"))
  # Keep diagnostics available without warning or refitting in batch jobs.
  out$counts <- if (estimation) opt$counts else c("function"=NA_integer_, gradient=NA_integer_)
  msg <- if (estimation) opt$message
  if (estimation && is.null(msg) && opt$convergence != 0L)
    msg <- switch(as.character(opt$convergence),
                  "1"="Optimisation limit reached. Try increasing control$maxit.",
                  "10"="Degenerate Nelder-Mead simplex.",
                  "Optimisation did not converge.")
  out["message"] <- list(msg)
  structure(out, class="thetaModel")
}

######### Theta Models #########################################################
## models of
## Fiorucci J.A., Pellegrini T.R., Louzada F., Petropoulos F.,  Koehler, A.
## (2016). Models for optimising the theta method and their relationship to
## state space models, International Journal of Forecasting, 32 (4), 1151–1161,
## <doi:10.1016/j.ijforecast.2016.02.005>
dotm <- function(y, h=5, level=c(80,90,95),
                 s_type="multiplicative",
                 s_test="default",
                 lambda=NULL, par_ini=c(y[1]/2, 0.5, 2), estimation=TRUE,
                 lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
                 opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list()){

  lambda <- theta_lambda(y, lambda)
  if (missing(par_ini) && !is.null(lambda)) par_ini[1] <- initial_level(y, lambda)
  out =  twoTL( y=y, h=h, level=level,
                s_type=s_type, s_test=s_test, par_ini=par_ini,
                estimation=estimation, lower=lower, upper=upper, opt.method=opt.method,
                dynamic=TRUE, xreg=xreg, lambda=lambda, s=s, control=control)

  out$method = "Dynamic Optimised Theta Model"

  return(out)
}

dstm <- function(y, h=5, level=c(80,90,95),
                 s_type="multiplicative", s_test="default",
                 lambda=NULL, par_ini=c(y[1]/2, 0.5),estimation=TRUE,
                 lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
                 opt.method="Nelder-Mead", xreg=NULL,
                 s=NULL, control=list()){

  lambda <- theta_lambda(y, lambda)
  if (missing(par_ini) && !is.null(lambda)) par_ini[1] <- initial_level(y, lambda)
  out =  twoTL( y=y, h=h, level=level,
                s_type=s_type, s_test=s_test,
                par_ini=par_ini, estimation=estimation, standard=TRUE,
                lower=lower, upper=upper,
                opt.method=opt.method, dynamic=TRUE, xreg=xreg, lambda=lambda, s=s, control=control)

  out$method = "Dynamic Standard Theta Model"

  return(out)
}


otm <- function(y, h=5, level=c(80,90,95),
                s_type="multiplicative", s_test="default",
                lambda=NULL, par_ini=c(y[1]/2, 0.5, 2.0), estimation=TRUE,
                lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
                opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list()){

  lambda <- theta_lambda(y, lambda)
  if (missing(par_ini) && !is.null(lambda)) par_ini[1] <- initial_level(y, lambda)
  out = twoTL( y=y, h=h, level=level,
               s_type=s_type, s_test=s_test,
               par_ini=par_ini, estimation=estimation, lower=lower,
               upper=upper, opt.method=opt.method, dynamic=FALSE, xreg=xreg,
               lambda=lambda, s=s, control=control)

  out$method = "Optimised Theta Model"

  return(out)
}

stm <- function(y, h=5, level=c(80,90,95),
                s_type="multiplicative", s_test="default",
                lambda=NULL, par_ini=c(y[1]/2, 0.5), estimation=TRUE,
                lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
                opt.method="Nelder-Mead", xreg=NULL, s=NULL, control=list()){

  lambda <- theta_lambda(y, lambda)
  if (missing(par_ini) && !is.null(lambda)) par_ini[1] <- initial_level(y, lambda)
  out = twoTL( y=y, h=h, level=level,
               s_type=s_type, s_test=s_test,
               par_ini=par_ini, estimation=estimation, standard=TRUE,
               lower=lower, upper=upper,
               opt.method=opt.method, dynamic=FALSE, xreg=xreg, lambda=lambda,
               s=s, control=control)

  out$method = "Standard Theta Model"

  return(out)
}
################################################################################



############ Bagged Models #####################################################
# One history is always the observed series. All components have equal weight.
theta_bootstrap <- function(y, B, block, bs_method=NULL, lambda=NULL,
                            s_type="multiplicative", s_test="default") {
  method <- match.arg(bs_method, c("auto", "default", "log"))
  theta_horizon(B)
  if (B == 1L) return(list(y))
  if (!is.null(block)) {
    theta_horizon(block)
    if (block > length(y)) stop("Block size exceeds series length.")
  }
  use_log <- method == "log"
  if (method == "auto" && all(y > 0)) {
    if (is.null(s_test)) s_test <- "default"
    if (is.null(s_type)) s_type <- "multiplicative"
    working <- if (is.null(lambda)) y else BoxCox(y, lambda)
    use_log <- seasonal_test(working, s_test) &&
      theta_decomposition(working, s_type)$type == "multiplicative"
  }
  if (!use_log || any(y <= 0))
    return(bld.mbb.bootstrap(y, num=B, block_size=block))

  # Centring makes the minimum non-positive, preventing a second power transform.
  z <- log(y)
  offset <- mean(z)
  histories <- bld.mbb.bootstrap(z-offset, num=B, block_size=block)
  histories <- lapply(histories, function(x) exp(x+offset))
  histories[[1]] <- y
  histories
}

theta_draws <- function(B) max(ceiling(10000 / B), 2L)

theta_bagged_paths <- function(states, h, future=NULL) {
  draws <- theta_draws(length(states))
  do.call(cbind, lapply(states, theta_project, h=h, draws=draws, future=future))
}

# h=NULL defers all simulation until forecast() in the tidyverts interface.
theta_bagged_fit <- function(y, fn, args, h=NULL, level=NULL) {
  B <- if (is.null(args$num_bootstrap)) 100L else args$num_bootstrap
  args$lambda <- theta_lambda(y, args$lambda)
  histories <- theta_bootstrap(y, B, args$bs_bootstrap, args$bs_method, args$lambda,
                               args$s_type, args$s_test)
  args$num_bootstrap <- args$bs_bootstrap <- args$bs_method <- NULL
  standard <- identical(fn, stm) || identical(fn, dstm)
  if (is.null(args$par_ini)) {
    ell <- if (is.null(args$lambda)) y[1]/2 else initial_level(y, args$lambda)
    args$par_ini <- c(ell, 0.5, if (!standard) 2)
  }
  if (!is.null(h)) theta_horizon(h)
  single <- B == 1L && !is.null(h)
  states <- vector("list", B)
  diagnostics <- vector("list", B)
  # Preserve the interleaving of fitting and simulation for stochastic optimisers.
  interleave <- !is.null(h) && B > 1L && identical(args$opt.method, "SANN")
  if (interleave) paths <- vector("list", B)
  for (i in seq_len(B)) {
    f <- do.call(fn, c(list(y=histories[[i]], h=if (single) h else 1L,
                            level=if (single) level else NULL), args))
    if (i == 1L) out <- f
    states[[i]] <- f$states[[1]]
    # Share only the innovation scale, including for deferred forecasts.
    states[[i]]$sd <- states[[1]]$sd
    if (interleave) paths[[i]] <- theta_project(states[[i]], h, theta_draws(B))
    diagnostics[[i]] <- c(as.numeric(f$par), if (is.null(f$lambda)) NA_real_ else f$lambda,
                          f$convergence, unname(f$counts[1]))
  }
  d <- do.call(rbind, diagnostics)
  out$bootstrap <- data.frame(component=seq_len(B), original=seq_len(B)==1L,
    ell0=d[,1], alpha=d[,2], theta=d[,3], lambda=d[,4],
    convergence=as.integer(d[,5]), evaluations=as.integer(d[,6]))
  out$num_bootstrap <- B
  out$states <- states
  out$matForec.sample <- NULL
  if (standard) out$par <- out$par[c("ell0","alpha"),,drop=FALSE]
  if (B == 1L) return(out)

  out$method <- paste("Bagged", out$method)
  out$likelihood <- out$tests <- out$mean <- out$median <- NULL
  if (is.null(h)) return(out)

  if (is.null(level)) level <- c(80, 90, 95)
  level <- theta_levels(level)
  pooled <- if (interleave) do.call(cbind, paths) else theta_bagged_paths(states, h)
  series <- function(x) ts(x, start=end(y)+c(0,1), frequency=frequency(y))
  out$mean <- series(rowMeans(pooled))
  out$median <- series(apply(pooled, 1, median))
  out$variance <- series(apply(pooled, 1, stats::var))
  out$level <- level
  bounds <- series(bootstrap_quantiles(pooled, level))
  out$lower <- bounds[, 2*seq_along(level)-1, drop=FALSE]
  out$upper <- bounds[, 2*seq_along(level), drop=FALSE]
  out
}

bagged_dotm <- function(y, h=5, level=c(80,90,95), num_bootstrap=100,
                        bs_bootstrap=NULL, s_type="multiplicative", s_test="default",
                        lambda=NULL, par_ini=c(y[1]/2, 0.5, 2), estimation=TRUE,
                        lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
                        opt.method="Nelder-Mead", control=list(),
                        bs_method=c("auto", "default", "log")) {
  theta_bagged_fit(y, dotm, list(num_bootstrap=num_bootstrap, bs_bootstrap=bs_bootstrap,
    bs_method=match.arg(bs_method),
    s_type=s_type, s_test=s_test, lambda=lambda, par_ini=if (!missing(par_ini)) par_ini,
    estimation=estimation, lower=lower, upper=upper, opt.method=opt.method, control=control),
    h=h, level=level)
}

bagged_dstm <- function(y, h=5, level=c(80,90,95), num_bootstrap=100,
                        bs_bootstrap=NULL, s_type="multiplicative", s_test="default",
                        lambda=NULL, par_ini=c(y[1]/2, 0.5), estimation=TRUE,
                        lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
                        opt.method="Nelder-Mead", control=list(),
                        bs_method=c("auto", "default", "log")) {
  theta_bagged_fit(y, dstm, list(num_bootstrap=num_bootstrap, bs_bootstrap=bs_bootstrap,
    bs_method=match.arg(bs_method),
    s_type=s_type, s_test=s_test, lambda=lambda, par_ini=if (!missing(par_ini)) par_ini,
    estimation=estimation, lower=lower, upper=upper, opt.method=opt.method, control=control),
    h=h, level=level)
}

bagged_otm <- function(y, h=5, level=c(80,90,95), num_bootstrap=100,
                        bs_bootstrap=NULL, s_type="multiplicative", s_test="default",
                        lambda=NULL, par_ini=c(y[1]/2, 0.5, 2), estimation=TRUE,
                        lower=c(-1e+10, 0.1, 1.0), upper=c(1e+10, 0.99, 1e+10),
                        opt.method="Nelder-Mead", control=list(),
                        bs_method=c("auto", "default", "log")) {
  theta_bagged_fit(y, otm, list(num_bootstrap=num_bootstrap, bs_bootstrap=bs_bootstrap,
    bs_method=match.arg(bs_method),
    s_type=s_type, s_test=s_test, lambda=lambda, par_ini=if (!missing(par_ini)) par_ini,
    estimation=estimation, lower=lower, upper=upper, opt.method=opt.method, control=control),
    h=h, level=level)
}

bagged_stm <- function(y, h=5, level=c(80,90,95), num_bootstrap=100,
                        bs_bootstrap=NULL, s_type="multiplicative", s_test="default",
                        lambda=NULL, par_ini=c(y[1]/2, 0.5), estimation=TRUE,
                        lower=c(-1e+10, 0.1), upper=c(1e+10, 0.99),
                        opt.method="Nelder-Mead", control=list(),
                        bs_method=c("auto", "default", "log")) {
  theta_bagged_fit(y, stm, list(num_bootstrap=num_bootstrap, bs_bootstrap=bs_bootstrap,
    bs_method=match.arg(bs_method),
    s_type=s_type, s_test=s_test, lambda=lambda, par_ini=if (!missing(par_ini)) par_ini,
    estimation=estimation, lower=lower, upper=upper, opt.method=opt.method, control=control),
    h=h, level=level)
}
################################################################################




###################  SES  ######################################################
expSmoot <- function(y, h=5, ell0=NULL, alpha=NULL, lower = c(-1e+10, 0.1),
                     upper = c(1e+10, 0.99)){
	n = length(y)

	mu = error = ell = numeric(n+h)

	#### state space model
	SSM <- function(ell0, alpha){

		mu[1] = ell0
		error[1] = y[1] - mu[1]
		ell[1] = ell0 + alpha*error[1]

		for(i in 2:(n+h)){
			mu[i] = ell[i-1]
			error[i] = ifelse(i<=n, y[i] - mu[i], 0.0)
			ell[i] = ell[i-1] + alpha*error[i]
		}

		return( list(mean = mu[(n+1):(n+h)], fitted = mu[1:n], error = error[1:n],
		             ell0=ell0, alpha=alpha)  )
	}

	### sum of square error
	cte = mean(abs(y)) ## just to evoid optim errors of non finete values
	sse <- function(par){
		if( any(par < lower) ||  any(par > upper) ){return(Inf);}
		ell0=par[1]; alpha=par[2];
		error = SSM( ell0, alpha )$error / cte
		return( sum(  error^2  ) )
	}

	par = c(ell0, alpha)

	if( is.null(ell0) || is.null(alpha) ){

		alpha_ini = 0.5
		maxn = min(10, n)
		fit1 = lsfit(1:maxn, y[1:maxn])
		ell0_ini = fit1$coef[1]

		par_ini = c( ell0_ini , alpha_ini )


		if(!is.null(ell0)){  par_ini[1] = ell0;  upper[1] = ell0 +0.00001; lower[1] = ell0 -0.00001; }
		if(!is.null(alpha)){ par_ini[2] = alpha; upper[2] = alpha+0.00001; lower[2] = alpha-0.00001; }

		#opt = optim( par=par_ini, fn=sse, method="L-BFGS-B", lower=lower, upper=upper )
		opt = optim( par=par_ini, fn=sse, method="Nelder-Mead" )
		par = opt$par
	}

	out = SSM(ell0=par[1], alpha=par[2])

	Y_fcast = ts(out$mean, start = end(y) + c(0, 1), frequency = frequency(y))
	Y_fitted = out$fitted


	Y_residuals = y - Y_fitted

	fit = list()
	fit$par = matrix(par, ncol=1, nrow=2)
	rownames(fit$par) = c('ell0','alpha')
	fit$mean = Y_fcast
	fit$fitted = ts(Y_fitted, start = start(y), frequency = frequency(y))
	fit$residuals = Y_residuals

	return(fit)

}
################################################################################



####### OTM as implementade in Fioruci et al (2015)#############################
## Fioruci J.A., Pellegrini T.R., Louzada F., Petropoulos F. (2015). The Optimised
# Theta Method. arXiv preprint, arXiv:1503.03529.
otm.arxiv <- function( y, h=5, s=NULL, theta=NULL, tLineExtrap=expSmoot, g="sAPE",
		approach="c",
		n1=NULL, m=NULL, H=NULL, p=NULL,
		thetaList=seq(from=1,to=5,by=0.5),
		mc.cores=1,...){

	if(!is.ts(y)){ stop("ERROR in otm.arxiv function: y must be a object of time series class.") }
	if(!is.numeric(h)){	stop("ERROR in otm.arxiv function: h must be a positive integer number.")	}
	if(!is.null(theta) && !is.numeric(theta)){ stop("ERROR in otm.arxiv function: theta must be a numeric value higher or equal to 1 or NULL.")}
	if(is.numeric(theta) && theta < 1){	stop("ERROR in otm.arxiv function: theta must be a numeric value higher or equal to 1 or NULL.")}
	if( !is.null(approach) && !is.null(c(n1,m,H,p)) ){stop("ERROR in otm.arxiv function: do approach=NULL if you want to set a new approach for groe parameters.")}
	n = length(y)
	if(is.null(theta) && !is.null(approach)){
		if( any(approach == c('a','b','c','d','e','f','g','h')) ){
			if(approach == 'a'){n1=n-h; m=h; H=h;p=1;}
			if(approach == 'b'){n1=n-h; m=floor(h/2); H=h; p=2;}
			if(approach == 'c'){n1=n-h; m=floor(h/3); H=h; p=3;}
			if(approach == 'd'){n1=n-h; m=1; H=h; p=h;}
			if(approach == 'e'){n1=n-2*h; m=h; H=h; p=2;}
			if(approach == 'f'){n1=n-2*h; m=floor(h/2); H=h; p=4;}
			if(approach == 'g'){n1=n-2*h; m=floor(h/3); H=h; p=6;}
			if(approach == 'h'){n1=n-2*h; m=1; H=h; p=h;}
			if(n1 < 4){n1=4;}
		}else{
			stop("ERROR in otm function: the argument 'approach' must lie between 'a' and 'h')")
		}
	}
	if(is.null(theta) && n1 < 4) stop("ERROR in otm function: n1 < 4)")
	if(is.null(theta) && p > 1+floor((length(y)-n1)/m)){ stop("ERROR in otm function: p > 1+floor((length(y)-n1)/m)") }

	x=y
	fq = frequency(y)
	time_y = time(y)

	if( is.null(s) && any(fq == c(4,12)) ){
		xacf = acf(y,plot=FALSE)$acf[-1,1,1]
		clim = 1.64/sqrt(length(y))*sqrt(cumsum(c(1,2*xacf^2)))
		s = abs(xacf[fq]) > clim[fq]
	}else{
		if(is.null(s)){
			s = FALSE
		}
	}

	if(s){
        y_decomp = decompose(y, type = "multiplicative")$seasonal
        y = y/y_decomp
    }

	if(is.null(theta)){

		lossFunctionList = as.numeric(
			mclapply( X=thetaList, FUN=function(theta) groe( y=y, forecFunction=otm.arxiv, g=g,
														n1=n1, m=m, H=H, p=p, theta=theta, tLineExtrap=tLineExtrap,...),
						mc.cores = mc.cores )
		)

		aux = which.min(lossFunctionList)
		theta = thetaList[aux]
	}

	time_forec = n+(1:h) #time_y[n] + (1:h)/fq
	omega = 1 - 1/theta

	## linear method
	tt = 1:n
	l = lm(y ~ tt) ##lm(y ~ time_y)
	l$mean = l$coeff[1] + l$coeff[2]*time_forec ##l$coeff[1] + l$coeff[2]*time_forec

	## other extrapolation method
	Z = l$fitted.values  +   theta * l$residuals
    X = tLineExtrap(Z, h=h, ...)

	Y_fitted = as.numeric( omega*l$fitted.values + (1-omega)*X$fitted )
	Y_fitted = ts(Y_fitted, start = start(y), frequency = frequency(y))
    Y_fcast = as.numeric( omega*l$mean + (1-omega)*X$mean )
	Y_fcast = ts(Y_fcast, start = end(y)+c(0,1), frequency = frequency(y))
    Y_residuals = y - Y_fitted

	if(s){
		y = y*y_decomp
        Y_fitted = y_decomp * Y_fitted
        Y_fcast = snaive(y_decomp, h = h)$mean * Y_fcast
        Y_residuals = y - Y_fitted
    }

    out = list()
	out$y = x
	out$s = s
    out$mean = Y_fcast
    out$fitted = Y_fitted
    out$residuals = Y_residuals
	out$theta = theta
	if(!is.null(X$model$par)){
		out$tLineExtrap_par = X$model$par
	}
	out$weights = c(omega, 1-omega)

	return(structure(out,class="otm"))
}


stheta <- function (y, h=5, s_type="multiplicative", s_test="default", s=NULL)
{
	if(!is.ts(y)){ stop("ERROR in stheta function: y must be a object of time series class."); }
	if(!is.numeric(h)){	stop("ERROR in stheta function: h must be a positive integer number.");}

  # Conversion of deprecated argument to new arguments.
  if(!is.null(s)){
    if(is.logical(s)){
      s_test = s
    }else{
      if (s == "additive"){
        s_type = "additive"
      }
    }
  }

	n = length(y)
	fq = frequency(y)
	time_y = time(y)
	time_forec = time_y[n] + (1:h)/fq
	#s_type = 'multiplicative'
	#s_test = "default"

	x=y

  #### seasonal test and decomposition ###
	run_s_decomp = seasonal_test(y, s_test)

	if( fq < 3 ){
	  s_type="None";
	}

	if( run_s_decomp ){

          dec <- theta_decomposition(y, s_type)
          s_type <- dec$type
          y <- dec$adjusted

	}
	########################################

	l = lm(y ~ time_y)
	l$mean = l$coeff[1] + l$coeff[2] * time_forec
	Z <- l$fitted.values + 2 * l$residuals
	X <- expSmoot(y=Z, h=h)

	out = stm(y=x, h=h, level=NULL, s_type=s_type, s_test=s_test,
	          par_ini=c(X$par[1]/2, X$par[2]), estimation=FALSE)

  out$likelihood <- NULL
	out$method = 'Standard Theta Method (STheta)'
	out$opt.method = 'Nelder-Mead'
	out$par = as.matrix(c(out$par[1]*2, out$par[2]))
	rownames(out$par) = c('ell0^*','alpha')
	colnames(out$par) = 'MLE'
	return(out)
}

################################################################################

#' @export
print.thetaModel <- function(x,...){

	cat(paste("Forecast method:", x$method, "\n\n"))

  cat(paste("Seasonal decomposition type:", x$s_type, "\n\n"))

  cat(paste("Seasonal test:", x$s_test, "\n\n"))

	cat(paste("Optimisation method:", x$opt.method,"\n\n") )

	cat(paste("Number of theta lines:", 2, "\n\n"))

	cat("Weights for theta lines:\n")
	print(round(x$weights,2))

	cat("\nEstimative of parameters:\n")
	print(round(x$par,2))

	if( !is.null(x$lambda) ){
	  cat("\nBoxCox transformation: lambda =", round(x$lambda,2), "\n")
	}

	if(!is.null(x$lower)&&!is.null(x$upper)){
		cat("\nForecasting points and prediction intervals\n")
		mm = cbind(x$mean,x$lower,x$upper)
		colnames(mm) = c('Mean', colnames(x$lower), colnames(x$upper) )
		level = x$level
		nn = length(level)
		sortNames = c('Mean', unlist( lapply(X=1:nn, FUN=function(X) paste(c('Lo','Hi'), level[X]) ) ) )
		mm = mm[,sortNames,drop=F]
 	}else{
		cat("\nForecasting points\n")
		mm = x$mean
	}

	print( round(mm, 4 ) )

	#if(x$tests[1,1] < 0.02){cat("\nWarning: According with the Teraesvirta Neural Network test with 98% of confidence, the unseasoned time series is not linearity in mean. This model may not be adequate.\n")}
# 	if(is.null(x$num_bootstrap)){
#   	if(x$tests[2,1] < 0.03){
#   	  cat("\nWarning: According to the Shapiro–Wilk test at the 97% confidence level, the deseasonalized residuals appear to deviate from normality. As a result, the prediction intervals may be less reliable. Consider using a bagged version of the model.\n")
#   	}
# 	}

}

#' @export
summary.thetaModel <- function(object,...){

	out = list()

	out$method = object$method

	out$s_type =  object$s_type

	out$s_test =  object$s_test

	out$opt.method = object$opt.method
  out$convergence <- object$convergence
  out$counts <- object$counts
  out["message"] <- list(object$message)

	out$par = object$par

	out$lambda = object$lambda

	if(!is.null(object$lower)&&!is.null(object$upper)){
		mm = cbind(object$mean,object$lower,object$upper)
		colnames(mm) = c('Mean', colnames(object$lower), colnames(object$upper) )
		level = object$level
		nn = length(level)
		sortNames = c('Mean', unlist( lapply(X=1:nn, FUN=function(X) paste(c('Lo','Hi'), level[X]) ) ) )
		mm = mm[,sortNames,drop=F]
 	}else{
		mm = object$mean
	}

	out$statistics = mm

	n = length(object$y)
	out$sigma = sd(object$residuals[3:n])

  if (!is.null(object$likelihood)) {
    ll <- stats::logLik(object)
    np <- attr(ll,"df")
    n <- attr(ll,"nobs")
    aic <- -2*as.numeric(ll) + 2*np
    aicc <- if(n>np+1) aic + 2*np*(np+1)/(n-np-1) else NA_real_
    out$informationCriterions <- cbind(Estimate=c(AIC=aic,AICc=aicc,
                                BIC=-2*as.numeric(ll)+log(n)*np))
  }

	out$tests = object$tests

	if( !is.null(object$num_bootstrap))
	  out$num_bootstrap = object$num_bootstrap

	return(structure(out,class="summ"))
}

#' @export
print.summ <- function(x,...){
	cat(paste("Forecast method:", x$method, "\n\n"))

  cat(paste("Seasonal decomposition type:", x$s_type, "\n\n"))

  cat(paste("Seasonal test:", x$s_test, "\n\n"))

	cat(paste("Optimisation method:", x$opt.method,"\n\n"))

  if (isTRUE(x$convergence != 0L))
    cat("Optimiser code", x$convergence, "-", x$message, "\n\n")
	cat("Estimative of parameters:\n")
	print(round(x$par,2))

	if( !is.null(x$lambda) ){
	  cat("\nBoxCox transformation: lambda =", round(x$lambda,2), "\n")
	}

	cat("\nForecasting points and prediction intervals\n")
	print(x$statistics)

  if (!is.null(x$informationCriterions)) {
    cat("\nConditional information criteria (working scale)\n")
    print(x$informationCriterions)
  }

	#if(x$tests[1,1] < 0.02){cat("\nWarning: According with the Teraesvirta Neural Network test with 98% of confidence, the unseasoned time series is not linearity in mean. This model may not be adequate.\n")}
	# if( is.null( x$num_bootstrap) ) {
	#   if(x$tests[2,1] < 0.03){
	#     cat("\nWarning: According to the Shapiro–Wilk test at the 97% confidence level, the deseasonalized residuals appear to deviate from normality. As a result, the prediction intervals may be less reliable. Consider using a bagged version of the model.\n")
	#   }
	# }
}

#' @export
plot.thetaModel <- function(x, ylim=NULL, xlim=NULL, ylab=NULL, xlab=NULL, main=NULL,...){
	h = length(x$mean)
	time_y = time(x$y)
	time_forec = time(x$mean)

	if(is.null(ylim)){ ylim=c( min(c(x$y,x$fitted,x$mean, x$lower)), max(c(x$y,x$fitted,x$mean, x$upper)));}
	if(is.null(xlim)){ xlim=c(time_y[1],time_forec[h]);}
	if(is.null(ylab)){ ylab="";}
	if(is.null(xlab)){ xlab="";}
	if(is.null(main)){ main=x$method;}

	plot(x$y, xlim=xlim, ylim=ylim, ylab=ylab, xlab=xlab, main=main, ...)

	if(!is.null(x$lower)&&!is.null(x$upper)){
		nlev = length(x$level)
		for(i in nlev:1){
			yy = c(x$lower[1,i],x$upper[1:h,i],x$lower[h:1,i])
			xx = c(time_forec[1], time_forec[1:h], time_forec[h:1])
			polygon(y=yy, x=xx, col=paste('grey', 40+(i-1)*10,sep=''), border=FALSE)
			#points(x$lower[,i], type = "l", col="red")
			#points(x$upper[,i], type = "l", col="red")
		}

		legend("topleft", legend=c('Forecasting', paste(x$level,'% Predict. Interv.', sep='')), lty=rep(1,nlev+1),
			lwd=c(3,rep(10,nlev)), col=c('blue',paste('grey', 40+((1:nlev) -1)*10,sep='') ), bty = "n" )
	}

	points(x$mean, type = "l", col="blue", lwd=3)
}
