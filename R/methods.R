theta_levels <- function(level) {
  if (!is.null(level) && (!length(level) || any(!is.finite(level) | level<=0 | level>=100)))
    stop("Specify interval levels between 0 and 100.")
  sort(unique(level))
}

theta_horizon <- function(h) {
  if (!is.numeric(h) || length(h)!=1L || !is.finite(h) || h<1 || h!=floor(h))
    stop("Expected a positive integer horizon.")
  h
}

forecast.thetaModel <- function(object, h=length(object$mean), level=object$level,
                                xreg=NULL, ...) {
  h <- theta_horizon(h)
  level <- theta_levels(level)
  series <- function(z) ts(z,start=start(object$mean),frequency=frequency(object$y))
  out <- list(method=object$method,model=object,x=object$y,
              fitted=object$fitted,residuals=object$residuals,level=level)
  if (is.null(xreg) && h<=length(object$mean) && all(level %in% object$level)) {
    out$mean <- series(as.numeric(object$mean)[seq_len(h)])
    if (length(level)) {
      k <- match(level,object$level)
      out$lower <- series(object$lower[seq_len(h),k,drop=FALSE])
      out$upper <- series(object$upper[seq_len(h),k,drop=FALSE])
    }
  } else {
    states <- object$states
    if (!length(states)) stop("Refit with the current version of forecTheta.")
    if (length(states)==1L)
      out$mean <- series(as.numeric(theta_project(states[[1]], h, future=xreg)))
    if (length(level) || length(states)>1L) {
      paths <- theta_bagged_paths(states, h, future=xreg)
      if (length(states)>1L) out$mean <- series(rowMeans(paths))
      if (length(level)) {
        q <- bootstrap_quantiles(paths,level)
        out$lower <- series(q[,2*seq_along(level)-1,drop=FALSE])
        out$upper <- series(q[,2*seq_along(level),drop=FALSE])
      }
    }
  }
  if (length(level)) colnames(out$lower) <- colnames(out$upper) <- paste0(level,"%")
  structure(out,class="forecast")
}

accuracy.thetaModel <- function(object, ...) accuracy(forecast(object), ...)
coef.thetaModel <- function(object, ...) structure(as.numeric(object$par),names=rownames(object$par))
nobs.thetaModel <- function(object, ...) length(object$y)
fitted.thetaModel <- function(object, ...) object$fitted
residuals.thetaModel <- function(object, ...) object$residuals

simulate.thetaModel <- function(object, nsim=length(object$mean), seed=NULL,
                                xreg=NULL, ...) {
  if (!length(object$states)) stop("Refit with the current version of forecTheta.")
  if (!is.null(seed)) {
    old <- get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit(if (is.null(old)) rm(".Random.seed",envir=.GlobalEnv)
            else assign(".Random.seed",old,envir=.GlobalEnv))
    set.seed(seed)
  }
  k <- if(length(object$states)>1L) sample.int(length(object$states),1L) else 1L
  z <- theta_project(object$states[[k]],theta_horizon(nsim),1L,xreg)
  ts(as.numeric(z),start=start(object$mean),frequency=frequency(object$y))
}

logLik.thetaModel <- function(object, ...) {
  if (length(object$states)!=1L || is.null(object$likelihood))
    stop("No single conditional likelihood for this fit.")
  info <- object$likelihood
  structure(-info$n/2*(log(2*pi*info$mse)+1),df=info$df,nobs=info$n,class="logLik")
}

tidy.thetaModel <- function(x, ...) {
  b <- stats::coef(x)
  tibble::tibble(term=names(b),estimate=unname(b))
}
glance.thetaModel <- function(x, ...) {
  tibble::tibble(method=x$method,nobs=length(x$y),
                 RMSE=sqrt(mean(x$residuals^2)))
}
augment.thetaModel <- function(x, ...) {
  tibble::tibble(time=as.numeric(time(x$y)),y=as.numeric(x$y),
                 .fitted=as.numeric(x$fitted),.resid=as.numeric(x$residuals))
}

theta_lambda <- function(y, lambda) {
  if (!identical(lambda, "auto")) return(lambda)
  power <- BoxCox.lambda(y, lower=0, upper=1)
  if (power < 0.01) 0 else power
}

initial_level <- function(y, lambda) {
  as.numeric(BoxCox(y[1], lambda))/2
}
