# Replay a static fit on its working scale. Original-scale residuals cannot
# be used after seasonal adjustment or a Box-Cox transformation.
theta_common_mse <- function(fit, xreg) {
  state <- fit$states[[1]]
  y <- fit$y
  if (!is.null(state$lambda)) y <- BoxCox(y, state$lambda)
  if (length(state$season)) {
    season <- theta_season(y, fit$s_type)
    y <- if (state$multiply) y/season else y-season
  }
  state$ell <- fit$par[1]
  reg <- if (length(state$beta))
    as.numeric(as.matrix(xreg) %*% state$beta)[seq_along(y)] else 0
  mu <- theta_ssm(state, y=as.numeric(y)-reg)$mu + reg
  mean((y-mu)[3:length(y)]^2)
}

theta_scores <- function(fit, mixed, xreg) {
  info <- fit$likelihood
  n <- info$n
  k <- info$df
  ll <- as.numeric(logLik(fit))
  if (mixed && !fit$states[[1]]$dynamic) {
    n <- n-2L
    ll <- -n/2 * (log(2*pi*theta_common_mse(fit, xreg))+1)
  }
  aic <- -2*ll + 2*k
  data.frame(n=n, df=k, logLik=ll, AIC=aic,
             AICc=if (n > k+1) aic + 2*k*(k+1)/(n-k-1) else Inf,
             BIC=-2*ll + log(n)*k)
}

auto.theta <- function(y, h=5, level=c(80,90,95), models=c("dstm","dotm"),
                       ic=c("aicc","aic","bic"), retry=TRUE, ...) {
  if (!is.ts(y)) stop("y must be a time series.")
  h <- theta_horizon(h)
  level <- theta_levels(level)
  criteria <- c(aicc="AICc", aic="AIC", bic="BIC")
  ic <- if (missing(ic)) "aicc" else match.arg(tolower(ic), names(criteria))
  candidates <- list(stm=stm, otm=otm, dstm=dstm, dotm=dotm)
  models <- unname(tolower(models))
  if (identical(models, "all")) models <- names(candidates)
  if (!length(models) || anyDuplicated(models) || !all(models %in% names(candidates)))
    stop("Use distinct models from stm, otm, dstm and dotm, or 'all'.")
  if (!isTRUE(retry) && !identical(retry, FALSE)) stop("retry must be TRUE or FALSE.")
  args <- list(...)
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))) ||
      anyDuplicated(names(args)) || !all(names(args) %in% names(formals(stm)))))
    stop("Supply named arguments supported by the individual Theta models.")
  if ("estimation" %in% names(args) && !isTRUE(args$estimation))
    stop("Automatic selection requires estimation = TRUE.")
  args$lambda <- theta_lambda(y, args$lambda)
  mixed <- length(unique(startsWith(models, "d"))) > 1L
  if (mixed)
    warning("Mixed families: approximate selection scores use observations 3 to N. ",
            "The original fits and logLik() are unchanged.", call.=FALSE)

  fits <- vector("list", length(models))
  rows <- vector("list", length(models))
  for (i in seq_along(models)) {
    fn <- candidates[[models[i]]]
    pars <- c(list(y=y, h=h, level=NULL), args)
    fit <- do.call(fn, pars)
    again <- retry && fit$convergence != 0L
    if (again) {
      pars$control$maxit <- max(5000L, pars$control$maxit)
      fit <- do.call(fn, pars)
    }
    fits[[i]] <- fit
    rows[[i]] <- data.frame(model=models[i], theta_scores(fit, mixed, args$xreg),
                            convergence=fit$convergence, retried=again)
  }
  tab <- do.call(rbind, rows)
  score <- tab[[criteria[[ic]]]]
  eligible <- tab$convergence == 0L & is.finite(score)
  if (!any(eligible))
    stop("No converged model with a finite ", criteria[[ic]],
         ". Check sample size and optimisation controls.")
  winner <- which.min(replace(score, !eligible, Inf))
  tab$selected <- seq_along(models) == winner
  out <- fits[[winner]]
  if (length(level)) out <- theta_intervals(out, level, 10000L)
  out$selected <- models[winner]
  out$selection <- tab
  out$ic <- ic
  out$approximate <- mixed
  out
}
