# Optional tidyverts interface. Keep fabletools objects out of package load.
TD_stm <- function(formula, ...) td_definition("stm", substitute(formula), parent.frame(), ...)
TD_otm <- function(formula, ...) td_definition("otm", substitute(formula), parent.frame(), ...)
TD_dstm <- function(formula, ...) td_definition("dstm", substitute(formula), parent.frame(), ...)
TD_dotm <- function(formula, ...) td_definition("dotm", substitute(formula), parent.frame(), ...)
TD_auto_theta <- function(formula, ...) td_definition("auto.theta", substitute(formula), parent.frame(), ...)

TD_bagged_stm <- function(formula, ...) td_definition("bagged_stm", substitute(formula), parent.frame(), ...)
TD_bagged_otm <- function(formula, ...) td_definition("bagged_otm", substitute(formula), parent.frame(), ...)
TD_bagged_dstm <- function(formula, ...) td_definition("bagged_dstm", substitute(formula), parent.frame(), ...)
TD_bagged_dotm <- function(formula, ...) td_definition("bagged_dotm", substitute(formula), parent.frame(), ...)

td_definition <- function(.method, .formula, .caller, ..., period=NULL) {
  if (!requireNamespace("fabletools", quietly=TRUE) ||
      !requireNamespace("tsibble", quietly=TRUE) ||
      !requireNamespace("distributional", quietly=TRUE))
    stop("Install fabletools, tsibble and distributional to use TD_* models.")
  force(.caller)
  args <- list(...)
  bagged <- startsWith(.method, "bagged_")
  fn <- switch(sub("^bagged_", "", .method), stm=stm, otm=otm, dstm=dstm,
               dotm=dotm, auto.theta=auto.theta)
  allowed <- setdiff(names(formals(stm)), c("y", "h", "level", "xreg"))
  if (identical(fn, auto.theta)) allowed <- c(allowed, "models", "ic", "retry")
  if (bagged) allowed <- c(setdiff(allowed, "s"), "num_bootstrap", "bs_bootstrap", "bs_method")
  if (length(args) && (is.null(names(args)) || any(!names(args) %in% allowed)))
    stop("Use named model options, formula regressors and forecast(h = ...) or new_data.")
  k <- args$lambda
  if (!is.null(k) && !identical(k, "auto") &&
      !(is.numeric(k) && length(k)==1L && is.finite(k) && k >= 0))
    stop("TD_* models require non-negative lambda, NULL or 'auto'.")
  lhs <- if (is.call(.formula) && identical(.formula[[1]], as.name("~")))
    .formula[[2]] else .formula
  if (is.call(lhs) && (length(lhs)!=2L || !identical(lhs[[1]], as.name("log")) ||
                       !is.symbol(lhs[[2]]) || !is.null(k)))
    stop("Use an untransformed response and specify lambda once as a model option.")
  if (bagged && is.call(.formula) && identical(.formula[[1]], as.name("~")))
    stop("Bagged Theta models do not support regressors.")
  specials <- fabletools::new_specials(
    xreg=fabletools::special_xreg(default_intercept=FALSE))
  cls <- fabletools::new_model_class(toupper(.method), train=td_train,
    specials=specials, .env=environment(td_train))
  fabletools::new_model_definition(cls, !!.formula, .fn=fn, .args=args, .bagged=bagged,
                                   period=period, .env=.caller)
}

td_regressors <- function(specials, n) {
  if (!length(specials$xreg)) return(NULL)
  x <- do.call(cbind, specials$xreg)
  if (!ncol(x)) return(NULL)
  if (nrow(x)!=n || any(!is.finite(x)))
    stop("Supply complete, finite regressors for each observation.")
  x
}

td_train <- function(.data, specials, .fn, .args, .bagged, period=NULL, ...) {
  vars <- tsibble::measured_vars(.data)
  if (length(vars)!=1L) stop("Expected one response series.")
  y <- .data[[vars]]
  if (!is.numeric(y) || any(!is.finite(y)))
    stop("The response must contain only finite numeric values.")
  if (!tsibble::is_regular(.data) || any(tsibble::has_gaps(.data)$.gaps))
    stop("TD_* models require a regular index without gaps.")
  m <- fabletools::get_frequencies(period, .data, .auto="smallest")
  if (length(m)!=1L || !is.finite(m) || m < 1 || abs(m-round(m))>1e-7)
    stop("Specify one positive integer seasonal period with period = ...")
  x <- td_regressors(specials, length(y))
  if (.bagged && !is.null(x)) stop("Bagged Theta models do not support regressors.")
  # twoTL expects one future row for h=1. It is excluded from estimation
  # and its forecast is discarded. Actual future regressors come from new_data.
  if (!is.null(x)) .args$xreg <- rbind(x, 0)
  series <- ts(y, frequency=unname(round(m)))
  fit <- if (.bagged) theta_bagged_fit(series, .fn, .args) else
    do.call(.fn, c(list(y=series, h=1L, level=NULL), .args))
  .args$xreg <- NULL
  fit$states[[1]]$future <- NULL
  fit$mean <- fit$median <- NULL
  # Two dates distinguish a skipped first step from a change of interval.
  next_index <- tsibble::new_data(.data, n=2)[[tsibble::index_var(.data)]]
  structure(list(fit=fit, fn=.fn, args=.args, bagged=.bagged, period=period,
                 regressors=colnames(x), next_index=next_index), class="td_theta")
}

td_future <- function(object, new_data, specials) {
  idx <- new_data[[tsibble::index_var(new_data)]]
  dates <- unique(idx)
  j <- seq_len(min(2L, length(dates)))
  if (!isTRUE(all(dates[j] == object$next_index[j])) ||
      !tsibble::is_regular(new_data) || any(tsibble::has_gaps(new_data)$.gaps))
    stop("new_data must continue the training index without gaps.")
  x <- td_regressors(specials, nrow(new_data))
  if (!identical(colnames(x), object$regressors))
    stop("Future regressors must match the training columns.")
  x
}

td_distribution <- function(mu, sigma, lambda) {
  if (is.null(lambda)) return(distributional::dist_normal(mu, sigma))
  if (lambda == 0) return(distributional::dist_lognormal(mu, sigma))
  if (lambda == 1) return(distributional::dist_normal(mu + 1, sigma))
  distributional::dist_transformed(distributional::dist_normal(mu, sigma),
    transform=function(z) InvBoxCox(z, lambda),
    inverse=function(y) BoxCox(y, lambda))
}

forecast.td_theta <- function(object, new_data, specials=NULL, ...) {
  h <- nrow(new_data)
  x <- td_future(object, new_data, specials)
  if (length(object$fit$states) > 1L) {
    paths <- theta_bagged_paths(object$fit$states, h)
    return(distributional::dist_sample(lapply(seq_len(h), function(i) paths[i, ])))
  }
  state <- object$fit$states[[1]]
  # Restore seasonality before estimating the variance on the Box-Cox scale.
  lambda <- state$lambda
  state$lambda <- NULL
  mu <- as.numeric(theta_project(state, h, future=x))
  paths <- theta_project(state, h, draws=10000L, future=x)
  td_distribution(mu, apply(paths, 1, sd), lambda)
}

fitted.td_theta <- function(object, ...) as.numeric(fitted(object$fit))
residuals.td_theta <- function(object, type="innovation", ...) {
  f <- object$fit
  if (type == "response") return(as.numeric(residuals(f)))
  # Undo the output transformations for innovation diagnostics in augment().
  state <- f$states[[1]]
  e <- if (is.null(f$lambda)) residuals(f) else
    BoxCox(f$y, f$lambda) - BoxCox(f$fitted, f$lambda)
  if (isTRUE(state$multiply)) {
    positions <- (seq_along(e) - length(e) - 1L) %% length(state$season) + 1L
    e <- e / state$season[positions]
  }
  as.numeric(e)
}
tidy.td_theta <- function(x, ...) {
  if (!x$bagged) return(tidy(x$fit))
  d <- x$fit$bootstrap
  terms <- c("ell0", "alpha", "theta")
  tibble::tibble(component=rep(d$component, each=3L),
                 original=rep(d$original, each=3L),
                 lambda=rep(d$lambda, each=3L),
                 term=rep(terms, nrow(d)),
                 estimate=as.numeric(t(as.matrix(d[terms]))),
                 convergence=rep(d$convergence, each=3L),
                 evaluations=rep(d$evaluations, each=3L))
}
glance.td_theta <- function(x, ...) {
  f <- x$fit
  out <- glance(f)
  out$convergence <- f$convergence
  out$evaluations <- unname(f$counts[1])
  if (!is.null(f$selection)) {
    winner <- f$selection[f$selection$selected, ]
    out$selected <- f$selected
    out$ic <- f$ic
    out$selection_score <- winner[[switch(f$ic, aicc="AICc", aic="AIC", bic="BIC")]]
    out$selection_n <- winner$n
    out$approximate <- f$approximate
  }
  if (x$bagged) {
    codes <- f$bootstrap$convergence
    out$num_bootstrap <- length(codes)
    out$converged <- sum(codes==0)
    out$non_converged <- sum(codes!=0)
    out$convergence_rate <- mean(codes==0)
  }
  out$AIC <- if (length(f$states)==1L) stats::AIC(f) else NA_real_
  out$BIC <- if (length(f$states)==1L) stats::BIC(f) else NA_real_
  out
}
model_sum.td_theta <- function(x) x$fit$method
report.td_theta <- function(object, ...) {
  if (!is.null(object$fit$selection)) {
    f <- object$fit
    cat("Selected", toupper(f$selected), "by", f$ic,
        if (f$approximate) "(approximate scores on observations 3 to N)", "\n")
    print(f$selection, row.names=FALSE)
  }
  if (object$bagged) {
    d <- object$fit$bootstrap
    cat(nrow(d), "histories,", sum(d$convergence!=0, na.rm=TRUE),
        "nonzero convergence codes. Original series coefficients follow.\n")
  }
  print(object$fit$par)
  if (isTRUE(object$fit$convergence != 0L)) cat(object$fit$message, "\n")
}
refit.td_theta <- function(object, new_data, specials=NULL, ...) {
  td_train(new_data, specials, object$fn, object$args, object$bagged, object$period)
}
generate.td_theta <- function(x, new_data, specials=NULL, ...) {
  if (".innov" %in% names(new_data)) stop("Only Gaussian innovations are supported.")
  reg <- td_future(x, new_data, specials)
  groups <- split(seq_len(nrow(new_data)), new_data$.rep)
  sim <- numeric(nrow(new_data))
  for (i in groups) {
    future <- if (!is.null(reg)) reg[i,,drop=FALSE]
    states <- x$fit$states
    k <- if (length(states)>1L) sample.int(length(states), 1L) else 1L
    sim[i] <- as.numeric(theta_project(states[[k]], length(i), 1L, future))
  }
  new_data$.sim <- sim
  new_data
}
