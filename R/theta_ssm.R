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

# Fiorucci et al. (2016), equations 11-20. Work on the adjusted scale.
# With y, return one-step fits and the terminal state. Otherwise continue
# from that state, deterministically or with one simulated path per column.
theta_ssm <- function(state, h = length(y), draws = 0L, y = NULL) {
  fitting <- !is.null(y)
  a <- state$alpha
  decay <- 1 - a
  weight <- 1 - 1/state$theta
  dynamic <- state$dynamic
  A <- state$A
  B <- state$B
  ell <- state$ell
  avg <- state$avg

  if (fitting) {
    ans <- numeric(h)
    avg <- y[1]
    if (dynamic) {
      A <- avg
      B <- 0
      ans[1] <- avg
    } else {
      ans[1] <- ell + weight*(A + B)
    }
    ell <- a*avg + decay*ell
    steps <- seq_len(h - 1L)
  } else {
    ans <- matrix(0, h, max(1L, draws))
    steps <- seq_len(h)
  }

  for (j in steps) {
    i <- if (fitting) j else state$n + j - 1L
    mu <- ell + weight*(A*decay^i + B*(1 - decay^(i+1))/a)
    if (fitting) {
      ans[j+1L] <- mu
      z <- y[j+1L]
    } else {
      z <- if (draws) mu + rnorm(draws, sd = state$sd) else mu
      ans[j, ] <- z
    }
    ell <- a*z + decay*ell
    # The slope uses the previous mean. Static trends stay fixed.
    if (dynamic) B <- ((i-1)*B + 6*(z-avg)/(i+1))/(i+2)
    if (dynamic || fitting) avg <- (i*avg + z)/(i+1)
    if (dynamic) A <- avg - B*(i+2)/2
  }

  if (!fitting) return(ans)
  state$A <- A
  state$B <- B
  state$ell <- ell
  state$avg <- avg
  list(mu = ans, state = state)
}

# Undo adjustments in reverse order, preserving vector/matrix dimensions.
theta_restore <- function(x, season, multiply, lambda) {
  if (length(season)) x <- if (multiply) x * season else x + season
  if (!is.null(lambda)) x[] <- InvBoxCox(x, lambda)
  x
}

theta_project <- function(state, h, draws = 0L, future = NULL) {
  if (length(state$beta)) {
    if (is.null(future)) future <- state$future
    future <- as.matrix(future)
    if (nrow(future) < h || ncol(future) != length(state$beta))
      stop("Supply future xreg rows for the requested horizon.")
  } else if (!is.null(future)) stop("Model fitted without xreg.")

  ans <- theta_ssm(state, h, draws)
  if (length(state$beta))
    ans <- ans + as.numeric(future[seq_len(h), , drop=FALSE] %*% state$beta)
  season <- if (length(state$season)) rep_len(state$season, h)
  theta_restore(ans, season, state$multiply, state$lambda)
}
