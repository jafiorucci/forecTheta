# Reference implementation from forecTheta 3.2.0. Keep independent of the C code.
# Fiorucci et al. (2016), equations 11-20. Work on the adjusted scale.
# With y, return one-step fits and the terminal state. Otherwise continue
# from that state, deterministically or with one simulated path per column.
theta_ssm_reference <- function(state, h = length(y), draws = 0L, y = NULL) {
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
