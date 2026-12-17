# Fiorucci et al. (2016), equations 11-20, on the adjusted scale.
theta_ssm <- function(state, h = length(y), draws = 0L, y = NULL) {
  fitting <- !is.null(y)
  init <- fitting && state$dynamic
  params <- c(state$alpha, state$theta, if (init) 0 else state$A,
              if (init) 0 else state$B, state$ell, if (fitting) 0 else state$avg,
              if (draws) state$sd else 0)
  dims <- c(if (fitting) length(y) else state$n, h, draws, state$dynamic)
  ans <- .Call(C_theta_ssm, as.double(params), as.integer(dims),
               if (fitting) as.double(y))
  if (!fitting) return(ans)
  state$A <- ans[[2]][1]
  state$B <- ans[[2]][2]
  state$ell <- ans[[2]][3]
  state$avg <- ans[[2]][4]
  list(mu=ans[[1]], state=state)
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
