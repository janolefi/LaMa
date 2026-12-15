# notation as in the explanation of the continuous-time construction
# state i: grid of m_i intervals of length delta_i = tmax_i / (m_i - 1), the last one ends at tmax_i + delta_i
# d_i(k): probability that the dwell time falls into interval k, c_i(k): hazard of interval k
# phase k of state i: left at rate lambda_ik = h_ik / c_i(k), ending the stay with probability c_i(k)

# ---- exact references, written directly from the construction ----

# interval probabilities d_i(1), ..., d_i(m) of a dwell-time CDF on the grid
ref_grid_dm <- function(cdf, m, tmax) {
  delta <- tmax / (m - 1)
  diff(c(0, cdf(1:m * delta)))
}

# Coxian phase type of one state: sub-generator B (m x m) and exit rates h (length m)
# tmax: end of the equidistant grid, or the m grid points (right ends of the intervals)
# iters: corrections of the cumulative hazard increments, such that the CDF of the phase type matches d on the grid
ref_coxian <- function(d, tmax, iters = 0) {
  m <- length(d)
  delta <- if(length(tmax) == 1) rep(tmax / max(m - 1, 1), m) else diff(c(0, tmax)) # one phase: one interval (0, tmax]
  cdf <- cumsum(d)
  dH <- -diff(log(1 - c(0, cdf)))     # increments of the cumulative hazard H = -log(1 - F)
  ph <- ref_coxian_hazard(dH, delta)
  input <- dH
  for(r in seq_len(iters)) {
    survival <- sapply(cumsum(delta), function(t) sum(as.matrix(Matrix::expm(ph$B * t))[1, ]))
    input <- input * dH / -diff(log(c(1, survival)))
    ph <- ref_coxian_hazard(input, delta)
  }
  ph
}

# the same for given increments of the cumulative hazard
ref_coxian_hazard <- function(dH, delta) {
  m <- length(dH)
  c_k <- 1 - exp(-dH)               # hazard of interval k
  h <- dH / delta                   # constant hazard rate within interval k
  lambda <- h / c_k                 # rate of leaving phase k
  B <- matrix(0, m, m)
  for(k in seq_len(m - 1)) {
    B[k, k] <- -lambda[k]
    B[k, k + 1] <- lambda[k] * (1 - c_k[k])
  }
  B[m, m] <- -h[m] # last phase: only ends the stay (exponential tail)
  list(B = B, h = h)
}

# generator of the approximating chain (M x M), with nAbs absorbing states as the last states
# omega: nStates x (nStates + nAbs), ending stays enter the first phase of another state
# iters: as the default of forward_cthsmm() and generator_cthsmm()
ref_Q <- function(omega, dm, tmax, iters = 5) {
  N <- length(dm)
  nAbs <- ncol(omega) - N
  m <- lengths(dm)
  first <- c(cumsum(c(1, m)))[1:N] # first phase of each state
  M <- sum(m) + nAbs
  Q <- matrix(0, M, M)
  for(i in 1:N) {
    ph <- ref_coxian(dm[[i]], if(is.list(tmax)) tmax[[i]] else tmax[i], iters)
    rows <- first[i] + 1:m[i] - 1
    Q[rows, rows] <- ph$B
    for(j in setdiff(1:N, i)) Q[rows, first[j]] <- omega[i, j] * ph$h
    for(a in seq_len(nAbs)) Q[rows, sum(m) + a] <- omega[i, N + a] * ph$h
  }
  Q
}

# stationary distribution of a generator: delta Q = 0, sum(delta) = 1
ref_stationary_ct <- function(Q) solve(t(Q + 1), rep(1, nrow(Q)))

# log-likelihood by the forward algorithm with dense matrix exponentials
# delta: initial distribution of the M states (one row per track), P: state-dependent probabilities of the M states
# exact: rows with an exactly observed absorption, there the density of entering the observed absorbing state
# (P is then 1 in the observed absorbing columns); afterwards the chain is in that absorbing state
ref_forward_ct <- function(delta, Q, P, timediff, trackID = rep(1, nrow(P)), exact = rep(FALSE, nrow(P))) {
  delta <- matrix(delta, ncol = ncol(Q))
  l <- 0
  for(t in seq_len(nrow(P))) {
    first <- t == 1 || trackID[t] != trackID[t - 1]
    if(first) {
      phi <- delta[min(match(trackID[t], unique(trackID)), nrow(delta)), ]
    } else {
      phi <- as.vector(phi %*% as.matrix(Matrix::expm(Q * timediff[t])))
    }
    if(exact[t]) {
      foo <- rep(0, ncol(Q))
      absorbing <- which(rowSums(abs(Q)) == 0)
      for(a in absorbing) foo[a] <- sum(phi * Q[, a]) * P[t, a] # density of entering a
    } else {
      foo <- phi * P[t, ]
    }
    l <- l + log(sum(foo))
    phi <- foo / sum(foo)
  }
  l
}

# local state probabilities with dense matrices, smoothed or forecast, summed over the phases of each state
# step into observation t: K_t = exp(Q dt) diag(P_t), or for an exact absorption exp(Q dt) R_t,
# where R_t moves the mass at rate Q[s, a] into the observed absorbing state a
ref_stateprobs_ct <- function(delta, Q, P, timediff, state, trackID = rep(1, nrow(P)), exact = rep(FALSE, nrow(P)),
                              forecast = FALSE) {
  n <- nrow(P)
  M <- ncol(Q)
  delta <- matrix(delta, ncol = M)
  absorbing <- which(rowSums(abs(Q)) == 0)
  first <- c(TRUE, trackID[-1] != trackID[-n])
  K <- lapply(1:n, function(t) {
    if(first[t]) return(NULL)
    G <- as.matrix(Matrix::expm(Q * timediff[t]))
    if(!exact[t]) return(G %*% diag(P[t, ]))
    R <- matrix(0, M, M)
    R[, absorbing] <- Q[, absorbing] %*% diag(P[t, absorbing], length(absorbing))
    G %*% R
  })
  alpha <- beta <- predicted <- matrix(1, n, M)
  for(t in 1:n) {
    if(first[t]) {
      predicted[t, ] <- delta[min(match(trackID[t], unique(trackID)), nrow(delta)), ]
      alpha[t, ] <- predicted[t, ] * P[t, ]
    } else {
      predicted[t, ] <- alpha[t - 1, ] %*% as.matrix(Matrix::expm(Q * timediff[t]))
      alpha[t, ] <- alpha[t - 1, ] %*% K[[t]]
    }
    alpha[t, ] <- alpha[t, ] / sum(alpha[t, ])
  }
  for(t in rev(seq_len(n - 1))) {
    if(!first[t + 1]) beta[t, ] <- K[[t + 1]] %*% beta[t + 1, ]
    beta[t, ] <- beta[t, ] / sum(beta[t, ])
  }
  p <- if(forecast) predicted else alpha * beta
  p <- t(rowsum(t(p), state))
  unname(p / rowSums(p))
}

# ---- small test data: 2 states with Weibull dwell times, 30 irregular observations ----

shape_ct <- c(1.5, 0.8)
scale_ct <- c(2, 3)
m_ct <- c(6, 8)
tmax_ct <- qweibull(0.99, shape_ct, scale_ct)
dm_ct <- lapply(1:2, function(i) ref_grid_dm(function(x) pweibull(x, shape_ct[i], scale_ct[i]), m_ct[i], tmax_ct[i]))
omega_ct <- matrix(c(0, 1, 1, 0), 2)
state_ct <- rep(1:2, m_ct) # state of each phase

set.seed(5)
n_ct <- 30
timediff_ct <- c(NA, rexp(n_ct - 1, 1)) # entry t: time since observation t - 1
P_ct <- matrix(runif(2 * n_ct), n_ct, 2)

# with an absorbing state (death): omega with a third column
omega_abs <- rbind(c(0, 0.8, 0.2), c(0.7, 0, 0.3))
P_abs <- cbind(P_ct, 0)
P_abs[n_ct, ] <- c(0, 0, 1) # death observed at the last observation
