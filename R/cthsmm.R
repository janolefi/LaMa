# Internal functions for continuous-time HSMMs, approximated by Markov chains in continuous time
#
# - nTrans transient states, state i is represented by the m_i phases of a Coxian phase type, see coxian_ph()
# - nAbs absorbing states (e.g. death), one state of the chain each
# - M = sum(m) + nAbs states of the chain: the phases of the transient states, then the absorbing states
# - allprobs has one column per transient and absorbing state


# Preparation of the forward algorithm -------------------------------------

# Brings all inputs into the form of the forward algorithm, like prepare_hsmm() in discrete time
# - timediff: length nObs - 1, or nObs (then the first entry of each track is not used)
# - delta: NULL or "stationary", or initial distribution of the transient (and absorbing) states,
#   with nTracks rows if needed
# Returns a list with
# - Q: generator of the chain (sparse, M x M), Qabs: its columns of the absorbing states (M x nAbs)
# - delta: initial distribution of the M states (nTracks x M)
# - state: column of allprobs for each of the M states, absorbing: columns of allprobs of the absorbing states,
#   absorbing_M: the absorbing states among the M
# - timediff[t]: time since observation t - 1 (not used at the first observation of a track)
# - exact[t]: absorption observed exactly at observation t
# - allprobs, shift, start, end, trackID: as in prepare_forward()
prepare_cthsmm <- function(dm, omega, allprobs, timediff, tmax, trackID = NULL, delta = NULL,
                           exact = NULL, logspace = FALSE, eps = 1e-10, iters = 5){
  "c" <- ADoverload("c")

  if(!is.matrix(allprobs)) stop("allprobs needs to be a matrix of dimension c(nObs, nStates + nAbs).")
  nObs <- nrow(allprobs)
  N <- ncol(allprobs)
  nTrans <- length(dm)
  nAbs <- N - nTrans
  tracks <- prepare_tracks(trackID, nObs)

  ## dwell times and conditional transition probabilities
  if(!is.list(dm) || nAbs < 0) {
    stop("dm must be a list with one dwell-time distribution for each transient state, ",
         "and allprobs needs one column for each transient and absorbing state.")
  }
  if(!is.matrix(omega) || ncol(omega) != N || !nrow(omega) %in% c(nTrans, N)) {
    stop("omega must have dimension c(nStates, nStates + nAbs), matching dm and allprobs.")
  }
  omega <- omega[seq_len(nTrans), , drop = FALSE] # rows of the absorbing states are not used
  check_omega(omega[, seq_len(nTrans), drop = FALSE])
  if(!length(tmax) %in% c(1, nTrans)) stop("tmax must have length 1 or nStates, or be a list with the grid of each state.")
  if(is.list(tmax) && !inherits(tmax[[1]], "advector")) {
    for(i in seq_len(nTrans)) {
      if(length(tmax[[i]]) != length(dm[[i]]) || any(diff(c(0, tmax[[i]])) <= 0)) {
        stop("The grid of state ", i, " must have one increasing, positive point for each entry of dm.")
      }
    }
  }
  # the last entry of dm is one interval, not all the remaining mass (only checkable without AD)
  if(!ad_context()) {
    full <- which(vapply(dm, function(d) sum(d) > 1 - 1e-8, TRUE))
    if(length(full) > 0) {
      warning("dm sums to 1 for state ", paste(full, collapse = ", "), ": its last entry should be the probability of ",
              "the interval after tmax, not all the remaining probability. Otherwise the dwell times have no tail, ",
              "and the very large rates make the forward algorithm slow.", call. = FALSE)
    }
  }

  ## time differences
  if(length(timediff) == nObs - 1) timediff <- c(NA, timediff)
  if(length(timediff) != nObs) {
    stop("timediff must have length nObs - 1, or nObs (then the first entry of each track is not used).")
  }
  inside <- !seq_len(nObs) %in% tracks$start # not the first observation of a track
  if(!inherits(timediff, "advector") && (anyNA(timediff[inside]) || any(timediff[inside] < 0))) {
    stop("timediff must be non-negative and not NA within tracks.")
  }

  ## exactly observed absorptions
  absorbing <- nTrans + seq_len(nAbs)
  if(is.null(exact)) exact <- rep(FALSE, nObs)
  if(length(exact) != nObs) stop("exact needs to have length nObs.")
  exact <- exact & inside # the first observation of a track has no time since the last one
  if(any(exact) && nAbs == 0) stop("exact = TRUE needs absorbing states.")

  ## generator of the chain and initial distribution
  m <- vapply(dm, length, 1L)
  Q <- generator_cthsmm(omega, dm, tmax, eps = eps, iters = iters)
  if(!ad_context() && iters > 0) check_phases(Q, dm, tmax)
  absorbing_M <- sum(m) + seq_len(nAbs)
  Qabs <- as.matrix(Q[, absorbing_M, drop = FALSE])
  delta <- cthsmm_delta(delta, Q, m, nAbs, tracks$nTracks)

  scaled <- scale_allprobs(allprobs, logspace)
  # an exact absorption needs an observed absorbing state in that row (only checkable without AD)
  if(any(exact) && !ad_context() && any(rowSums(scaled$allprobs[exact, absorbing, drop = FALSE]) == 0)) {
    stop("exact = TRUE needs an observed absorbing state in that row (allprobs equal to 1 in its column).")
  }
  list(Q = Q, Qabs = Qabs, delta = delta,
       state = c(rep(seq_len(nTrans), m), absorbing), absorbing = absorbing, absorbing_M = absorbing_M,
       timediff = timediff, exact = exact,
       allprobs = scaled$allprobs, shift = scaled$shift,
       start = tracks$start, end = tracks$end, trackID = tracks$trackID)
}

# With too few phases, the correction cannot reach concentrated dwell-time distributions (and can make the
# approximation worse), so warn if the CDF of a phase type is far from the one of dm on the grid (only without AD)
check_phases <- function(Q, dm, tmax, limit = 0.05){
  last <- cumsum(vapply(dm, length, 1L)) # last phase of each state
  for(i in seq_along(dm)) {
    m <- length(dm[[i]])
    if(m == 1) next # exponential
    phases <- last[i] - m + 1:m
    grid <- if(is.list(tmax)) tmax[[i]] else 1:m * rep_len(tmax, length(dm))[i] / (m - 1)
    cdf <- phasetype_cdf(as.matrix(Q[phases, phases]), diff(c(0, grid)))
    error <- max(abs(cdf - cumsum(dm[[i]])))
    if(error > limit) {
      warning("The dwell-time distribution of state ", i, " is not approximated well by ", m, " phases: the CDFs differ ",
              "by up to ", round(error, 2), ". Use more phases, i.e. a longer vector in dm.", call. = FALSE)
    }
  }
}

# REPORT quantities of the forward algorithm (with these names), as report_hsmm() in discrete time
# dm, omega, allprobs, timediff, tmax and trackID as passed by the user (allprobs not on the log scale)
report_cthsmm <- function(inp, dm, omega, allprobs, timediff, tmax, trackID = NULL, eps = 1e-10, iters = 5){
  delta <- inp$delta # of all M states
  Ni <- vapply(dm, length, 1L) # numbers of phases
  type <- "homogeneous"
  REPORT(delta)
  REPORT(Ni)
  REPORT(type)
  REPORT(dm)
  REPORT(omega)
  REPORT(tmax)
  REPORT(timediff)
  REPORT(allprobs)
  REPORT(eps)
  REPORT(iters)
  if(!is.null(trackID)) REPORT(trackID)
  if(any(inp$exact)) {
    exact <- inp$exact
    REPORT(exact)
  }
}

# Initial distribution of the M states (nTracks x M): stationary distribution of the chain,
# or fresh stays, i.e. all mass in the first phase of each transient state (and in the absorbing states)
cthsmm_delta <- function(delta, Q, m, nAbs, nTracks){
  "[<-" <- ADoverload("[<-")
  nTrans <- length(m)
  M <- nrow(Q)
  if(is.null(delta) || identical(delta, "stationary")) {
    # with absorbing states, all mass ends up in them
    if(nAbs > 0) stop("delta needs to be provided if there are absorbing states.")
    return(matrix(stationary_ct(Q), nTracks, M, byrow = TRUE))
  }
  if(is.character(delta)) stop("delta must be numeric or \"stationary\".")
  delta <- as.matrix(delta)
  if(!ncol(delta) %in% c(nTrans, nTrans + nAbs)) delta <- t(delta)
  if(!ncol(delta) %in% c(nTrans, nTrans + nAbs) || !nrow(delta) %in% c(1, nTracks)) {
    stop("delta must be a vector of length nStates (or nStates + nAbs), or a matrix with one row per track.")
  }
  if(nrow(delta) == 1) delta <- delta[rep(1, nTracks), , drop = FALSE]
  first <- c(cumsum(c(1, m))[seq_len(nTrans)], sum(m) + seq_len(nAbs)) # first phase of each state
  delta_M <- matrix(0, nTracks, M)
  delta_M[, first[seq_len(ncol(delta))]] <- delta
  delta_M
}


# Forward algorithm --------------------------------------------------------

# Runs the forward algorithm on the output of prepare_cthsmm(), as run_forward_hsmm() in discrete time
run_forward_cthsmm <- function(inp, tol = 1e-10){
  # value check, only possible without AD
  if(!ad_context() && anyNA(inp$allprobs)) {
    stop("allprobs contains NA values. For missing observations, keep the rows of allprobs at 1, ",
         "e.g. by only filling allprobs[ind, ] with ind = which(!is.na(x)).")
  }
  if(!ad_context() && any(inp$allprobs < 0)) {
    stop("allprobs contains negative values. For log-densities, use logspace = TRUE.")
  }
  # weights of the log-likelihood contributions, only set by scores(); w[t] belongs to observation t
  w <- get_weights(nrow(inp$allprobs))
  l <- forward_cthsmm_ad(inp, tol, w)
  # add back the row maxima of allprobs, if logspace (else shift is zero)
  shift <- inp$shift
  if(!is.null(w)) shift <- w * shift
  as.numeric(l + sum(shift))
}

# forward algorithm in R, taped by RTMB for automatic differentiation
# between observations, phi exp(Q dt) is computed by expAv() without the matrix exponential
# w: optional weights of the log-likelihood contributions (see run_forward_cthsmm())
forward_cthsmm_ad <- function(inp, tol = 1e-10, w = NULL){
  "[<-" <- ADoverload("[<-")
  allprobs <- inp$allprobs
  state <- inp$state # column of allprobs of each of the M states
  M <- ncol(inp$delta)

  # exactly observed absorption: density of entering the observed absorbing state(s),
  # afterwards the chain is in that absorbing state
  # foo: distribution at the time of the observation, probs_abs: allprobs of the absorbing states (1 x nAbs)
  absorb_exactly <- function(foo, probs_abs) {
    enter <- (foo %*% inp$Qabs) * probs_abs
    absorbed <- matrix(0, 1, M)
    absorbed[1, inp$absorbing_M] <- enter
    absorbed
  }

  # log-likelihood contribution of observation t, weighted if w is given
  lc <- function(sumfoo, t) if(is.null(w)) log(sumfoo) else w[t] * log(sumfoo)

  l <- 0
  for(k in seq_along(inp$start)) {
    ind <- inp$start[k]:inp$end[k] # observations of track k

    foo <- inp$delta[k, , drop = FALSE] * allprobs[ind[1], state, drop = FALSE]
    sumfoo <- sum(foo)
    phi <- foo / sumfoo
    l <- l + lc(sumfoo, ind[1])

    for(t in ind[-1]) {
      foo <- t(RTMB::expAv(inp$Q * inp$timediff[t], t(phi), transpose = TRUE, tol = tol, trace = FALSE))
      if(inp$exact[t]) {
        foo <- absorb_exactly(foo, allprobs[t, inp$absorbing, drop = FALSE])
      } else {
        foo <- foo * allprobs[t, state, drop = FALSE]
      }
      sumfoo <- sum(foo)
      phi <- foo / sumfoo
      l <- l + lc(sumfoo, t)
    }
  }
  l
}


# Decoding ------------------------------------------------------------------

# Input of the decoding functions for a model object of forward_cthsmm(), see prepare_decoding()
# Q is built again from the reported dm, omega and tmax, delta is the reported one (M states)
cthsmm_decoding_input <- function(mod){
  nTrans <- length(mod$dm)
  # any given delta: it is replaced below, so the stationary one is not needed
  inp <- prepare_cthsmm(mod$dm, mod$omega, mod$allprobs, mod$timediff, mod$tmax, mod$trackID,
                        delta = rep(1 / nTrans, nTrans), exact = mod$exact, eps = mod$eps, iters = mod$iters)
  inp$delta <- mod$delta
  inp$cthsmm <- TRUE
  inp
}

# Local state probabilities of all states (transient and absorbing), summed over the phases (nObs x N)
# forecast: Pr(S_t = j | x_1, ..., x_t-1) instead of Pr(S_t = j | x_1, ..., x_T)
# expAv() is slow when called directly without AD, so each step is taped once (inputs: vector and time difference)
# and the tape is evaluated at every observation; the number of terms still adapts to the time difference
stateprobs_cthsmm <- function(inp, forecast = FALSE, tol = 1e-10){
  allprobs <- inp$allprobs
  state <- inp$state # column of allprobs of each of the M states
  M <- ncol(inp$delta)
  Q <- inp$Q
  step_forward <- RTMB::MakeTape(function(x) RTMB::expAv(Q * x[M + 1], x[1:M], transpose = TRUE, tol = tol), c(rep(1 / M, M), 1))
  step_backward <- RTMB::MakeTape(function(x) RTMB::expAv(Q * x[M + 1], x[1:M], tol = tol), c(rep(1, M), 1))
  probs <- matrix(NA_real_, nrow(allprobs), M)
  filtered <- matrix(0, nrow(allprobs), M)

  for(k in seq_along(inp$start)) {
    ind <- inp$start[k]:inp$end[k] # observations of track k

    # forward pass: filtered[t, ] is the distribution at t given x_1, ..., x_t
    for(t in ind) {
      if(t == ind[1]) {
        predicted <- inp$delta[k, ]
      } else {
        predicted <- step_forward(c(filtered[t - 1, ], inp$timediff[t])) # filtered exp(Q dt)
      }
      if(forecast) probs[t, ] <- predicted
      if(inp$exact[t]) {
        # exact absorption: the mass enters the observed absorbing states at their rates
        foo <- numeric(M)
        foo[inp$absorbing_M] <- as.vector(predicted %*% inp$Qabs) * allprobs[t, inp$absorbing]
      } else {
        foo <- predicted * allprobs[t, state]
      }
      filtered[t, ] <- foo / sum(foo)
    }
    if(forecast) next

    # backward pass with scaled beta: smoothing probabilities are proportional to filtered * beta
    beta <- rep(1, M)
    probs[ind[length(ind)], ] <- filtered[ind[length(ind)], ]
    for(t in rev(ind[-length(ind)])) {
      # what happens at observation t + 1, applied to beta
      if(inp$exact[t + 1]) {
        u <- as.vector(inp$Qabs %*% (allprobs[t + 1, inp$absorbing] * beta[inp$absorbing_M]))
      } else {
        u <- allprobs[t + 1, state] * beta
      }
      beta <- step_backward(c(u, inp$timediff[t + 1])) # exp(Q dt) u
      beta <- beta / sum(beta)
      probs[t, ] <- filtered[t, ] * beta
    }
  }

  # sum over the phases of each state
  probs <- t(rowsum(t(probs), state))
  probs <- probs / rowSums(probs)
  dimnames(probs) <- list(NULL, paste0("S", seq_len(ncol(probs))))
  probs
}


# Summary -------------------------------------------------------------------

# State process of a model object of forward_cthsmm() for summary(), like hsmm_summary() in discrete time:
# omega, stationary distribution (not with absorbing states, where all mass ends up) and mean dwell times
# states: names of all states, transient and absorbing
cthsmm_summary <- function(mod, states){
  nTrans <- length(mod$dm)
  tmax <- if(is.list(mod$tmax)) mod$tmax else rep_len(mod$tmax, nTrans) # end of the grid, or its points
  omega <- mod$omega[seq_len(nTrans), , drop = FALSE]
  dimnames(omega) <- list(states[seq_len(nTrans)], states)

  # mean dwell time of the phase type: alpha (-B)^-1 1, starting in the first phase
  Q <- generator_cthsmm(omega, mod$dm, tmax, eps = mod$eps, iters = mod$iters)
  state <- rep(seq_len(nTrans), mod$Ni) # state of each phase
  dwell <- sapply(seq_len(nTrans), function(i) {
    B <- as.matrix(Q[which(state == i), which(state == i), drop = FALSE])
    sum(solve(-B)[1, ])
  })
  names(dwell) <- states[seq_len(nTrans)]

  out <- list(omega = omega, dwell = dwell)
  if(length(states) == nTrans) {
    # stationary distribution of the chain, summed over the phases of each state
    out$stationary <- setNames(as.vector(rowsum(as.vector(stationary_ct(Q)), state)), states)
  }
  out
}
