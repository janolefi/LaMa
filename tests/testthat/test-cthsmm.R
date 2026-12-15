expect_close <- function(object, expected, tolerance = 1e-7) {
  expect_equal(as.numeric(object), as.numeric(expected), tolerance = tolerance)
}

# initial distribution of the M states: fresh stays in the first phases
fresh_ct <- function(delta, m, nAbs = 0) {
  first <- cumsum(c(1, m))[seq_along(m)]
  replace(numeric(sum(m) + nAbs), first, delta)
}

# model object with Weibull shapes as parameters, other arguments for forward_cthsmm()
ct_model <- function(allprobs = P_ct, omega = omega_ct, ...) {
  nll <- function(par) {
    "c" <- RTMB::ADoverload("c")
    dm <- lapply(1:2, function(i) {
      delta <- tmax_ct[i] / (m_ct[i] - 1)
      diff(c(0, RTMB::pweibull(1:m_ct[i] * delta, exp(par$log_shape[i]), scale_ct[i])))
    })
    -forward_cthsmm(dm, omega, allprobs, timediff_ct[-1], tmax_ct, ...)
  }
  lama(RTMB::MakeADFun(nll, list(log_shape = log(shape_ct)), silent = TRUE))
}

# ---- phase-type approximation ----

test_that("coxian_ph matches the construction", {
  for(i in 1:2) {
    ph <- coxian_ph(dm_ct[[i]], tmax_ct[i])
    ref <- ref_coxian(dm_ct[[i]], tmax_ct[i])
    expect_close(as.matrix(ph$B), ref$B)
    expect_close(ph$exit, ref$h)
  }
})

test_that("coxian_ph: exit probability and expected time of each interval are exact", {
  d <- dm_ct[[1]]
  m <- length(d)
  delta <- tmax_ct[1] / (m - 1)
  ph <- coxian_ph(d, tmax_ct[1])
  lambda <- -diag(as.matrix(ph$B))
  c_k <- d / (1 - c(0, cumsum(d))[1:m])
  # the stay ends in phase k with probability c_i(k)
  expect_close((ph$exit / lambda)[-m], c_k[-m])
  # expected time in phase k = expected time in interval k under the constant hazard h
  expect_close(1 / lambda[-m], ((1 - exp(-ph$exit * delta)) / ph$exit)[-m])
})

test_that("coxian_ph: the dwell-time distribution converges to the true one", {
  cdf <- function(x) pweibull(x, 1.5, 2)
  tmax <- qweibull(0.99, 1.5, 2)
  t <- seq(0, 6, length.out = 61)
  error <- sapply(c(10, 20, 50), function(m) {
    B <- as.matrix(coxian_ph(ref_grid_dm(cdf, m, tmax), tmax)$B)
    survival <- sapply(t, function(s) sum(as.matrix(Matrix::expm(B * s))[1, ]))
    max(abs(survival - (1 - cdf(t))))
  })
  expect_true(all(diff(error) < 0))
  expect_lt(error[3], 0.01)
  # mean dwell time from the first phase, alpha (-B)^-1 1
  B <- as.matrix(coxian_ph(ref_grid_dm(cdf, 50, tmax), tmax)$B)
  expect_equal(sum(solve(-B)[1, ]), 2 * gamma(1 + 1 / 1.5), tolerance = 1e-3)
})

test_that("generator_cthsmm matches the construction, with and without absorbing states", {
  Q <- as.matrix(generator_cthsmm(omega_ct, dm_ct, tmax_ct))
  expect_close(Q, ref_Q(omega_ct, dm_ct, tmax_ct))
  expect_close(rowSums(Q), rep(0, sum(m_ct)), tolerance = 1e-10)
  Q <- as.matrix(generator_cthsmm(omega_abs, dm_ct, tmax_ct))
  expect_close(Q, ref_Q(omega_abs, dm_ct, tmax_ct))
  expect_equal(dim(Q), c(sum(m_ct) + 1, sum(m_ct) + 1))
  expect_true(all(Q[sum(m_ct) + 1, ] == 0)) # absorbing
})

test_that("coxian_ph: correction of the hazard increments", {
  # equidistant and other grids
  points <- cumsum(seq(0.2, 1, length.out = m_ct[1]))
  dm <- diff(c(0, pweibull(points, shape_ct[1], scale_ct[1])))
  for(iters in c(1, 5)) {
    ph <- coxian_ph(dm_ct[[2]], tmax_ct[2], iters = iters)
    expect_close(ph$B, ref_coxian(dm_ct[[2]], tmax_ct[2], iters)$B)
    ph <- coxian_ph(dm, points, iters = iters)
    expect_close(ph$B, ref_coxian(dm, points, iters)$B)
  }
  # the CDF gets closer to the true one on the grid, mean and sd as well
  m <- 30
  mean <- 4.5
  sd <- 2
  tmax <- qgamma2(0.99, mean, sd)
  dm <- ref_grid_dm(function(x) pgamma2(x, mean, sd), m, tmax)
  fit <- sapply(c(0, 5, 50), function(iters) {
    B <- coxian_ph(dm, tmax, iters = iters)$B
    inv <- solve(-B)
    mu <- sum(inv[1, ])
    c(error = max(abs(phasetype_cdf(B, rep(tmax / (m - 1), m)) - cumsum(dm))),
      mean = mu, sd = sqrt(2 * sum((inv %*% inv)[1, ]) - mu^2))
  })
  expect_true(all(diff(fit["error", ]) < 0))
  expect_lt(fit["error", 3], 1e-3)
  expect_equal(fit[c("mean", "sd"), 3], c(mean = mean, sd = sd), tolerance = 0.01)
  # one phase is exact, nothing to correct
  expect_equal(coxian_ph(pexp(2, 0.8), 2, iters = 5), coxian_ph(pexp(2, 0.8), 2))
  # with AD, the CDF is computed by expAv()
  f <- function(p) {
    "c" <- RTMB::ADoverload("c")
    coxian_ph(diff(c(0, RTMB::pweibull(points, p[1], p[2]))), points, iters = 5)$exit
  }
  p <- c(shape_ct[1], scale_ct[1])
  F <- RTMB::MakeTape(f, c(1, 1))
  expect_close(F(p), f(p))
  numeric_jac <- sapply(1:2, function(j) {
    e <- replace(0 * p, j, 1e-5)
    (f(p + e) - f(p - e)) / 2e-5
  })
  expect_close(F$jacobian(p), numeric_jac, tolerance = 1e-5)
})

test_that("iters of generator_cthsmm, forward_cthsmm and the model object", {
  Q <- ref_Q(omega_ct, dm_ct, tmax_ct, iters = 0)
  expect_close(as.matrix(generator_cthsmm(omega_ct, dm_ct, tmax_ct, iters = 0)), Q)
  expect_error(generator_cthsmm(omega_ct, dm_ct, tmax_ct, iters = 1.5), "non-negative integer")
  llk <- ref_forward_ct(ref_stationary_ct(Q), Q, P_ct[, state_ct], timediff_ct)
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, iters = 0, report = FALSE), llk)
  # summary and state probabilities use the iters of the model
  mod <- ct_model(iters = 0)
  expect_equal(mod$iters, 0)
  expect_close(summary(mod)$dwell, sapply(1:2, function(i) sum(solve(-ref_coxian(dm_ct[[i]], tmax_ct[i])$B)[1, ])))
  expect_close(stateprobs(mod), ref_stateprobs_ct(ref_stationary_ct(Q), Q, P_ct[, state_ct], timediff_ct, state_ct))
})

test_that("forward_cthsmm: warning if there are too few phases", {
  # sd = 0.28 mean cannot be reached with 10 phases
  tmax <- qgamma2(0.99, 4.5, 0.28 * 4.5)
  dm <- function(m) list(ref_grid_dm(function(x) pgamma2(x, 4.5, 0.28 * 4.5), m, tmax), dm_ct[[2]])
  f <- function(m, ...) forward_cthsmm(dm(m), omega_ct, P_ct, timediff_ct[-1], c(tmax, tmax_ct[2]), report = FALSE, ...)
  expect_warning(f(10), "state 1 is not approximated well by 10 phases")
  expect_silent(f(40))
  expect_silent(f(10, iters = 0)) # no correction, no check
})

# ---- forward algorithm ----

test_that("forward_cthsmm matches the forward algorithm with dense matrix exponentials", {
  Q <- ref_Q(omega_ct, dm_ct, tmax_ct)
  P <- P_ct[, state_ct]
  # stationary start
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE),
               ref_forward_ct(ref_stationary_ct(Q), Q, P, timediff_ct))
  # fresh stays at the start
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, delta = c(0.3, 0.7), report = FALSE),
               ref_forward_ct(fresh_ct(c(0.3, 0.7), m_ct), Q, P, timediff_ct))
  # two tracks, timediff of length nObs
  ID <- rep(1:2, c(12, 18))
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct, tmax_ct, trackID = ID, report = FALSE),
               ref_forward_ct(ref_stationary_ct(Q), Q, P, timediff_ct, ID))
  delta <- rbind(c(0.3, 0.7), c(0.9, 0.1))
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct, tmax_ct, trackID = ID, delta = delta, report = FALSE),
               ref_forward_ct(rbind(fresh_ct(delta[1, ], m_ct), fresh_ct(delta[2, ], m_ct)), Q, P, timediff_ct, ID))
})

test_that("forward_cthsmm: absorbing state observed at a time or exactly", {
  Q <- ref_Q(omega_abs, dm_ct, tmax_ct)
  P <- P_abs[, c(state_ct, 3)]
  delta <- fresh_ct(c(0.6, 0.4), m_ct, nAbs = 1)
  # absorbed by the last observation (interval-censored)
  expect_close(forward_cthsmm(dm_ct, omega_abs, P_abs, timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4), report = FALSE),
               ref_forward_ct(delta, Q, P, timediff_ct))
  # absorbed exactly at the last observation: density of entering the absorbing state
  exact <- c(rep(FALSE, n_ct - 1), TRUE)
  ref <- ref_forward_ct(delta, Q, P, timediff_ct, exact = exact)
  expect_close(forward_cthsmm(dm_ct, omega_abs, P_abs, timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4),
                              exact = exact, report = FALSE), ref)
  # the density is the derivative of the probability of being absorbed by then
  absorbed_by <- function(h) {
    td <- timediff_ct
    td[n_ct] <- td[n_ct] + h
    exp(ref_forward_ct(delta, Q, P, td))
  }
  without_last <- ref_forward_ct(delta, Q, P[-n_ct, ], timediff_ct[-n_ct])
  expect_equal(ref - without_last, log((absorbed_by(1e-5) - absorbed_by(-1e-5)) / 2e-5) - without_last, tolerance = 1e-6)
  # delta of length nStates + nAbs
  expect_close(forward_cthsmm(dm_ct, omega_abs, P_abs, timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4, 0), report = FALSE),
               ref_forward_ct(delta, Q, P, timediff_ct))
  expect_error(forward_cthsmm(dm_ct, omega_abs, P_abs, timediff_ct[-1], tmax_ct, report = FALSE), "delta needs to be provided")
  # two absorbing states (e.g. two causes of death), only the second one observed
  omega2 <- rbind(c(0, 0.6, 0.1, 0.3), c(0.5, 0, 0.4, 0.1))
  Q <- ref_Q(omega2, dm_ct, tmax_ct)
  P2 <- cbind(P_ct, 0, 0)
  P2[n_ct, ] <- c(0, 0, 0, 1)
  delta <- fresh_ct(c(0.6, 0.4), m_ct, nAbs = 2)
  for(exact in list(rep(FALSE, n_ct), c(rep(FALSE, n_ct - 1), TRUE))) {
    expect_close(forward_cthsmm(dm_ct, omega2, P2, timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4), exact = exact, report = FALSE),
                 ref_forward_ct(delta, Q, P2[, c(state_ct, 3, 4)], timediff_ct, exact = exact))
  }
})

test_that("forward_cthsmm: exact gradients with AD", {
  f <- function(par) {
    "c" <- RTMB::ADoverload("c") # c(0, x) would drop the AD class of x
    dm <- lapply(1:2, function(i) {
      delta <- tmax_ct[i] / (m_ct[i] - 1)
      diff(c(0, RTMB::pweibull(1:m_ct[i] * delta, exp(par[i]), exp(par[2 + i]))))
    })
    forward_cthsmm(dm, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE)
  }
  p <- log(c(shape_ct, scale_ct))
  F <- RTMB::MakeTape(f, p)
  expect_close(F(p), f(p))
  numeric_grad <- sapply(seq_along(p), function(j) {
    e <- replace(0 * p, j, 1e-5)
    (f(p + e) - f(p - e)) / 2e-5
  })
  expect_close(F$jacobian(p), numeric_grad, tolerance = 1e-5)
  # with an exactly observed absorption, also followed by another row of the same track
  exact <- c(rep(FALSE, n_ct - 1), TRUE, FALSE)
  P <- rbind(P_abs, c(0, 0, 1))
  g <- function(par) {
    "c" <- RTMB::ADoverload("c")
    lambda <- exp(par)
    dm <- lapply(1:2, function(i) diff(c(0, RTMB::pexp(1:m_ct[i] * tmax_ct[i] / (m_ct[i] - 1), lambda[i]))))
    forward_cthsmm(dm, omega_abs, P, c(timediff_ct[-1], 1), tmax_ct, delta = c(0.6, 0.4), exact = exact, report = FALSE)
  }
  p <- log(c(0.5, 0.3))
  G <- RTMB::MakeTape(g, p)
  expect_close(G(p), g(p))
  numeric_grad <- sapply(seq_along(p), function(j) {
    e <- replace(0 * p, j, 1e-5)
    (g(p + e) - g(p - e)) / 2e-5
  })
  expect_close(G$jacobian(p), numeric_grad, tolerance = 1e-5)
})

test_that("forward_cthsmm: logspace, timediff of length nObs and delta as \"stationary\"", {
  ref <- forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE)
  expect_equal(forward_cthsmm(dm_ct, omega_ct, log(P_ct), timediff_ct[-1], tmax_ct, logspace = TRUE, report = FALSE), ref)
  expect_equal(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct, tmax_ct, report = FALSE), ref)
  expect_equal(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, delta = "stationary", report = FALSE), ref)
  # tiny densities: logspace avoids the underflow of the product
  lp <- log(P_ct) - 800
  expect_equal(forward_cthsmm(dm_ct, omega_ct, lp, timediff_ct[-1], tmax_ct, logspace = TRUE, report = FALSE),
               ref - 800 * n_ct)
  # absorbing states on the log scale, with an exact absorption
  exact <- c(rep(FALSE, n_ct - 1), TRUE)
  expect_equal(forward_cthsmm(dm_ct, omega_abs, log(P_abs), timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4),
                              exact = exact, logspace = TRUE, report = FALSE),
               forward_cthsmm(dm_ct, omega_abs, P_abs, timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4),
                              exact = exact, report = FALSE))
})

test_that("forward_cthsmm: delta can be estimated", {
  Q <- ref_Q(omega_ct, dm_ct, tmax_ct)
  F <- RTMB::MakeTape(function(d) forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, delta = d, report = FALSE),
                      c(0.3, 0.7))
  expect_close(F(c(0.3, 0.7)), ref_forward_ct(fresh_ct(c(0.3, 0.7), m_ct), Q, P_ct[, state_ct], timediff_ct))
})

test_that("forward_cthsmm: checks", {
  f <- function(dm = dm_ct, omega = omega_ct, allprobs = P_ct, timediff = timediff_ct[-1], tmax = tmax_ct, ...) {
    forward_cthsmm(dm, omega, allprobs, timediff, tmax, report = FALSE, ...)
  }
  expect_error(f(omega = matrix(0.5, 2, 2)), "zeros on the diagonal")
  expect_error(f(omega = omega_abs), "dimension")
  expect_error(f(allprobs = P_ct[, 1, drop = FALSE]), "one column for each")
  expect_error(f(allprobs = P_ct[1, ]), "matrix")
  expect_error(f(timediff = timediff_ct[-(1:2)]), "length nObs - 1")
  expect_error(f(timediff = replace(timediff_ct[-1], 5, NA)), "not NA")
  expect_error(f(timediff = replace(timediff_ct[-1], 5, -1)), "non-negative")
  expect_error(f(tmax = c(1, 2, 3)), "tmax")
  expect_error(f(delta = c(0.2, 0.3, 0.5)), "delta")
  expect_error(f(delta = "fresh"), "stationary")
  expect_error(f(allprobs = replace(P_ct, 3, NA)), "NA values")
  expect_error(f(allprobs = replace(P_ct, 3, -1)), "negative")
  expect_error(f(exact = c(rep(FALSE, n_ct - 1), TRUE)), "needs absorbing states")
  expect_error(f(exact = TRUE), "length nObs")
  # NA at the first observation of a track is fine
  expect_silent(f(timediff = c(NA, timediff_ct[-1])))
  # exact at the first observation of a track is not used (no time since the last observation)
  expect_equal(f(omega = omega_abs, allprobs = P_abs, delta = c(0.6, 0.4), exact = c(TRUE, rep(FALSE, n_ct - 1))),
               f(omega = omega_abs, allprobs = P_abs, delta = c(0.6, 0.4)))
})

test_that("one phase: an exponential dwell time, and with one phase in every state a continuous-time HMM", {
  rate <- c(0.8, 0.3, 1.5)
  omega3 <- tpm_switch(c(0.3, -0.2, 0.1))
  P3 <- cbind(P_ct, runif(n_ct))
  tmax <- c(2, 5, 1)
  dm <- lapply(1:3, function(i) pexp(tmax[i], rate[i]))
  ph <- coxian_ph(dm[[2]], tmax[2])
  expect_close(-as.matrix(ph$B), rate[2])
  expect_close(ph$exit, rate[2])
  # continuous-time HMM with q_ij = rate_i omega_ij
  Q <- rate * omega3
  diag(Q) <- -rate
  Gamma <- tpm_ct(Q, timediff_ct[-1])
  expect_close(forward_cthsmm(dm, omega3, P3, timediff_ct[-1], tmax, report = FALSE),
               forward(stationary_ct(Q), array(c(diag(3), Gamma), c(3, 3, n_ct)), P3, report = FALSE))
  # one phase in one state, several in the other
  dm2 <- list(pexp(2, 0.8), dm_ct[[2]])
  Q <- ref_Q(omega_ct, dm2, c(2, tmax_ct[2]))
  expect_close(forward_cthsmm(dm2, omega_ct, P_ct, timediff_ct[-1], c(2, tmax_ct[2]), report = FALSE),
               ref_forward_ct(ref_stationary_ct(Q), Q, P_ct[, rep(1:2, c(1, m_ct[2]))], timediff_ct))
  # mean dwell time 1 / rate
  nll <- function(par) -forward_cthsmm(dm, omega3 + 0 * par$x, P3, timediff_ct[-1], tmax)
  expect_close(summary(lama(RTMB::MakeADFun(nll, list(x = 0), silent = TRUE)))$dwell, 1 / rate)
})

test_that("forward_cthsmm: warning if dm holds all the remaining probability", {
  dm <- lapply(dm_ct, function(d) d / sum(d))
  expect_warning(forward_cthsmm(dm, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE), "sums to 1 for state 1, 2")
  expect_silent(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE))
})

test_that("grids that are not equidistant, given by their points", {
  # the points of the equidistant grid give the same result as tmax
  points <- lapply(1:2, function(i) 1:m_ct[i] * tmax_ct[i] / (m_ct[i] - 1))
  expect_equal(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], points, report = FALSE),
               forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE))
  # short intervals first, longer ones later
  points <- lapply(1:2, function(i) cumsum(seq(0.2, 1, length.out = m_ct[i])))
  dm <- lapply(1:2, function(i) diff(c(0, pweibull(points[[i]], shape_ct[i], scale_ct[i]))))
  ph <- coxian_ph(dm[[1]], points[[1]])
  ref <- ref_coxian(dm[[1]], points[[1]])
  expect_close(as.matrix(ph$B), ref$B)
  expect_close(ph$exit, ref$h)
  # expected time in each interval is exact, now with different lengths
  lambda <- -diag(as.matrix(ph$B))
  k <- 1:(m_ct[1] - 1)
  expect_close(1 / lambda[k], ((1 - exp(-ph$exit * diff(c(0, points[[1]])))) / ph$exit)[k])
  Q <- ref_Q(omega_ct, dm, points)
  expect_close(forward_cthsmm(dm, omega_ct, P_ct, timediff_ct[-1], points, report = FALSE),
               ref_forward_ct(ref_stationary_ct(Q), Q, P_ct[, state_ct], timediff_ct))
  # summary and state probabilities with such a grid
  nll <- function(par) -forward_cthsmm(dm, omega_ct + 0 * par$x, P_ct, timediff_ct[-1], points)
  mod <- lama(RTMB::MakeADFun(nll, list(x = 0), silent = TRUE))
  expect_close(summary(mod)$dwell, sapply(1:2, function(i) sum(solve(-ref_coxian(dm[[i]], points[[i]], iters = 5)$B)[1, ])))
  expect_close(stateprobs(mod), ref_stateprobs_ct(ref_stationary_ct(Q), Q, P_ct[, state_ct], timediff_ct, state_ct))
  # checks
  expect_error(forward_cthsmm(dm, omega_ct, P_ct, timediff_ct[-1], list(points[[1]], points[[2]][-1]), report = FALSE),
               "one increasing, positive point")
  expect_error(forward_cthsmm(dm, omega_ct, P_ct, timediff_ct[-1], list(rev(points[[1]]), points[[2]]), report = FALSE),
               "one increasing, positive point")
})

# ---- model objects ----

test_that("forward_cthsmm: model object, reported quantities and number of observations", {
  mod <- ct_model()
  expect_output(print(mod), "Latent semi-Markov model with 2 states (continuous time, homogeneous)", fixed = TRUE)
  expect_equal(mod$nobs, n_ct)
  expect_equal(dim(mod$delta), c(1, sum(m_ct)))
  expect_equal(mod$Ni, m_ct)
  expect_close(mod$dm[[1]], dm_ct[[1]])
  expect_equal(mod$omega, omega_ct)
  expect_equal(mod$tmax, tmax_ct)
  expect_equal(mod$timediff, timediff_ct[-1])
  expect_equal(mod$allprobs, P_ct)
  expect_close(logLik(mod), forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct[-1], tmax_ct, report = FALSE))

  # missing observations, absorbing states, tracks
  expect_equal(ct_model(allprobs = replace(P_ct, cbind(5, 1:2), 1))$nobs, n_ct - 1)
  mod <- ct_model(allprobs = P_abs, omega = omega_abs, delta = c(0.6, 0.4), exact = c(rep(FALSE, n_ct - 1), TRUE))
  expect_output(print(mod), "3 states (1 absorbing) (continuous time", fixed = TRUE)
  expect_equal(mod$exact, c(rep(FALSE, n_ct - 1), TRUE))
  expect_equal(ct_model(trackID = rep(1:2, c(12, 18)))$trackID, rep(1:2, c(12, 18)))
})

test_that("summary() of continuous-time HSMMs: omega, stationary distribution and mean dwell times", {
  omega3 <- tpm_switch(c(0.3, -0.2, 0.1))
  m3 <- c(6, 8, 15)
  tmax3 <- c(tmax_ct, 2)
  dm3 <- c(dm_ct, list(ref_grid_dm(function(x) pgamma(x, 3, 3), 15, 2)))
  P3 <- cbind(P_ct, runif(n_ct))
  nll <- function(par) -forward_cthsmm(dm3, omega3 + 0 * par$x, P3, timediff_ct[-1], tmax3)
  s <- summary(lama(RTMB::MakeADFun(nll, list(x = 0), silent = TRUE)))
  expect_close(s$omega, omega3)
  expect_equal(dimnames(s$omega), list(c("S1", "S2", "S3"), c("S1", "S2", "S3")))
  # mean dwell times alpha (-B)^-1 1 of the phase types
  dwell <- sapply(1:3, function(i) sum(solve(-ref_coxian(dm3[[i]], tmax3[i], iters = 5)$B)[1, ]))
  expect_close(s$dwell, dwell)
  # stationary distribution of the chain, summed over the phases
  Q <- ref_Q(omega3, dm3, tmax3)
  expect_close(s$stationary, rowsum(ref_stationary_ct(Q), rep(1:3, m3)))
  expect_output(print(s), "Mean dwell times")
  # two alternating states: long-run shares are proportional to the mean dwell times
  nll <- function(par) -forward_cthsmm(dm_ct, omega_ct + 0 * par$x, P_ct, timediff_ct[-1], tmax_ct)
  s <- summary(lama(RTMB::MakeADFun(nll, list(x = 0), silent = TRUE)))
  expect_close(s$stationary, s$dwell / sum(s$dwell))
  # absorbing states: no stationary distribution, mean dwell times of the transient states
  s <- summary(ct_model(allprobs = P_abs, omega = omega_abs, delta = c(0.6, 0.4)))
  expect_null(s$stationary)
  expect_equal(names(s$dwell), c("S1", "S2"))
  expect_equal(dim(s$omega), c(2, 3))
  expect_output(print(s), "Mean dwell times")
})

test_that("forward_cthsmm: scores, vcov and TIC", {
  ID <- rep(1:2, c(12, 18))
  mod <- ct_model(trackID = ID)
  U <- scores(mod)
  expect_equal(nrow(U), n_ct)
  expect_close(colSums(U), -mod$obj$gr(coef(mod)), tolerance = 1e-8)
  # scores of single observations: derivatives of log p(x_t | x_1, ..., x_t-1), by central differences
  contrib <- function(log_shape) {
    dm <- lapply(1:2, function(i) ref_grid_dm(function(x) pweibull(x, exp(log_shape[i]), scale_ct[i]), m_ct[i], tmax_ct[i]))
    Q <- ref_Q(omega_ct, dm, tmax_ct)
    llk <- sapply(1:n_ct, function(t) ref_forward_ct(ref_stationary_ct(Q), Q, P_ct[1:t, state_ct, drop = FALSE], timediff_ct, ID[1:t]))
    diff(c(0, llk))
  }
  p <- log(shape_ct)
  for(j in 1:2) {
    e <- replace(0 * p, j, 1e-4)
    expect_close(U[, j], (contrib(p + e) - contrib(p - e)) / 2e-4, tolerance = 1e-4)
  }
  expect_true(all(is.finite(vcov(mod, type = "sandwich"))))
  expect_true(all(is.finite(suppressWarnings(vcov(mod, type = "cluster")))))
  expect_true(is.finite(TIC(mod)))
})

test_that("stateprobs() for continuous-time HSMMs equals the reference with dense matrices", {
  ID <- rep(1:2, c(12, 18))
  Q <- ref_Q(omega_ct, dm_ct, tmax_ct)
  mod <- ct_model(trackID = ID)
  for(forecast in c(FALSE, TRUE)) {
    probs <- stateprobs(mod, forecast = forecast)
    expect_equal(colnames(probs), c("S1", "S2"))
    expect_close(probs, ref_stateprobs_ct(ref_stationary_ct(Q), Q, P_ct[, state_ct], timediff_ct, state_ct, ID, forecast = forecast))
  }
  # exact absorption in the middle of the track, absorbing state observed again afterwards
  P <- P_abs
  P[20:n_ct, ] <- matrix(c(0, 0, 1), n_ct - 19, 3, byrow = TRUE)
  exact <- seq_len(n_ct) == 20
  Q <- ref_Q(omega_abs, dm_ct, tmax_ct)
  mod <- ct_model(allprobs = P, omega = omega_abs, delta = c(0.6, 0.4), exact = exact)
  for(forecast in c(FALSE, TRUE)) {
    probs <- stateprobs(mod, forecast = forecast)
    expect_close(probs, ref_stateprobs_ct(fresh_ct(c(0.6, 0.4), m_ct, 1), Q, P[, c(state_ct, 3)], timediff_ct,
                                          c(state_ct, 3), exact = exact, forecast = forecast))
  }
  expect_close(stateprobs(mod)[20:n_ct, 3], rep(1, n_ct - 19))
  # two absorbing states, both possible at the exact absorption (cause unknown): split by their rates
  omega2 <- rbind(c(0, 0.6, 0.1, 0.3), c(0.5, 0, 0.4, 0.1))
  P2 <- cbind(P_ct, 0, 0)
  P2[n_ct, ] <- c(0, 0, 1, 1)
  exact <- seq_len(n_ct) == n_ct
  Q <- ref_Q(omega2, dm_ct, tmax_ct)
  probs <- stateprobs(ct_model(allprobs = P2, omega = omega2, delta = c(0.6, 0.4), exact = exact))
  expect_close(probs, ref_stateprobs_ct(fresh_ct(c(0.6, 0.4), m_ct, 2), Q, P2[, c(state_ct, 3, 4)], timediff_ct,
                                        c(state_ct, 3, 4), exact = exact))
  # one delta per track
  delta <- rbind(c(0.9, 0.1), c(0.1, 0.9))
  Q <- ref_Q(omega_ct, dm_ct, tmax_ct)
  probs <- stateprobs(ct_model(trackID = ID, delta = delta))
  expect_close(probs, ref_stateprobs_ct(rbind(fresh_ct(delta[1, ], m_ct), fresh_ct(delta[2, ], m_ct)), Q, P_ct[, state_ct],
                                        timediff_ct, state_ct, ID))
})

test_that("forward_cthsmm: functions that do not support continuous-time HSMMs yet stop clearly", {
  mod <- ct_model()
  expect_error(viterbi(mod), "not available yet for continuous-time HSMMs")
  expect_error(simulate(mod), "not available for continuous-time HSMMs")
  # record mode of pseudo_res(mod): allprobs is stored (not on the log scale) instead of computing the likelihood
  env <- LaMa:::.lama_env
  env$record <- list()
  on.exit(env$record <- NULL)
  expect_equal(forward_cthsmm(dm_ct, omega_ct, log(P_ct), timediff_ct[-1], tmax_ct, logspace = TRUE), 0)
  expect_equal(env$record[[1]], P_ct)
})

test_that("forward_cthsmm: statedens() streams, pseudo-residuals and plots", {
  set.seed(1)
  x <- rnorm(n_ct)
  nll <- function(par) {
    allprobs <- statedens(x, dnorm, par$mu, 1)
    -forward_cthsmm(dm_ct, omega_ct, allprobs, timediff_ct[-1], tmax_ct)
  }
  mod <- lama(RTMB::MakeADFun(nll, list(mu = c(0, 1)), silent = TRUE))
  expect_named(mod$streams, "x")
  expect_null(LaMa:::.lama_env$streams)
  # pseudo-residuals from the model object alone, and the plot of the state-dependent densities
  expect_equal(pseudo_res(mod), pseudo_res(x, "norm", list(mean = c(0, 1), sd = 1), mod = mod))
  pdf(NULL)
  cv <- plot(mod, type = "statedens")
  dev.off()
  expect_equal(sum(cv$weights), 1)
  expect_error(simulate(mod, random = TRUE), "not available for continuous-time HSMMs")
})

# ---- bugs of the first version ----

test_that("forward_cthsmm: tracks of length one and a single observation", {
  Q <- ref_Q(omega_ct, dm_ct, tmax_ct)
  P <- P_ct[, state_ct]
  ID <- rep(1:2, c(1, 29))
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct, tmax_ct, trackID = ID, report = FALSE),
               ref_forward_ct(ref_stationary_ct(Q), Q, P, timediff_ct, ID))
  expect_close(forward_cthsmm(dm_ct, omega_ct, P_ct[1, , drop = FALSE], numeric(0), tmax_ct, report = FALSE),
               log(sum(ref_stationary_ct(Q) * P[1, ])))
})

test_that("forward_cthsmm: observations of a track must be consecutive", {
  expect_error(forward_cthsmm(dm_ct, omega_ct, P_ct, timediff_ct, tmax_ct, trackID = rep(c(1, 2, 1), each = 10),
                              report = FALSE), "consecutive")
})

test_that("forward_cthsmm: the chain stays in the absorbing state after an exact absorption", {
  Q <- ref_Q(omega_abs, dm_ct, tmax_ct)
  P <- rbind(P_abs, c(0, 0, 1))[, c(state_ct, 3)] # absorbing state observed once more
  delta <- fresh_ct(c(0.6, 0.4), m_ct, nAbs = 1)
  exact <- c(rep(FALSE, n_ct - 1), TRUE, FALSE)
  timediff <- c(timediff_ct, 1)
  ref <- ref_forward_ct(delta, Q, P, timediff, exact = exact)
  expect_close(ref, ref_forward_ct(delta, Q, P[-(n_ct + 1), ], timediff_ct, exact = exact[-(n_ct + 1)])) # adds log(1)
  expect_close(forward_cthsmm(dm_ct, omega_abs, rbind(P_abs, c(0, 0, 1)), timediff[-1], tmax_ct, delta = c(0.6, 0.4),
                              exact = exact, report = FALSE), ref)
})

test_that("forward_cthsmm: exact needs the absorbing state to be observed", {
  P <- P_abs
  P[n_ct, ] <- c(0.5, 0.5, 0)
  expect_error(forward_cthsmm(dm_ct, omega_abs, P, timediff_ct[-1], tmax_ct, delta = c(0.6, 0.4),
                              exact = c(rep(FALSE, n_ct - 1), TRUE), report = FALSE), "absorbing")
})
