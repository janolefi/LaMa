# Functions for HMMs ------------------------------------------------------

#' Build the transition probability matrix from unconstrained parameter vector
#'
#' @description
#' Markov chains are parametrised in terms of a transition probability matrix \eqn{\Gamma}, for which each row contains a conditional probability distribution of the next state given the current state.
#' Hence, each row has entries between 0 and 1 that need to sum to one. 
#' 
#' For numerical optimisation, we parameterise in terms of unconstrained parameters, thus this function computes said matrix from an unconstrained parameter vector via the inverse multinomial logistic link (also known as softmax) applied to each row.
#'
#' @family transition probability matrix functions
#'
#' @param beta 
#' parameters; either
#'   \itemize{
#'      \item a vector of length \code{nStates * (nStates-1)}, or
#'      \item a matrix of dimension \code{c(nStates * (nStates-1), p+1)} if design matrix \code{Z} is also provided.
#'   }
#'
#' @param Z
#' optional covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p+1)}.
#' If provided, \code{beta} needs to be a matrix of dimension \code{c(nStates * (nStates-1), p+1)}.
#' 
#' @param Eta 
#' optional pre-calculated matrix of linear predictors of dimension \code{c(nObs, nStates * (nStates-1))}.
#' If provided, \code{Z} and \code{beta} will be ignored.
#'
#' @param byrow 
#' logical indicating if each transition probability matrix should be filled by row.
#' Defaults to \code{FALSE}, but should be set to \code{TRUE} if one wants to work with a matrix of beta parameters returned by popular HMM packages like \code{moveHMM}, \code{momentuHMM}, or \code{hmmTMB}.
#'
#' @param ref 
#' optional integer vector of length \code{nStates} giving, for each row, the column index of the reference state 
#' (its predictor is fixed to 0). Defaults to the diagonal (\code{ref = 1:nStates}).
#'
#' @param ad 
#' logical; whether to use automatic differentiation. Determined automatically — for debugging only.
#' 
#' @param report 
#' logical; if \code{TRUE} (default), the coefficient matrix \code{beta} is reported from the fitted model, if \code{Z} is provided. Requires \code{ad = TRUE}.
#' 
#' @param param 
#' deprecated, please use argument \code{beta} instead.
#' 
#' @return Transition probability matrix of dimension \code{c(nStates, nStates)} or array of such matrices of dimension \code{c(nStates, nStates, nObs)} if \code{Z} or \code{Eta} is provided.
#' @export
#' @import RTMB
#'
#' @examples
#' ## homogeneous Markov chain
#' # 2 states: 2 = 2*(2-1) free off-diagonal elements
#' par <- rep(-2, 2)
#' Gamma <- tpm(par)
#' # 3 states: 6 = 3*(3-1) free off-diagonal elements
#' par <- rep(-3, 6)
#' Gamma <- tpm(par)
#' # 4 states: 12 = 4*(4-1) free off-diagonal elements
#' par <- rep(-4, 12)
#' Gamma <- tpm(par)
#' 
#' ## inhomogeneous Markov chain
#' # t.p.m. depends on covariates
#' z1 <- runif(100); z2 <- runif(100) # 2 covariates
#' Z <- cbind(1, z1, z2) # design matrix
#' beta0 <- c(-2, -2); beta1 = c(1, -2); beta2 = c(2, -1) # coefficients for intercept and covariates
#' beta <- cbind(beta0, beta1, beta2) # coefficient matrix; with intercepts!
#' Gamma <- tpm(beta, Z) # array with 100 slices
tpm <- function(
    beta, 
    Z = NULL, 
    Eta = NULL,
    byrow = FALSE, 
    ref = NULL,
    ad = NULL,
    report = TRUE,
    param = NULL
) {
  
  if(!is.null(param)) {
    beta <- param
    message("Argument 'param' is deprecated. Please use 'beta' instead.")
  }
  
  # one matrix per row if matrix of linear predictors or design matrix is provided
  if(!is.null(Eta) && length(dim(Eta)) == 2) {
    return(
      tpm_inhom(Eta = Eta, byrow = byrow, ref = ref, ad = ad, report = report)
    )
  }
  if(!is.null(Z)) {
    if(!is.matrix(beta)) {
      stop("If a design matrix is provided, beta must be a matrix of coefficients.")
    }
    return(
      tpm_inhom(Z = Z, beta = beta, byrow = byrow, ref = ref, ad = ad, report = report)
    )
  }
  
  # "[<-" <- ADoverload("[<-") # overloading assignment operators, currently necessary
  # "c" <- ADoverload("c")
  # "diag<-" <- ADoverload("diag<-")
  
  K <- length(beta)
  # for N > 1: N*(N-1) is bijective with solution
  N <- 0.5 + sqrt(0.25 + K)
  int_N <- abs(N - round(N)) < .Machine$double.eps^0.5
  if (!int_N) {
    stop("The length of beta is not compatible with a transition probability matrix (nStates * (nStates-1) for integer nStates).")
  }
  N <- as.integer(round(N))
  
  if(is.null(ref)){
    ref <- 1:N
  } else{
    if(length(ref) != N){
      stop("The reference state vector 'ref' needs to have length equal to the number of states.")
    }
  }
  
  expParam <- exp(beta)
  
  Gamma <- AD(matrix(1, N, N))
  ind <- 1
  for(i in 1:N) {
    for(j in 1:N) {
      if(!byrow){
        if(i != ref[j]){       # column-wise filling
          Gamma[j, i] <- expParam[ind]
          ind <- ind + 1
        }
      } else {
        if(j != ref[i]){       # row-wise filling
          Gamma[i, j] <- expParam[ind]
          ind <- ind + 1
        }
      }
    }
  }
  
  # Normalize rows
  Gamma <- Gamma / rowSums(Gamma)
  
  # naming
  statenames <- paste0("S", 1:N)
  rownames(Gamma) <- statenames
  colnames(Gamma) <- statenames
  
  Gamma
}


#' Build all transition probability matrices of an inhomogeneous HMM
#' 
#' In an HMM, we often model the influence of covariates on the state process by linking them to the transition probability matrix. 
#' Most commonly, this is done by specifying a linear predictor
#' \deqn{ \eta_{ij}^{(t)} = \beta^{(ij)}_0 + \beta^{(ij)}_1 z_{t1} + \dots + \beta^{(ij)}_p z_{tp} }
#' for each off-diagonal element (\eqn{i \neq j}) of the transition probability matrix and then applying the inverse multinomial logistic link (also known as softmax) to each row.
#' This function efficiently calculates all transition probability matrices for a given design matrix \code{Z} and parameter matrix \code{beta}.
#' 
#' \strong{Deprecated:} please use \code{\link{tpm}(beta, Z)} for all model types instead.
#' 
#' @family transition probability matrix functions
#'
#' @param Z 
#' Covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p+1)}.
#' If \code{Z} has only \code{p} columns, an intercept column is added automatically.
#'
#' @param beta 
#' Matrix of coefficients for the off-diagonal elements of the transition probability matrix 
#' of dimension \code{c(nStates * (nStates-1), p+1)}. The first column contains the intercepts.
#' 
#' @param Eta 
#' optional pre-calculated matrix of linear predictors of dimension \code{c(nObs, nStates * (nStates-1))}.
#' If provided, no \code{Z} and \code{beta} are necessary and will be ignored.
#' 
#' @param byrow 
#' logical indicating if each transition probability matrix should be filled by row.
#' Defaults to \code{FALSE}, but should be set to \code{TRUE} if one wants to work with a matrix of beta parameters returned by popular HMM packages like \code{moveHMM}, \code{momentuHMM}, or \code{hmmTMB}.
#' 
#' @param ref 
#' optional integer vector of length \code{nStates} giving, for each row, the column index of the reference state 
#' (its predictor is fixed to 0). Defaults to the diagonal (\code{ref = 1:nStates}).
#' 
#' @param ad 
#' logical; whether to use automatic differentiation. Determined automatically — for debugging only.
#' 
#' @param report 
#' logical; if \code{TRUE} (default), the coefficient matrix \code{beta} is reported from the fitted model, if \code{Z} is provided. Requires \code{ad = TRUE}.
#' 
#'
#' @return array of transition probability matrices of dimension \code{c(nStates, nStates, nObs)}
#' @export
#' @import RTMB
#' @importFrom stats na.omit
#'
#' @examples
#' ## inhomogeneous Markov chain
#' # t.p.m. depends on covariates
#' z1 <- runif(100); z2 <- runif(100) # 2 covariates
#' Z <- cbind(1, z1, z2) # design matrix
#' beta0 <- c(-2, -2); beta1 = c(1, -2); beta2 = c(2, -1) # coefficients for intercept and covariates
#' beta <- cbind(beta0, beta1, beta2) # coefficient matrix; with intercepts!
#' #' Gamma <- tpm(beta, Z) # array with 100 slices
tpm_g = function(Z, beta, 
                 Eta = NULL, 
                 byrow = FALSE, 
                 ref = NULL, 
                 ad = NULL, 
                 report = TRUE){
  
  deprecated(
    "tpm_g() is deprecated, please use tpm(beta, Z) for all model types instead."
  )
  
  tpm(beta, Z = Z, Eta = Eta, byrow = byrow, ref = ref, ad = ad, report = report)
}

# transition probability matrices for each row of Z or Eta, used by tpm()
tpm_inhom <- function(Z, beta, 
                      Eta = NULL, 
                      byrow = FALSE, 
                      ref = NULL, 
                      ad = NULL, 
                      report = TRUE){
  
  if(is.null(Eta)) {
    K <- nrow(beta)
    p <- ncol(beta) - 1
  } else {
    K <- ncol(Eta)
  }

  N <- 0.5 + sqrt(0.25 + K)
  int_N <- abs(N - round(N)) < .Machine$double.eps^0.5
  if (!int_N) {
    stop("The number of rows of beta is not compatible with a transition probability matrix (N*(N-1) for integer N).")
  }
  N <- as.integer(round(N))
  
  if(is.null(ref)){
    ref <- 1:N
  } else{
    if(length(ref) != N){
      stop("The reference state vector 'ref' needs to have length equal to the number of states.")
    }
  }
  
  if(is.null(Eta)) {
    tpm_formula <- attr(Z, "formula") # set by modmat(), lost by cbind() below
    if(report && !is.null(tpm_formula)) REPORT(tpm_formula)
    Z = as.matrix(Z)
    if(ncol(Z) == p){
      Z = cbind(1, Z) # adding intercept column
    } else if(ncol(Z) != p + 1){
      stop("The dimensions of Z and beta do not match.")
    }
    
    # report quantities for easy use later
    if(report) {
      #if(is.null(colnames(beta))){
      # Setting colnames for beta: Inherit colnames from Z
      colnames(beta) <- colnames(Z)
      #}
      if(is.null(rownames(beta))){
        # Setting rownames: depends on byrow
        names <- outer(paste0("S", 1:N, ">"), paste0("S", 1:N), FUN = paste0) # matrix
        diag(names) <- NA
        rownames(beta) <- na.omit(if (byrow) c(t(names)) else c(names))
      }
      REPORT(beta)
    }
  }

  # if ad is not explicitly provided, check if delta is an advector
  if(is.null(ad)){
    # if(is.null(Eta)) {
    #   # check if delta has any of the allowed classes
    #   if(!any(class(beta) %in% c("advector", "numeric", "matrix", "array"))){
    #     stop("beta needs to be either a matrix or advector.")
    #   }
    # } else{
    #   if(!inherits(Eta, c("advector", "numeric", "matrix", "array"))) {
    #     stop("Eta needs to be either a matrix or advector.")
    #   }
    # }
    
    # determine whether to use AD
    ad <- ad_context()
  }
  
  if(!ad) {
    
    if(is.null(Eta)) {
      Eta <- Z %*% t(beta) # linear predictor matrix
    }
    
    Eta <- as.matrix(Eta)
    Gamma <- tpm_g3_cpp(Eta, N, ref, byrow) # C++ version
    
  } else if(ad) {
    # "[<-" <- ADoverload("[<-") # overloading assignment operators, currently necessary
    # "c" <- ADoverload("c")
    # "diag<-" <- ADoverload("diag<-")
    
    # if(report) {
    #   RTMB::REPORT(beta) # reporting coefficient matrix
    # }
    
    if(is.null(Eta)) {
      check_matmul_tape(Z, beta)
      Eta <- Z %*% t(beta)
    }
    
    expEta <- exp(Eta)
    
    Gamma <- AD(array(1, dim = c(N, N, nrow(expEta))))

    ## Loop over entries (stuff over time happens vectorised which speeds up the tape)
    col_ind <- 1
    for(i in seq_len(N)){       # loop over rows
      for(j in seq_len(N)){     # loop over columns
        if(!byrow){
          if(i != ref[j]){       # column-wise filling
            Gamma[j, i, ] <- expEta[, col_ind]
            col_ind <- col_ind + 1
          }
        } else {
          if(j != ref[i]){       # row-wise filling
            Gamma[i, j, ] <- expEta[, col_ind]
            col_ind <- col_ind + 1
          }
        }
      }
    }
    
    # Normalise rows to sum to 1
    for(i in seq_len(N)){
      # transposing is necessary because Gamma[i,,] / colSums(Gamma[i,,]) does not work as expected
      Gamma[i, , ] <- t(t(Gamma[i, , ]) / rowSums(t(Gamma[i, , ])))
    }
  }
  
  # naming
  statenames <- paste0("S", 1:N)
  rownames(Gamma) <- statenames
  colnames(Gamma) <- statenames
  
  Gamma
}

#' Build all transition probability matrices of an inhomogeneous HMM
#' 
#' In an HMM, we often model the influence of covariates on the state process by linking them to the transition probability matrix. 
#' Most commonly, this is done by specifying linear predictors
#' \deqn{ \eta_{ij}^{(t)} = \beta^{(ij)}_0 + \beta^{(ij)}_1 z_{t1} + \dots + \beta^{(ij)}_p z_{tp} }
#' for each off-diagonal element (\eqn{i \neq j}) of the transition probability matrix and then applying the inverse multinomial logistic link (also known as softmax) to each row.
#' This function efficiently calculates all transition probability matrices for a given design matrix \code{Z} and parameter matrix \code{beta}.
#' 
#' @family transition probability matrix functions
#'
#' @param Z covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p+1)}
#' 
#' If \code{Z} has only p columns, an intercept column of ones will be added automatically.
#' 
#' Can also be a list of \code{nStates * (nStates-1)} design matrices with different number of columns but the same number of rows. In that case, no intercept column will be added.
#' @param beta matrix of coefficients for the off-diagonal elements of the transition probability matrix
#' 
#' Needs to be of dimension \code{c(nStates * (nStates-1), p+1)}, where the first column contains the intercepts.
#' 
#' If \code{Z} is a list, \code{beta} can also be a list of length \code{nStates * (nStates-1)} with each entry being a vector or a (long) matrix of coefficients, each matching the dimension of the corresponding entry in \code{Z}.
#' @param byrow logical indicating if each transition probability matrix should be filled by row
#'  
#' Defaults to \code{FALSE}, but should be set to \code{TRUE} if one wants to work with a matrix of beta parameters returned by popular HMM packages like \code{moveHMM}, \code{momentuHMM}, or \code{hmmTMB}.
#' @param ad optional logical, indicating whether automatic differentiation with \code{RTMB} should be used. By default, the function determines this itself.
#' @param report logical, indicating whether the coefficient matrix \code{beta} should be reported from the fitted model. Defaults to \code{TRUE}, but only works if \code{ad = TRUE}.
#' @param ref optional vector of length \code{nStates} with the reference state indices for each column of the transition probability matrix. Each row in the transition matrix corresponds to a multinomial regression, hence one state needs to be the reference category. Defaults to off-diagonal elements (\code{ref = 1:nStates}).
#'
#' @return array of transition probability matrices of dimension \code{c(nStates, nStates, nObs)}
#' @export
#' @import RTMB
#' @importFrom stats na.omit
#'
#' @examples
#' Z = matrix(runif(200), ncol = 2)
#' beta = matrix(c(-1, 1, 2, -2, 1, -2), nrow = 2, byrow = TRUE)
#' Gamma = tpm_g(Z, beta)
tpm_g2 <- function(Z, 
                   beta, 
                   byrow = FALSE, 
                   ad = NULL, 
                   report = TRUE,
                   ref = NULL){
  deprecated("tpm_g2() is deprecated, please use tpm(beta, Z), or tpm(Eta = Eta) with a matrix of linear predictors for different design matrices, instead.")
  
  # two things can happen:
  # either Z and beta are lists when different regressions for each off diagonal element
  if(is.list(Z) & is.list(beta)){
    
    # check inputs
    if(length(Z) != length(beta)){
      stop("'Z 'and 'beta' need to have the same length if they are lists.")
    }
    if(!all(sapply(Z, is.matrix))){
      stop("'Z' and 'beta' need to be lists of matrices.")
    }
    # if(!any(sapply(beta, is.vector) | sapply(beta, is.matrix))){
    #   stop("Some entries in 'beta' are neither vectors nor matrices.")
    # }
    beta <- lapply(beta, as.matrix)
    if(any(sapply(Z, ncol) != sapply(beta, nrow))){
      stop("Some entries in 'Z' and 'beta' have a different number of columns.")
    }
    if(any(sapply(Z, nrow) != nrow(Z[[1]]))){
      stop("All matrices in 'Z' need to have the same number of rows.")
    }
    if(any(sapply(beta, ncol) != 1)){
      stop("Matrices in 'beta' can only have one column.")
    }
    
    K <- length(beta)
    nObs <- nrow(Z[[1]])
    Eta <- matrix(NaN, nrow = nObs, ncol = K)
    
    for(i in seq_along(Z)){
      Eta[, i] <- Z[[i]] %*% beta[[i]] # linear predictor matrix
    }
    
  } else if(is.matrix(beta)){
    
    if(is.list(Z)){
      stop("'Z' needs to be a vector or matrix if 'beta' is a matrix.")
    } else if(is.vector(Z)){
      Z <- as.matrix(Z)
    }
    
    K <- nrow(beta)
    p <- ncol(beta) - 1
    
    if(ncol(Z) == p){
      Z = cbind(1, Z) # adding intercept column
    } else if(ncol(Z) != p + 1){
      stop("The dimensions of 'Z' and 'beta' do not match.")
    }
    
    Eta <- Z %*% t(beta) # linear predictor matrix
    
    colnames(beta) <- colnames(Z) # nicer naming
  }
  
  # computing the number of associated states
  N <- as.integer(0.5 + sqrt(0.25 + K), 0)
  
  if(is.null(ref)){
    ref <- 1:N
  } else{
    if(length(ref) != N){
      stop("The reference state vector 'ref' needs to have length equal to the number of states.")
    }
  }
  
  # report quantities for easy use later
  if(report) {
    # Setting rownames: depends on byrow
    names <- outer(paste0("S", 1:N, ">"), paste0("S", 1:N), FUN = paste0) # matrix
    names[cbind(1:N, ref)] <- NA
    names <- na.omit(if (byrow) c(t(names)) else c(names))
    
    # naming beta based on names and colnames of Z
    if(is.list(beta)){
      names(beta) <- names
      for(i in 1:K) rownames(beta[[i]]) <- colnames(Z[[i]])
    } else {
      rownames(beta) <- names
      colnames(beta) <- colnames(Z)
    }
    
    REPORT(beta)
  }
  
  # if ad is not explicitly provided, check if delta is an advector
  if(is.null(ad)){
    
    # if(is.list(beta)){
    #   ad <- any(sapply(beta, inherits, what = "advector"))
    # } else{
    #   ad <- inherits(beta, "advector")
    # }
    
    ad <- ad_context()
  }
  
  if(!ad) {
    
    Gamma = tpm_g2_cpp(Eta, N, byrow, ref) # C++ version
    
  } else if(ad) {
    # "[<-" <- ADoverload("[<-") # overloading assignment operators, currently necessary
    # "c" <- ADoverload("c")
    # "diag<-" <- ADoverload("diag<-")
    
    expEta = exp(Eta)
    Gamma = array(1, dim = c(N, N, nrow(expEta)))
    
    ## Loop over entries (stuff over time happens vectorised which speeds up the tape)
    col_ind <- 1
    for(i in seq_len(N)){ # loop over rows
      for(j in seq_len(N)){ # loop over columns
        if(i != ref[j]){ # only if non-diagonal
          if(byrow){
            Gamma[i, j, ] <- expEta[, col_ind]
          } else{
            Gamma[j, i, ] <- expEta[, col_ind]
          }
          # increase col_ind by one
          col_ind = col_ind + 1
        }
      }
    }
    
    # Normalise rows to sum to 1
    for(i in seq_len(N)){
      # transposing is necessary because Gamma[i,,] / colSums(Gamma[i,,]) does not work as expected
      Gamma[i, , ] <- t(t(Gamma[i, , ]) / rowSums(t(Gamma[i, , ])))
    }
  }
  
  # naming
  statenames <- paste0("S", 1:N)
  rownames(Gamma) <- statenames
  colnames(Gamma) <- statenames
  
  Gamma
}


#' Compute the transition probability matrix of a thinned periodically inhomogeneous Markov chain
#'
#' If the transition probability matrix of an inhomogeneous Markov chain varies only periodically (with period length \eqn{L}), it converges to a so-called periodically stationary distribution. 
#' This happens, because the thinned Markov chain, which has a full cycle as each time step, has homogeneous transition probability matrix
#' \deqn{\Gamma_t = \Gamma^{(t)} \Gamma^{(t+1)} \dots \Gamma^{(t+L-1)}} for all \eqn{t = 1, \dots, L.}
#' This function calculates the matrix above efficiently as a preliminary step to calculating the periodically stationary distribution.
#' 
#' @param Gamma array of transition probability matrices of dimension \code{c(nStates, nStates, L)}.
#' @param t integer index of the time point in the cycle, for which to calculate the thinned transition probability matrix
#'
#' @return thinned transition probability matrix of dimension \code{c(nStates, nStates)}
#' @export
#'
#' @examples
#' # setting parameters for trigonometric link
#' beta = matrix(c(-1, -2, 2, -1, 2, -4), nrow = 2, byrow = TRUE)
#' # calculating periodically varying t.p.m. array (of length 24 here)
#' Gamma = tpm_p(beta = beta)
#' # calculating t.p.m. of thinned Markov chain
#' tpm_thinned(Gamma, 4)
tpm_thinned = function(Gamma, t){
  tpm_thinned_t_cpp(Gamma, t)
}


#' Build all transition probability matrices of a periodically inhomogeneous HMM
#'
#' @description
#' Given a periodically varying variable such as time of day or day of year and the associated cycle length, 
#' this function calculates the transition probability matrices by applying the inverse multinomial logistic link (also known as softmax) to linear predictors of the form
#' \deqn{ 
#'  \eta^{(t)}_{ij} = \beta_0^{(ij)} + \sum_{k=1}^K \bigl( \beta_{1k}^{(ij)} \sin(\frac{2 \pi k t}{L}) + \beta_{2k}^{(ij)} \cos(\frac{2 \pi k t}{L}) \bigr) }
#' for the off-diagonal elements (\eqn{i \neq j}) of the transition probability matrix.
#' This is relevant for modeling e.g. diurnal variation and the flexibility can be increased by adding smaller frequencies (i.e. increasing \eqn{K}).
#' 
#' @details
#' Note that using this function inside the negative log-likelihood function is convenient, but it performs the basis expansion into sine and cosine terms each time it is called. 
#' As these do not change during the optimisation, using \code{\link{tpm}} with a pre-calculated (by \code{\link{trigBasisExp}}) design matrix would be more efficient.
#'
#' @family transition probability matrix functions
#'
#' @param tod equidistant sequence of a cyclic variable
#' 
#' For time of day and e.g. half-hourly data, this could be 1, ..., L and L = 48, or 0.5, 1, 1.5, ..., 24 and L = 24.
#' @param L length of one full cycle, on the scale of tod
#' 
#' @param beta matrix of coefficients for the off-diagonal elements of the transition probability matrix
#' 
#' Needs to be of dimension \code{c(nStates *(nStates-1), 2*degree+1)}, where the first column contains the intercepts.
#' @param degree degree of the trigonometric link function
#' 
#' For each additional degree, one sine and one cosine frequency are added.
#' @param Z pre-calculated design matrix (excluding intercept column)
#' 
#' Defaults to \code{NULL} if trigonometric link should be calculated. 
#' From an efficiency perspective, \code{Z} should be pre-calculated within the likelihood function, as the basis expansion should not be redundantly calculated. This can be done by using \code{\link{trigBasisExp}}.
#' @param byrow logical indicating if each transition probability matrix should be filled by row
#'  
#' Defaults to \code{FALSE}, but should be set to \code{TRUE} if one wants to work with a matrix of \code{beta} parameters returned by popular HMM packages like \code{moveHMM}, \code{momentuHMM}, or \code{hmmTMB}.
#' @param ad optional logical, indicating whether automatic differentiation with RTMB should be used. By default, the function determines this itself.
#' @param report logical, indicating whether the coefficient matrix \code{beta} should be reported from the fitted model. Defaults to \code{TRUE}, but only works if \code{ad = TRUE}.
#'
#' @return array of transition probability matrices of dimension \code{c(nStates, nStates, length(tod))}
#' @export
#'
#' @examples
#' # hourly data 
#' tod = seq(1, 24, by = 1)
#' L = 24
#' beta = matrix(c(-1, 2, -1, -2, 1, -1), nrow = 2, byrow = TRUE)
#' Gamma = tpm_p(tod, L, beta, degree = 1)
#' 
#' # half-hourly data
#' ## integer tod sequence
#' tod = seq(1, 48, by = 1)
#' L = 48
#' beta = matrix(c(-1, 2, -1, -2, 1, -1), nrow = 2, byrow = TRUE)
#' Gamma1 = tpm_p(tod, L, beta, degree = 1)
#' 
#' ## equivalent specification
#' tod = seq(0.5, 24, by = 0.5)
#' L = 24
#' beta = matrix(c(-1, 2, -1, -2, 1, -1), nrow = 2, byrow = TRUE)
#' Gamma2 = tpm_p(tod, L, beta, degree = 1)
#' 
#' all(Gamma1 == Gamma2) # same result
tpm_p = function(tod = 1:24, L=24, beta, degree = 1, Z = NULL, byrow = FALSE, ad = NULL, report = TRUE){
  K = nrow(beta)
  p = ncol(beta) - 1 # number of covariates
  # for N > 1: K = N*(N-1) is bijective with solution
  N = as.integer(0.5 + sqrt(0.25+K), 0)
  
  # check wheter design matrix is provided
  # if not, build trigonometric design matrix
  if(is.null(Z)){
    Z = cbind(1, trigBasisExp(tod, L, degree))
  } else{
    if(ncol(Z) == p){ # intercept column is missing
      Z = cbind(1, Z) # adding intercept column
    } else if(ncol(Z) != p + 1){
      stop("The dimensions of Z and beta do not match.")
    }
  }
  
  # just an interface to tpm_inhom
  tpm_inhom(Z = Z, beta = beta, byrow = byrow, ad = ad, report = report)
}



# Functions for continuous-time models ------------------------------------


#' Calculate continuous time transition probabilities
#'
#' A continuous-time Markov chain is described by an infinitesimal generator matrix \eqn{Q}. 
#' When observing data at time points \eqn{t_1, \dots, t_n} the transition probabilities between \eqn{t_i} and \eqn{t_{i+1}} are calculated as
#' \deqn{\Gamma(\Delta t_i) = \exp(Q \Delta t_i),}
#' where \eqn{\exp()} is the matrix exponential. The mapping \eqn{\Gamma(\Delta t)} is also called the \strong{Markov semigroup}.
#' This function calculates all transition matrices based on a given generator and time differences.
#'
#' @details
#' \strong{Transition probabilities.} The entry \eqn{(i,j)} of \eqn{\Gamma(\Delta t) = \exp(Q \Delta t)} is the probability that the chain is in state \eqn{j} at time \eqn{t + \Delta t}, given that it is in state \eqn{i} at time \eqn{t}.
#' Its rows sum to one. For short intervals, \eqn{\Gamma(\Delta t)} is close to the identity matrix. For long intervals, each row is close to the stationary distribution (see \code{\link{stationary_ct}}).
#' This is what makes continuous-time models suitable for irregularly sampled data: each interval gets its own transition matrix.
#'
#' \strong{Time-varying generators.} If \code{Q} is an array of generator matrices, e.g. from \code{\link{generator}(beta, Z)}, the generator is assumed constant within each interval, and \code{Q[, , t]} is used for \code{timediff[t]}.
#' Hence, row \eqn{t} of \code{Z} should contain the covariates at the start of interval \eqn{t}, i.e. at observation \eqn{t}. Only the first \code{length(timediff)} slices of \code{Q} are used.
#'
#' \strong{Repeated time differences.} If \code{Q} is a single matrix, \eqn{\Gamma(\Delta t)} only depends on \eqn{\Delta t}.
#' Hence, the matrix exponential is computed only once for each unique value in \code{timediff} and then copied to all intervals with that time difference.
#' This happens automatically, so there is no need to do it manually. It saves a lot of time when there are only few unique time differences, e.g. when time is measured in days or observations are regular with occasional gaps.
#' Copying is free on the \code{RTMB} tape, and when all time differences are unique, nothing changes.
#'
#' \strong{MM(M)PPs.} If \code{rates} are provided, the function returns \eqn{\exp((Q - \Lambda) \Delta t)} with \eqn{\Lambda = \mathrm{diag}(\lambda_1, \dots, \lambda_N)}.
#' Its entry \eqn{(i,j)} is the probability of moving from state \eqn{i} to state \eqn{j} over the interval without any arrival in between, so its rows sum to less than one.
#' Multiplied with the state-dependent rates at the arrival times (in \code{allprobs}), these matrices give the MM(M)PP likelihood in the forward algorithm.
#'
#' \strong{Computation.} Without automatic differentiation, the matrix exponential is calculated in C++ with Armadillo, separately for each interval.
#' With automatic differentiation (\code{ad = TRUE}), \code{Matrix::expm} is called for each interval, i.e. a Padé approximation with scaling and squaring, all of which is recorded on the \code{RTMB} tape.
#'
#' For \strong{two states}, a closed form is used in the AD case instead. Let \eqn{A = Q - \Lambda} (or \eqn{A = Q} without rates) with real eigenvalues \eqn{\nu_1 > \nu_2}. Then
#' \deqn{\exp(A \Delta t) = e^{\nu_1 \Delta t} I + \frac{e^{\nu_1 \Delta t} - e^{\nu_2 \Delta t}}{\nu_1 - \nu_2} (A - \nu_1 I).}
#' Without rates, \eqn{\nu_1 = 0} and \eqn{\nu_2 = -(q_{12} + q_{21})}, so that, e.g., \eqn{\Gamma_{12}(\Delta t) = q_{12} (1 - e^{-(q_{12} + q_{21}) \Delta t}) / (q_{12} + q_{21})}.
#' This is exact, not an approximation. For two states, models are therefore expected to be much faster to fit (often by more than an order of magnitude for the gradient):
#' the closed form needs only a few elementwise operations on vectors of length \code{length(timediff)},
#' whereas \code{Matrix::expm} records a full Padé approximation (matrix products, a linear solve and repeated squaring) on the tape separately for each interval, all of which needs to be evaluated and differentiated in every optimisation step.
#'
#' @family transition probability matrix functions
#'
#' @param Q
#' infinitesimal generator matrix of the continuous-time Markov chain of dimension \code{c(nStates, nStates)},
#' or array of generator matrices of dimension \code{c(nStates, nStates, nObs-1)} (or larger) for time-varying generators, e.g. from \code{\link{generator}(beta, Z)}.
#'
#' @param timediff 
#' time differences between observations of length \code{nObs}-1 when based on \code{nObs} observations
#' 
#' @param rates 
#' optional vector of state-dependent rates for MM(M)PP fitting. 
#' For the MM(M)PP likelihood, the matrices needed in the forward algorithm are \eqn{\exp((Q - \Lambda) \Delta t)}, where \eqn{\Lambda} is a diagonal matrix with the state-dependent rates on the diagonal.
#' 
#' @param ad 
#' optional logical, indicating whether automatic differentiation with \code{RTMB} should be used. By default, the function determines this itself.
#' 
#' @param report 
#' logical, indicating whether \code{Q} should be reported from the fitted model. Defaults to \code{TRUE}, but only works if \code{ad = TRUE}.
#'
#' @return array of continuous-time transition matrices of dimension \code{c(nStates, nStates, nObs-1)}
#'
#' @examples
#' # building a Q matrix for a 3-state cont.-time Markov chain
#' Q = generator(rep(-2, 6))
#'
#' # draw random time differences
#' timediff = rexp(100, 10)
#'
#' # compute all transition matrices
#' Gamma = tpm_cont(Q, timediff)
#' 
#' @name tpm_ct

#' @rdname tpm_ct
#' @export
#' @import RTMB
tpm_ct <- function(Q, timediff, rates = NULL, ad = NULL, report = TRUE){
  
  # report quantities for easy use later
  if(report) {
    if(!ad_context()) {
      if(all(rowSums(Q) == 0)) {
        # only report if proper generator matrix. Q is probably Q - diag(rates)
        RTMB::REPORT(Q)
      }
    }
  }
  
  N <- dim(Q)[1]
  if(dim(Q)[2] != N) {
    stop("Q needs to be a square matrix.")
  }
  
  if(!is.null(rates)) {
    if(length(rates) != N) {
      stop("Length of rates needs to be equal to the number of states.")
    }
    
    # "diag<-" <- ADoverload("diag<-")
    if(is.matrix(Q)) {
      Q <- Q - diag(rates)
    } else if(is.array(Q) && length(dim(Q)) == 3){
      for(i in seq_len(N)) {
        Q[i,i, ] <- Q[i,i,] - rates[i]
      }
    }
  }
  
  # if ad is not explicitly provided, check if delta is an advector
  if(is.null(ad)){
    # determine whether to use AD
    ad <- ad_context()
  }

  # constant Q: matrix exponential only once per unique time difference (see details)
  ind <- NULL
  if(is.matrix(Q) && !inherits(timediff, "advector")) {
    utd <- unique(timediff)
    if(length(utd) < length(timediff)) {
      ind <- match(timediff, utd)
      timediff <- utd
    }
  }

  if(!ad) {

    if(is.matrix(Q)) {
      Qube <- semigroup_cpp(Q, timediff) # C++ version
    } else {
      Qube <- semigroup_g_cpp(Q, timediff) # C++ version
    }

  } else if(ad) { # ad version with RTMB
    "[<-" <- ADoverload("[<-") # currently necessary
    
    n <- length(timediff)
    Qube = array(0, dim = c(N, N, n))

    if(N == 2) { # closed form for 2 states, vectorised over intervals (see details)
      t <- if(is.matrix(Q)) 1 else 1:n # one Q for all intervals or one per interval
      if(is.matrix(Q)) dim(Q) <- c(2, 2, 1)
      q11 <- Q[1,1,t]; q12 <- Q[1,2,t]; q21 <- Q[2,1,t]; q22 <- Q[2,2,t]
      d <- sqrt(((q11 - q22) / 2)^2 + q12 * q21 + 1e-300) # half the eigenvalue gap, kept > 0
      l2 <- (q11 + q22) / 2 - d # smaller eigenvalue
      l1 <- (q11 * q22 - q12 * q21) / l2 # larger eigenvalue as det / l2 (no cancellation, exactly 0 without rates)
      e1 <- exp(l1 * timediff)
      h <- -e1 * expm1(-2 * d * timediff) / (2 * d) # (exp(l1 dt) - exp(l2 dt)) / (l1 - l2)
      # exp(Q dt) = exp(l1 dt) I + h (Q - l1 I)
      Qube[1,1,] <- e1 + h * (q11 - l1)
      Qube[1,2,] <- h * q12
      Qube[2,1,] <- h * q21
      Qube[2,2,] <- e1 + h * (q22 - l1)
    } else if(is.matrix(Q)) {
      for(t in 1:n){
        Qube[,,t] = as.matrix(Matrix::expm(Q * timediff[t])) # Matrix::expm for AD
      }
    } else{
      for(t in 1:n){
        Qube[,,t] = as.matrix(Matrix::expm(Q[,,t] * timediff[t])) # Matrix::expm for AD
      }
    }
  }

  # back to all intervals (free on the AD tape, only references are copied)
  if(!is.null(ind)) Qube <- Qube[, , ind, drop = FALSE]

  # naming
  N <- nrow(Q)
  statenames <- paste0("S", 1:N)
  rownames(Qube) <- statenames
  colnames(Qube) <- statenames
  
  attr(Qube, "time") <- "continuous"
  
  return(Qube)
}

#' @rdname tpm_ct
#' @export
#' @import RTMB
tpm_cont <- function(
    Q, 
    timediff,
    rates = NULL, 
    ad = NULL, 
    report = TRUE) {
  deprecated("tpm_cont() is deprecated, please use tpm_ct() instead.")
  tpm_ct(Q=Q, timediff=timediff, rates=rates, ad=ad, report=report)
} 

#' Build the generator matrix of a continuous-time Markov chain
#' 
#' This function builds the \strong{infinitesimal generator matrix} for a \strong{continuous-time Markov chain} from an unconstrained parameter vector.
#' 
#' @details
#' \strong{Generator matrices.} The off-diagonal entry \eqn{q_{ij} \geq 0} of a generator \eqn{Q} is the rate of switching from state \eqn{i} to state \eqn{j}, i.e. \eqn{\Pr(S_{t+h} = j \mid S_t = i) \approx q_{ij} h} for small \eqn{h}.
#' The diagonal entries are \eqn{q_{ii} = -\sum_{j \neq i} q_{ij}}, so that each row sums to zero.
#' Hence, the time spent in state \eqn{i} is exponentially distributed with rate \eqn{-q_{ii}}, and when leaving state \eqn{i}, the chain moves to state \eqn{j} with probability \eqn{q_{ij} / (-q_{ii})}.
#' Transition probabilities over intervals of length \eqn{\Delta t} are \eqn{\exp(Q \Delta t)}, calculated by \code{\link{tpm_ct}}.
#'
#' \strong{Parameterisation.} The off-diagonal entries are calculated as \eqn{q_{ij} = \exp(\beta_k)} to ensure positivity, and the diagonal entries are then set to the negative row sums.
#' By default (\code{byrow = FALSE}), the off-diagonal entries are filled column-wise, i.e. for 3 states \eqn{\beta} corresponds to \eqn{(q_{21}, q_{31}, q_{12}, q_{32}, q_{13}, q_{23})}.
#' With \code{byrow = TRUE}, they are filled row-wise, i.e. \eqn{(q_{12}, q_{13}, q_{21}, q_{23}, q_{31}, q_{32})}.
#' For 2 states, this means \eqn{\beta = (\log q_{21}, \log q_{12})} by default and \eqn{\beta = (\log q_{12}, \log q_{21})} with \code{byrow = TRUE}.
#'
#' \strong{Covariates.} If a design matrix \code{Z} is provided, each off-diagonal entry depends on covariates via \eqn{q_{ij}^{(t)} = \exp(z_t^\top \beta_{ij})}, where \eqn{z_t} is row \eqn{t} of \code{Z}, and one generator matrix is returned for each row of \code{Z}.
#' Then \code{beta} needs to be a matrix of coefficients of dimension \code{c(nStates * (nStates-1), p+1)}, where the first column contains the intercepts and rows are ordered as above.
#' Alternatively, a matrix of linear predictors \code{Eta} can be provided, with one column per off-diagonal entry in the same order.
#' When passed to \code{\link{tpm_ct}}, the generator is assumed constant within each interval, so row \eqn{t} of \code{Z} should contain the covariates at the start of interval \eqn{t}.
#'
#' @family transition probability matrix functions
#' 
#' @param beta 
#' parameters; either
#'   \itemize{
#'      \item a vector of length \code{nStates * (nStates-1)}, or
#'      \item a matrix of dimension \code{c(nStates * (nStates-1), p+1)} if design matrix \code{Z} is also provided.
#'   }
#'
#' @param Z
#' optional covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p+1)}.
#' If provided, \code{beta} needs to be a matrix of dimension \code{c(nStates * (nStates-1), p+1)}.
#' 
#' @param Eta 
#' optional pre-calculated matrix of linear predictors of dimension \code{c(nObs, nStates * (nStates-1))}.
#' If provided, \code{Z} and \code{beta} will be ignored.
#' 
#' @param byrow 
#' logical indicating if the generator matrix should be filled by row
#'
#' @param report 
#' logical; if \code{TRUE} (default), the coefficient matrix \code{beta} is reported from the fitted model, if \code{Z} is provided. Requires automatic differentiation with \code{RTMB}.
#'
#' @param param 
#' deprecated, please use argument \code{beta} instead.
#' 
#' @return infinitesimal generator matrix of dimension \code{c(nStates, nStates)} or array of such matrices of dimension \code{c(nStates, nStates, nObs)} if \code{Z} or \code{Eta} is provided.
#' @export
#' @import RTMB
#'
#' @examples
#' # 2 states: 2 free off-diagonal elements
#' generator(rep(-1, 2))
#' # 3 states: 6 free off-diagonal elements
#' generator(rep(-2, 6))
generator <- function(
    beta,
    Z = NULL, 
    Eta = NULL,
    byrow = FALSE, 
    report = TRUE,
    param = NULL
) {
  
  if(!is.null(param)) {
    beta <- param
    message("Argument 'param' is deprecated. Please use 'beta' instead.")
  }
  
  # one matrix per row if matrix of linear predictors or design matrix is provided
  if(!is.null(Eta) && is.matrix(Eta)) {
    return(
      generator_inhom(Eta = Eta, byrow = byrow, report = report)
    )
  }
  if(!is.null(Z)) {
    if(!is.matrix(beta)) {
      stop("If a design matrix is provided, beta must be a matrix of coefficients.")
    }
    return(
      generator_inhom(Z = Z, beta = beta, byrow = byrow, report = report)
    )
  }
  
  "[<-" <- ADoverload("[<-") # currently necessary
  
  K <- length(beta)
  # for N > 1: N*(N-1) is bijective with solution
  N <- 0.5 + sqrt(0.25 + K)
  int_N <- abs(N - round(N)) < .Machine$double.eps^0.5
  if (!int_N) {
    stop("The length of beta is not compatible with a generator matrix (nStates * (nStates-1) for integer nStates).")
  }
  N <- as.integer(round(N))
  
  expParam <- exp(beta)
  
  Q <- AD(matrix(0, N, N))
  ind <- 1
  for(i in 1:N) {
    for(j in 1:N) {
      if(!byrow){
        if(i != j){       # column-wise filling
          Q[j, i] <- expParam[ind]
          ind <- ind + 1
        }
      } else {
        if(j != i){       # row-wise filling
          Q[i, j] <- expParam[ind]
          ind <- ind + 1
        }
      }
    }
  }
  
  # Normalize rows
  diag(Q) <- -rowSums(Q)

  # naming
  statenames <- paste0("S", 1:N)
  rownames(Q) <- statenames
  colnames(Q) <- statenames
  
  return(Q)
}


#' Build generator matrices of a continuous-time Markov chain
#' 
#' This function builds \strong{infinitesimal generator matrices} for a \strong{continuous-time Markov chain} based on a design matrix and coefficient matrix.
#' 
#' \strong{Deprecated:} please use \code{\link{generator}(beta, Z)} for all model types instead.
#' 
#' @details
#' Off-diagonal entries are calculated as \eqn{\exp(Z \beta_i)} to ensure positivity. The diagonal entries are then set to the negative row sums, which is required for generator matrices.
#' 
#' 
#' @family transition probability matrix functions
#' 
#' @param Z 
#' Covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p+1)}. If \code{Z} has only \code{p} columns, an intercept column is added automatically.
#'
#' @param beta 
#' Matrix of coefficients for the off-diagonal elements of the generator matrix 
#' of dimension \code{c(nStates * (nStates-1), p+1)}. The first column contains the intercepts.
#' 
#' @param Eta 
#' optional pre-calculated matrix of linear predictors of dimension \code{c(nObs, nStates * (nStates-1))}.
#' If provided, no \code{Z} and \code{beta} are necessary and will be ignored.
#'
#' @param byrow 
#' logical indicating if the generator matrices should be filled by row
#'
#' @param report 
#' logical; if \code{TRUE} (default), the coefficient matrix \code{beta} is reported from the fitted model. Requires automatic differentiation with \code{RTMB}.
#' 
#' @return array of infinitesimal generator matrices of dimension \code{c(nStates, nStates, nObs)}
#' @export
#' @import RTMB
#'
#' @examples
#' # 2 states: 2 free off-diagonal elements
#' generator(rep(-1, 2))
#' # 3 states: 6 free off-diagonal elements
#' generator(rep(-2, 6))
generator_g <- function(
    Z, 
    beta, 
    Eta = NULL, 
    byrow = FALSE, 
    report = TRUE
){
  
  deprecated(
    "generator_g() is deprecated, please use generator(beta, Z) for all model types instead."
  )
  
  generator(beta, Z = Z, Eta = Eta, byrow = byrow, report = report)
}

# generator matrices for each row of Z or Eta, used by generator()
generator_inhom <- function(
    Z, 
    beta, 
    Eta = NULL, 
    byrow = FALSE, 
    report = TRUE
){
  
  "[<-" <- ADoverload("[<-") # currently necessary
  
  if(is.null(Eta)) {
    K <- nrow(beta)
    p <- ncol(beta) - 1
  } else {
    K <- ncol(Eta)
  }
  
  N <- 0.5 + sqrt(0.25 + K)
  int_N <- abs(N - round(N)) < .Machine$double.eps^0.5
  if (!int_N) {
    stop("The number of rows of beta is not compatible with a transition probability matrix (N*(N-1) for integer N).")
  }
  N <- as.integer(round(N))
  
  if(is.null(Eta)) {
    Z <- as.matrix(Z)
    if(ncol(Z) == p){
      Z = cbind(1, Z) # adding intercept column
    } else if(ncol(Z) != p + 1){
      stop("The dimensions of Z and beta do not match.")
    }
    
    # report quantities for easy use later
    if(report) {
      # Setting colnames for beta: Inherit colnames from Z
      colnames(beta) <- colnames(Z)
      if(is.null(rownames(beta))){
        # Setting rownames: depends on byrow
        names <- outer(paste0("S", 1:N, ">"), paste0("S", 1:N), FUN = paste0) # matrix
        diag(names) <- NA
        rownames(beta) <- na.omit(if (byrow) c(t(names)) else c(names))
      }
      REPORT(beta)
    }
    
    check_matmul_tape(Z, beta)
    Eta <- Z %*% t(beta)
  }
    
  expEta <- exp(Eta)
  
  Q <- AD(array(0, dim = c(N, N, nrow(expEta))))
  
  ## Loop over entries (stuff over time happens vectorised which speeds up the tape)
  col_ind <- 1
  for(i in seq_len(N)){       # loop over rows
    for(j in seq_len(N)){     # loop over columns
      if(!byrow){
        if(i != j){           # column-wise filling
          Q[j, i, ] <- expEta[, col_ind]
          col_ind <- col_ind + 1
        }
      } else {
        if(j != i){           # row-wise filling
          Q[i, j, ] <- expEta[, col_ind]
          col_ind <- col_ind + 1
        }
      }
    }
  }
  
  # Set diagonal entry to - rowsum
  for(i in seq_len(N)){
    Q[i, i, ] <- -colSums(Q[i, , ])
  }
  
  # naming
  statenames <- paste0("S", 1:N)
  rownames(Q) <- statenames
  colnames(Q) <- statenames
  
  return(Q)
}



#' Builds the generator matrix of a CTHSMM-approximating CTMC
#'
#' @description
#' Continuous-time hidden semi-Markov models (CTHSMMs) are a flexible extension of continuous-time HMMs, where the state dwell-time distribution is explicitly modelled.
#' For direct numerical maximum likelihood estimation, CTHSMMs can be represented as continuous-time HMMs on an enlarged state space (of size \eqn{M}) with a structured generator matrix, where each dwell-time distribution is approximated by a Coxian phase-type distribution.
#'
#' This function computes the generator matrix to approximate a given CTHSMM by a continuous-time HMM with a larger state space. It is the continuous-time analogue of \code{\link{tpm_hsmm}}.
#'
#' @family transition probability matrix functions
#'
#' @param omega embedded transition probability matrix of dimension \code{c(nStates, nStates + nAbs)}. The last \code{nAbs} columns correspond to absorbing states, which have a single phase each.
#' @param dm state dwell-time distributions arranged in a list of length \code{nStates}. Each list element needs to be a vector of length m_i, where m_i is the state aggregate size, containing the probabilities \eqn{F(t_k) - F(t_{k-1})} of the intervals \eqn{(t_{k-1}, t_k]}, \eqn{t_k = k \Delta_i}, \eqn{\Delta_i = t_{\max, i} / (m_i - 1)}.
#' The last entry is the probability of the interval after \eqn{t_{\max, i}}, not all the remaining probability: its hazard continues as an exponential tail.
#' A single entry gives an exponential dwell time, whose rate \eqn{-\log(1 - d)/t_{\max, i}} matches the probability \eqn{d} of leaving within \eqn{t_{\max, i}}, e.g. \code{pexp(tmax, rate)}.
#' @param tmax start of the exponential tail, i.e. the end of the equidistant grid: a vector of length \code{nStates}, or a single value used for all states.
#' Alternatively, a list with the grid points of each state, i.e. the right ends \eqn{t_1 < \dots < t_{m_i}} of the intervals, one per entry of \code{dm}, for grids that are not equidistant.
#' @param eps small value to avoid numerical issues in the approximating generator matrix construction. Usually, this should not be changed.
#' @param iters number of fixed-point iterations correcting the Coxian approximation, such that its CDF matches the dwell-time CDF on the grid. \code{0} gives the uncorrected approximation. The correction needs enough phases (about 20 or more, and more for concentrated distributions). With too few, it can make the approximation worse, and \code{\link{forward_cthsmm}} gives a warning.
#'
#' @return extended-state-space generator matrix of the approximating continuous-time HMM
#' @export
#' @import RTMB
#'
#' @examples
#' # building the t.p.m. of the embedded Markov chain
#' omega = matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE)
#' # Weibull dwell times
#' shape = c(1.5, 0.8); scale = c(2, 3)
#' # defining state aggregate sizes
#' m = c(20, 30)
#' # start of the exponential tail 
#' tmax = qweibull(0.99, shape, scale)
#' # defining interval probabilities on an equidistant grid
#' interval_length = tmax / (m-1)
#' dm = lapply(1:2, function(i) diff(c(0, pweibull(1:m[i] * interval_length[i], shape[i], scale[i]))))
#' # generator of the approximating continuous-time Markov chain
#' Q = generator_cthsmm(omega, dm, tmax)
generator_cthsmm <- function(omega, dm, tmax, eps = 1e-10, iters = 5) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  "diag<-" <- ADoverload("diag<-")

  N <- length(dm)
  nAbs <- ncol(omega) - N
  if (nAbs < 0 || nrow(omega) != N) stop("omega needs dimension c(nStates, nStates + nAbs).")
  if (iters < 0 || iters != round(iters)) stop("iters must be a non-negative integer.")
  if (!is.list(tmax) && length(tmax) == 1) tmax <- rep(tmax, N)

  agsizes <- vapply(dm, length, 1L)
  M <- sum(agsizes) + nAbs
  starts <- c(0L, cumsum(agsizes))

  Q <- matrix(0, M, M)
  for (i in 1:N) {
    idx_i <- (starts[i] + 1):starts[i + 1]
    grid_i <- if (is.list(tmax)) tmax[[i]] else tmax[i] # end of the grid, or all its points
    ph <- coxian_ph(dm[[i]], grid_i, eps, iters)
    Q[idx_i, idx_i] <- ph$B
    for (j in setdiff(1:N, i)) Q[idx_i, starts[j] + 1] <- omega[i, j] * ph$exit
    for (a in seq_len(nAbs)) Q[idx_i, sum(agsizes) + a] <- omega[i, N + a] * ph$exit
  }

  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  as(AD(Q), "sparseMatrix")
}

# Coxian phase type of one state: sub-generator B and exit rates
# iters: number of corrections of the hazard increments, such that its CDF matches the one of dm on the grid
coxian_ph <- function(dm, tmax, eps = 1e-10, iters = 0) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  "diag<-" <- ADoverload("diag<-")

  m <- length(dm)
  # tmax: end of an equidistant grid of m intervals of length tmax / (m - 1) (one phase: one interval (0, tmax]),
  # or the m grid points themselves, i.e. the right ends of the intervals
  if (length(tmax) == 1) {
    Delta <- rep(tmax / max(m - 1, 1), m)
  } else {
    if (length(tmax) != m) stop("A grid needs one point for each entry of dm.")
    Delta <- diff(c(0, tmax)) # length of each interval
  }

  # hazard increments H(t_k) - H(t_{k-1}) from interval probabilities F(t_k) - F(t_{k-1})
  probs_to_hazards <- function(dm) {
    Fm <- cumsum(c(0, dm[-m]))
    ci <- max2(dm, eps) / (1 - Fm + eps / 2) # discrete hazards
    -log(max2(1 - ci, eps))
  }

  # sub-generator B and exit rates from the hazard increments
  subgen <- function(dH_k) {
    pi_k <- -expm1(-dH_k)
    hbar_k <- dH_k / Delta
    lambda_k <- hbar_k / pi_k
    prog_rate_k <- (1 - pi_k[-m]) * lambda_k[-m]
    B <- matrix(0, m, m)
    diag(B) <- -(c(prog_rate_k, 0) + hbar_k)
    if (m > 1) B[cbind(1:(m - 1), 2:m)] <- prog_rate_k
    list(B = B, exit = hbar_k)
  }

  dH <- probs_to_hazards(dm) # hazard increments of the dwell-time distribution
  ph <- subgen(dH)
  if (m == 1) return(ph) # exponential, already exact

  # correction: input hazard increments whose phase type has the hazard increments dH
  dH_input <- dH
  for (r in seq_len(iters)) {
    dH_ph <- probs_to_hazards(diff(c(0, phasetype_cdf(ph$B, Delta)))) # hazard increments of the current phase type
    dH_input <- dH_input * dH / dH_ph
    dH_input <- min2(max2(dH_input, eps), -log(eps)) # for numerical stability
    ph <- subgen(dH_input)
  }
  ph
}

# CDF F(t) = 1 - alpha exp(B t) 1 of a phase type starting in the first phase,
# at the grid points with intervals of length Delta
phasetype_cdf <- function(B, Delta) {
  "[<-" <- ADoverload("[<-")
  m <- nrow(B)
  ad <- ad_context()
  probs <- matrix(c(1, rep(0, m - 1)), ncol = 1) # probabilities of the phases at the current grid point
  cdf <- numeric(m)
  for (k in 1:m) {
    if (ad) {
      probs <- RTMB::expAv(as(AD(B) * Delta[k], "sparseMatrix"), probs, transpose = TRUE, tol = 1e-14)
    } else { # expAv() is slow without AD
      if (k == 1 || Delta[k] != Delta[k - 1]) step <- t(as.matrix(Matrix::expm(B * Delta[k])))
      probs <- step %*% probs
    }
    cdf[k] <- 1 - sum(probs)
  }
  cdf
}



# Functions for HSMMs -----------------------------------------------------


#' Build the conditional transition probability matrix of an HSMM
#'
#' @description
#' Hidden semi-Markov models are defined in terms of state dwell times and conditional transition probabilities,
#' given that the current state is left. These form the matrix \eqn{\Omega} (\code{omega}),
#' also called the embedded transition probability matrix, whose diagonal entries are zero as self-transitions are impossible.
#'
#' This function builds \eqn{\Omega} from unconstrained parameters, applying the inverse multinomial logistic link (softmax) to each row.
#' With a design matrix \code{Z}, it builds one matrix for each row of \code{Z}, so that \eqn{\Omega} depends on covariates.
#' Compatible with automatic differentiation by \code{RTMB}.
#'
#' @details
#' Each row has \code{nStates - 1} off-diagonal entries, of which the first is the reference (its predictor is fixed to 0),
#' so there are \code{nStates * (nStates - 2)} free parameters: none for 2 states, 3 for 3 states, 8 for 4 states.
#' The parameters fill a matrix with one row per state and \code{nStates - 2} columns, whose row \code{i} holds the parameters
#' of the second, third, ... off-diagonal entry of row \code{i}. By default, this matrix is filled by column, so that the
#' parameters of row \code{i} are \code{i}, \code{i + nStates}, ... (as in \code{tpm_emb()} of earlier versions).
#' With \code{byrow = TRUE}, it is filled by row, so that the parameters of each row are consecutive.
#' With \code{Z}, the rows of \code{beta} are in the same order.
#'
#' @family transition probability matrix functions
#'
#' @param beta
#' parameters; either
#'   \itemize{
#'      \item \code{NULL} (default) for 2 states, which have no free parameters,
#'      \item a vector of length \code{nStates * (nStates - 2)}, or
#'      \item a matrix of dimension \code{c(nStates * (nStates - 2), p + 1)} if \code{Z} is provided, with the intercepts in the first column.
#'   }
#' @param Z
#' optional covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p + 1)}.
#' If it has \code{p} columns, a column of ones is added.
#' @param byrow
#' logical; if \code{TRUE}, the parameters of each row of the matrix are consecutive, see \sQuote{Details}. Defaults to \code{FALSE}.
#' @param report
#' logical; if \code{TRUE} (default), the coefficient matrix \code{beta} is reported from the fitted model, if \code{Z} is provided.
#'
#' @return conditional transition probability matrix of dimension \code{c(nStates, nStates)},
#' or array of such matrices of dimension \code{c(nStates, nStates, nObs)} if \code{Z} is provided
#' @export
#' @import RTMB
#'
#' @examples
#' # 2 states: no free parameters
#' omega <- tpm_switch()
#'
#' # 3 states: 3 free parameters
#' omega <- tpm_switch(c(0.5, -0.2, 0.1))
#'
#' # 4 states: 8 free parameters
#' omega <- tpm_switch(rep(0, 8))
#'
#' # 3 states, depending on a covariate
#' z <- rnorm(100)
#' beta <- cbind(c(0.5, -0.2, 0.1), c(0.3, 0, -0.4)) # intercepts and slopes
#' omega <- tpm_switch(beta, cbind(1, z)) # array with 100 slices
#'
#' # 4 states, with the parameters of each row one after another
#' omega <- tpm_switch(c(0.5, -1, 0.2, 0, 0.3, -0.4, 1, -0.1), byrow = TRUE)
tpm_switch <- function(beta = NULL, Z = NULL, byrow = FALSE, report = TRUE){
  "[<-" <- ADoverload("[<-")

  # linear predictors: one row, or one row for each row of Z
  if(is.null(Z)) {
    if(is.null(beta)) beta <- numeric(0) # 2 states
    Eta <- matrix(beta, nrow = 1, ncol = length(beta))
  } else {
    Z <- as.matrix(Z)
    if(is.null(beta)) beta <- matrix(0, 0, ncol(Z)) # 2 states
    if(!is.matrix(beta)) stop("If a design matrix is provided, beta must be a matrix of coefficients.")
    if(ncol(Z) == ncol(beta) - 1) Z <- cbind(1, Z) # intercept column
    if(ncol(Z) != ncol(beta)) stop("The dimensions of Z and beta do not match.")
    if(report) RTMB::REPORT(beta)
    Eta <- Z %*% t(beta)
  }

  # number of states from the number of parameters, nStates * (nStates - 2)
  K <- ncol(Eta)
  N <- 1 + sqrt(1 + K)
  if(abs(N - round(N)) > 1e-8) {
    stop("The number of parameters must be nStates * (nStates - 2): 0 for 2 states, 3 for 3 states, 8 for 4 states, etc.")
  }
  N <- as.integer(round(N))

  # each row: softmax over the off-diagonal entries, the first one as reference
  n <- nrow(Eta)
  omega <- AD(array(0, dim = c(N, N, n)))
  for(i in 1:N) {
    # parameters of row i
    if(byrow) {
      columns <- (i - 1) * (N - 2) + seq_len(N - 2)
    } else {
      columns <- i + (seq_len(N - 2) - 1) * N
    }
    expEta <- exp(cbind(0, Eta[, columns, drop = FALSE]))
    omega[i, -i, ] <- t(expEta / rowSums(expEta))
  }

  states <- paste0("S", 1:N)
  dimnames(omega) <- list(states, states, NULL)
  if(is.null(Z)) omega <- omega[, , 1]
  omega
}

#' Build the embedded transition probability matrix of an HSMM from unconstrained parameter vector
#'
#' \strong{Deprecated:} please use \code{\link{tpm_switch}} instead, which gives the same matrix.
#'
#' @param param unconstrained parameter vector of length \code{nStates * (nStates-2)}, or \code{NULL} for 2 states
#'
#' @return embedded/ conditional transition probability matrix of dimension \code{c(nStates, nStates)}
#' @export
#'
#' @examples
#' omega = tpm_emb(rep(0, 3))
tpm_emb = function(param = NULL){
  deprecated("tpm_emb() is deprecated, please use tpm_switch() instead.")
  tpm_switch(param)
}

#' Build all embedded transition probability matrices of an inhomogeneous HSMM
#'
#' \strong{Deprecated:} please use \code{\link{tpm_switch}} with argument \code{Z} instead, i.e. \code{tpm_switch(beta, Z)}.
#'
#' @param Z covariate design matrix with or without intercept column, i.e. of dimension \code{c(nObs, p)} or \code{c(nObs, p+1)}
#' @param beta matrix of coefficients of dimension \code{c(nStates * (nStates-2), p+1)}, with the intercepts in the first column
#' @param report logical, indicating whether the coefficient matrix beta should be reported from the fitted model. Defaults to \code{TRUE}.
#'
#' @return array of embedded/ conditional transition probability matrices of dimension \code{c(nStates, nStates, nObs)}
#' @export
#'
#' @examples
#' beta = matrix(c(rep(0, 3), -0.2, 0.2, 0.1), nrow = 3)
#' omega = tpm_emb_g(cbind(1, rnorm(100)), beta)
tpm_emb_g = function(Z, beta, report = TRUE){
  deprecated("tpm_emb_g() is deprecated, please use tpm_switch(beta, Z) instead.")
  tpm_switch(as.matrix(beta), Z, report = report)
}


#' Builds the transition probability matrix of an HSMM-approximating HMM
#'
#' @description
#' Hidden semi-Markov models (HSMMs) are a flexible extension of HMMs, where the state duration distribution is explicitly modelled.
#' For direct numerical maximum likelihood estimation, HSMMs can be represented as HMMs on an enlarged state space (of size \eqn{M}) and with structured transition probabilities.
#' 
#' This function computes the transition matrix to approximate a given HSMM by an HMM with a larger state space.
#'
#' @param omega embedded transition probability matrix of dimension \code{c(nStates, nStates)} as computed by \code{\link{tpm_switch}}.
#' @param dm state dwell-time distributions arranged in a list of length \code{nStates}. Each list element needs to be a vector of length N_i, where N_i is the state aggregate size.
#' @param Fm optional list of length \code{nStates} containing the cumulative distribution functions of the dwell-time distributions.
#' @param sparse logical, indicating whether the output should be a \strong{sparse} matrix. Defaults to \code{TRUE}.
#' @param eps rounding value: If an entry of the transition probability matrix is smaller, it is rounded to zero. Usually, this should not be changed.
#'
#' @return extended-state-space transition probability matrix of the approximating HMM
#' @export
#'
#' @examples
#' # building the t.p.m. of the embedded Markov chain
#' omega = matrix(c(0,1,1,0), nrow = 2, byrow = TRUE)
#' # defining state aggregate sizes
#' sizes = c(20, 30)
#' # defining state dwell-time distributions
#' lambda = c(5, 11)
#' dm = list(dpois(1:sizes[1]-1, lambda[1]), dpois(1:sizes[2]-1, lambda[2]))
#' # calculating extended-state-space t.p.m.
#' Gamma = tpm_hsmm(omega, dm)
tpm_hsmm <- function(omega, dm, 
                     Fm = NULL, sparse = TRUE, eps = 1e-10) {
  "c" <- ADoverload("c")
  check_omega(omega)
  
  Ni <- sapply(dm, length) # state aggregate sizes
  stay <- lapply(seq_along(dm), function(i) as.vector(hsmm_stay(dm[[i]], eps, Fm[[i]])))
  Gamma <- hsmm_Gamma(do.call(c, stay), omega, Ni)
  
  if(sparse) Gamma <- methods::as(Gamma, "sparseMatrix")
  Gamma
}

#' Builds all transition probability matrices of an inhomogeneous-HSMM-approximating HMM
#'
#' @description
#' Hidden semi-Markov models (HSMMs) are a flexible extension of HMMs. For direct numerical maximum likelihood estimation, HSMMs can be represented as HMMs on an enlarged state space (of size \eqn{M}) and with structured transition probabilities.
#' 
#' This function computes the transition matrices of an inhomogeneous HSMM.
#'
#' @param omega embedded transition probability matrix
#'
#' Either a matrix of dimension \code{c(nStates, nStates)} for homogeneous conditional transition probabilities (as computed by \code{\link{tpm_switch}}), or an array of dimension \code{c(nStates, nStates, nObs)} for inhomogeneous conditional transition probabilities (as computed by \code{\link{tpm_switch}} with a design matrix).
#' @param dm state dwell-time distributions arranged in a list of length \code{nStates}
#'
#' Each list element needs to be a matrix of dimension \code{c(nObs, N_i)}, where each row t is the (approximate) probability mass function of state i at time t.
#' @param eps rounding value: If an entry of the transition probability matrix is smaller, it is rounded to zero. Usually, this should not be changed.
#'
#' @return list of length \code{nObs - max(sapply(dm, ncol)) + 1}, containing sparse extended-state-space transition probability matrices for each time point (except the first \code{max(sapply(dm, ncol)) - 1}).
#' @export
#'
#' @examples
#' N = 2
#' # time-varying mean dwell times
#' n = 100
#' z = runif(n)
#' beta = matrix(c(2, 2, 0.1, -0.1), nrow = 2)
#' Lambda = exp(cbind(1, z) %*% t(beta))
#' sizes = c(15, 15) # approximating chain with 30 states
#' # state dwell-time distributions
#' dm = lapply(1:N, function(i) sapply(1:sizes[i]-1, dpois, lambda = Lambda[,i]))
#' 
#' ## homogeneous conditional transition probabilities
#' # diagonal elements are zero, rowsums are one
#' omega = matrix(c(0,1,1,0), nrow = N, byrow = TRUE)
#' 
#' # calculating extended-state-space t.p.m.s
#' Gamma = tpm_ihsmm(omega, dm)
#' 
#' ## inhomogeneous conditional transition probabilities
#' # omega can be an array
#' omega = array(omega, dim = c(N,N,n))
#' 
#' # calculating extended-state-space t.p.m.s
#' Gamma = tpm_ihsmm(omega, dm)
tpm_ihsmm = function(omega, dm, 
                     eps = 1e-10){
  check_omega(omega)
  
  n <- nrow(dm[[1]]) # length of timeseries
  Ni <- sapply(dm, ncol) # state aggregate sizes
  if(is.matrix(omega)) omega <- array(omega, dim = c(dim(omega), n))
  
  # Gamma^(t) leads from t into t + 1 and needs stays entered up to max(Ni) - 1 time points before t
  times <- max(Ni):n
  stay <- hsmm_lag(lapply(dm, hsmm_stay, eps = eps), into = times + 1)
  
  lapply(seq_along(times), function(k) {
    Gamma <- hsmm_Gamma(stay[k, ], omega[, , times[k]], Ni)
    methods::as(Gamma, "sparseMatrix")
  })
}

#' Builds all transition probability matrices of a periodic-HSMM-approximating HMM
#'
#' @description
#' Hidden semi-Markov models (HSMMs) are a flexible extension of HMMs. For direct numerical maximum likelihood estimation, HSMMs can be represented as HMMs on an enlarged state space (of size \eqn{M}) and with structured transition probabilities.
#' 
#' This function computes the transition matrices of a periodically inhomogeneous HSMM.
#'
#' @param omega embedded transition probability matrix
#'
#' Either a matrix of dimension \code{c(nStates, nStates)} for homogeneous conditional transition probabilities (as computed by \code{\link{tpm_switch}}), or an array of dimension \code{c(nStates, nStates, L)} for inhomogeneous conditional transition probabilities (as computed by \code{\link{tpm_switch}} with a design matrix).
#' @param dm state dwell-time distributions arranged in a list of length \code{nStates}
#'
#' Each list element needs to be a matrix of dimension \code{c(L, N_i)}, where each row t is the (approximate) probability mass function of state i at time t.
#' @param eps rounding value: If an entry of the transition probability matrix is smaller, it is rounded to zero. Usually, this should not be changed.
#'
#' @return list of length L, containing sparse extended-state-space transition probability matrices of the approximating HMM for each time point of the cycle.
#' @export
#'
#' @examples
#' N = 2 # number of states
#' L = 24 # cycle length
#' # time-varying mean dwell times
#' Z = cosinor(1:L, period = L) # trigonometric basis functions design matrix
#' beta = matrix(c(2, 2, 0.1, -0.1, -0.2, 0.2), nrow = 2)
#' Lambda = exp(cbind(1, Z) %*% t(beta))
#' sizes = c(20, 20) # approximating chain with 40 states
#' # state dwell-time distributions
#' dm = lapply(1:N, function(i) sapply(1:sizes[i]-1, dpois, lambda = Lambda[,i]))
#' 
#' ## homogeneous conditional transition probabilities
#' # diagonal elements are zero, rowsums are one
#' omega = matrix(c(0,1,1,0), nrow = N, byrow = TRUE)
#' 
#' # calculating extended-state-space t.p.m.s
#' Gamma = tpm_phsmm(omega, dm)
#' 
#' ## inhomogeneous conditional transition probabilities
#' # omega can be an array
#' omega = array(omega, dim = c(N,N,L))
#' 
#' # calculating extended-state-space t.p.m.s
#' Gamma = tpm_phsmm(omega, dm)
tpm_phsmm = function(omega, dm, 
                     eps = 1e-10){
  check_omega(omega)
  
  L <- nrow(dm[[1]]) # period length
  Ni <- sapply(dm, ncol) # state aggregate sizes
  if(is.matrix(omega)) omega <- array(omega, dim = c(dim(omega), L))
  
  # Gamma^(t) leads from t into t + 1
  stay <- hsmm_lag(lapply(dm, hsmm_stay, eps = eps), into = 1:L + 1, L = L)
  
  lapply(1:L, function(t) {
    Gamma <- hsmm_Gamma(stay[t, ], omega[, , t], Ni)
    methods::as(Gamma, "sparseMatrix")
  })
}

