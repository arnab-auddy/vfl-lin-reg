
clip_l2     <- function(v, R) { nv <- sqrt(sum(v^2)); if (nv > R) v * (R / nv) else v }
clip_scalar <- function(x, R) sign(x) * pmin(abs(x), R)   # vectorized scalar clip

kappafun <- function(epsilon, delta) {
  # epsilon > 0; 0 < delta < 1
  L <- log(1.25 / delta)
  upper <- (sqrt(L) + sqrt(L + epsilon)) / (sqrt(2) * epsilon)
  
  f <- function(k) {
    if (k == 0) return(1 - delta)
    pnorm(1 / (2 * k) - epsilon * k) -
      exp(epsilon + pnorm(-1 / (2 * k) - epsilon * k,
                          log.p = TRUE)) - delta
  }
  
  uniroot(f, interval = c(0, upper), tol = 1e-10)$root
}

#R0 <- 2


## ===========================================================================
## Main routine: Algorithm 3
## ===========================================================================
#
# Y  : length-n response vector          (held at Server 1, together with X)
# X  : n x dX covariate matrix           (held at Server 1)
# Z  : n x dZ covariate matrix           (held at Server 2)
# eps1, delta1 : Server 1's DP budget
# eps2, delta2 : Server 2's DP budget
# T            : number of communication rounds (default: ceiling(log n))
# eta          : step size (default: a conservative generic value; TUNE THIS)
# CX, CZ       : clipping-radius constants (R_X = CX*sqrt(log n), etc.)
#
algorithm3_dp_regression_split <- function(Y, X, Z,
                                           eps1, delta1, eps2, delta2,
                                           T = NULL, eta = NULL, R0 = R0,
                                           CX = 1, CZ = 1,
                                           CbetaX, CbetaZ) {
  X <- as.matrix(X); Z <- as.matrix(Z)
  n  <- length(Y)
  dX <- ncol(X)
  dZ <- ncol(Z)
  stopifnot(nrow(X) == n, nrow(Z) == n)
  
  eps1_tilde <- eps1 / sqrt(log(2 / delta1))
  eps2_tilde <- eps2 / sqrt(log(2 / delta2))
  
  kappa1 <- kappafun(epsilon = eps1, delta = delta1)
  kappa2 <- kappafun(epsilon = eps2, delta = delta2)
  
  if (is.null(T))   T   <- max(1, ceiling(log(n)))
  # Theorem 4.3's contraction condition is on eta * lambda_max(Sigma), not on
  # eta/T -- eta should NOT shrink as T grows. 0.5 is a generic placeholder
  # assuming roughly unit-scale covariates; TUNE against lambda_max(Sigma).
  if (is.null(eta)) eta <- 0.5
  
  block_size <- floor(n / (2 * T))
  if (block_size < 1) stop("n is too small for 2*T blocks of positive size; reduce T.")
  used_n <- 2 * T * block_size
  J <- lapply(seq_len(2 * T), function(k) ((k - 1) * block_size + 1):(k * block_size))
  
  ## clipping radii (Theorem 4.3), see caveat (3)
  
  CX = 1.5#0.9
  CZ = 1.5#0.9
  
  #RX <- CX * sqrt(log(n))
  #RZ <- CZ * sqrt(log(n))
  #denom   <- max(1e-8, min(1, eps1_tilde, eps2_tilde))
  #R_x_yz  <- CX * sqrt(log(n)) / denom     # R_{x,(y),(z)} -- used in the X-gradient clip
  #R_z_xy  <- CZ * sqrt(log(n)) / denom     # R_{z,(x),(y)} -- used in the Z-gradient clip
  #R_xy    <- RX                            # R_{x,y}       -- used in the v~_{X,Y} broadcast clip
  #R_z_bc  <- RZ                            # R_z           -- used in the v~_Z broadcast clip
  
  ## broadcast state, initialized to 0 for every index (see caveat (2))
  vZ  <- rep(NA, n)   # v~_{Z,i}:   Server 2's message consumed by Server 1
  vXY <- rep(NA, n)   # v~_{X,Y,i}: Server 1's message consumed by Server 2
  
  vZ[J[[1]]] <- 0
  vXY[J[[2]]] <- 0
  
  #betaX <- betaX_true #
  betaX <- rep(0, dX)
  betaZ <- rep(0, dZ)
  
  betaX_path <- matrix(NA_real_, nrow = T, ncol = dX)
  betaZ_path <- matrix(NA_real_, nrow = T, ncol = dZ)
  
  for (t in 0:(T - 1)) {
    
    ## ---------------- Server 1: X-update, using block J_{2t+1} ----------
    blk_X <- J[[2 * t + 1]]
    resid_X <- as.numeric(X[blk_X, , drop = FALSE] %*% betaX) + vZ[blk_X] - Y[blk_X]
    
    grad_X <- X[blk_X, , drop = FALSE] * resid_X
    
    R_x_yz <- R0#quantile(abs(grad_X),.9)
    
    grad_X <- sign(grad_X) * pmin(abs(grad_X), R_x_yz)
    
    grad_sum <- colSums(grad_X)
    
    wX_sd <- eta * R_x_yz * kappa1 * sqrt(4 * dX ) / (length(blk_X))
    wX <- rnorm(dX, mean = 0, sd = wX_sd)
    
    betaX_new <- betaX - (eta * 2*T / n) * grad_sum + wX
    betaX_new <- clip_l2(betaX_new, CbetaX)   # projection onto B_XZ's X-block
    
    #betaX_new <- betaX_true
    
    ## broadcast v~_{X,Y,i} for the block Server 2 will need next round: J_{2t+4}
    if (2 * t + 4 <= 2 * T) {
      blk_next <- J[[2 * t + 4]]
      resid_xy <- as.numeric(X[blk_next, , drop = FALSE] %*% betaX_new) - Y[blk_next]
      R_xy <- R0#quantile(abs(resid_xy),.9)
      resid_xy_c <- clip_scalar(resid_xy, R_xy)
      noise_xy <- rnorm(length(blk_next), mean = 0,
                        sd = sqrt(4) * R_xy * kappa1)
      vXY[blk_next] <- resid_xy_c + noise_xy
    }
    #betaX <- betaX_true 
    betaX <- betaX_new
    
    ## ---------------- Server 2: Z-update, using block J_{2t+2} -----------
    blk_Z <- J[[2 * t + 2]]
    resid_Z <- as.numeric(Z[blk_Z, , drop = FALSE] %*% betaZ) + vXY[blk_Z]
    
    R_z_xy <- R0#quantile(abs(Z[blk_Z, , drop = FALSE]*(resid_Z)),.9)
    
    Zresid_Z_c <- clip_scalar(Z[blk_Z, , drop = FALSE] * resid_Z, R_z_xy)
    
    grad_sum2 <- colSums(Zresid_Z_c)#/(2*T)
    
    wZ_sd <- eta * R_z_xy * kappa2 * sqrt(4 * dZ) / (length(blk_Z))
    wZ <- rnorm(dZ, mean = 0, sd = wZ_sd)
    
    betaZ_new <- betaZ - (eta * 2*T / n) * grad_sum2 + wZ
    betaZ_new <- clip_l2(betaZ_new, CbetaZ)   # projection onto B_XZ's Z-block
    
    ## broadcast v~_{Z,i} for the block Server 1 will need next round: J_{2t+3}
    if (2 * t + 3 <= 2 * T) {
      blk_next2 <- J[[2 * t + 3]]
      resid_z <- as.numeric(Z[blk_next2, , drop = FALSE] %*% betaZ_new)
      
      R_z_bc <- R0#quantile(abs(resid_z),0.9)
      
      resid_z_c <- clip_scalar(resid_z, R_z_bc)
      noise_z <- rnorm(length(blk_next2), mean = 0,
                       sd = sqrt(4) * R_z_bc * kappa2)
      vZ[blk_next2] <- resid_z_c + noise_z
    }
    betaZ <- betaZ_new
    
    betaX_path[t + 1, ] <- betaX
    betaZ_path[t + 1, ] <- betaZ
  }
  
  list(
    betaX_hat = betaX, betaZ_hat = betaZ,
    betaX_path = betaX_path, betaZ_path = betaZ_path,
    T = T, eta = eta, used_n = used_n, block_size = block_size,
    #RX = RX, RZ = RZ, 
    R_x_yz = R_x_yz, R_z_xy = R_z_xy
  )
}

## ===========================================================================
## Demo / sanity check against OLS on synthetic data
## ===========================================================================
if (sys.nframe() == 0) {   # only runs when script is Rscript'd directly
  #set.seed(1)
  
  n  <- 42000
  dX <- 21
  dZ <- 21
  betaX_true <- rep(c(0.5, -0.5, 0.5), dX/3)
  betaZ_true <- rep(c(0.5, 0.5, -0.5), dZ/3)
  
  betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
  betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))
  
  sigma_true <- .7
  
  X <- matrix(rnorm(n * dX), n, dX)
  Z <- matrix(rnorm(n * dZ), n, dZ)   # independent of X for this sanity check
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_true))
  
  fit <- algorithm3_dp_regression_split(
    Y, X, Z,
    eps1 = 2, delta1 = 1e-4,
    eps2 = 2, delta2 = 1e-4,
    T = 10, eta = .75,
    CbetaX = sqrt(sum(betaX_true^2)), 
    CbetaZ = sqrt(sum(betaZ_true^2))
  )
  
  ols <- lm(Y ~ X + Z - 1)
  
  cat("True beta_X:  ", round(betaX_true, 3), "\n")
  cat("DP estimate:  ", round(fit$betaX_hat, 3), "\n")
  cat("OLS estimate: ", round(coef(ols)[1:dX], 3), "\n\n")
  
  cat("True beta_Z:  ", round(betaZ_true, 3), "\n")
  cat("DP estimate:  ", round(fit$betaZ_hat, 3), "\n")
  cat("OLS estimate: ", round(coef(ols)[(dX + 1):(dX + dZ)], 3), "\n\n")
  
  cat("T =", fit$T, ", eta =", round(fit$eta, 4),
      ", block size =", fit$block_size, "(used", fit$used_n, "of", n, "samples)\n")
  
  cat("\nbeta_X convergence across rounds (L2 error to truth):\n")
  print(round(sqrt(rowSums(sweep(fit$betaX_path, 2, betaX_true)^2)), 3))
  
  cat("\nbeta_Z convergence across rounds (L2 error to truth):\n")
  print(round(sqrt(rowSums(sweep(fit$betaZ_path, 2, betaZ_true)^2)), 3))
}