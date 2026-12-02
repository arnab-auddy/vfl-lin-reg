# ============================================================================
# Algorithm 6: Differentially Private Linear Regression in One Servers
#
# Model: Y_i = X_i^T beta_X + Z_i^T beta_Z + xi_i
#   Server 1 holds (Y, X), Server 2 holds Z.
#   Unlike Algorithm 1, the servers now speak sequentially, in alternating
#   rounds: Server 1 takes a private gradient step and broadcasts a scalar
#   residual for a future block; Server 2 does the same in the other
#   direction.
#

## ---- shared utilities (same as Algorithm 1's script) ----------------

clip_l2     <- function(v, R) { nv <- sqrt(sum(v^2)); if (nv > R) v * (R / nv) else v }
clip_scalar <- function(x, R) sign(x) * pmin(abs(x), R)   # vectorized scalar clip

## ===========================================================================
## Main routine: Algorithm 6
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
algorithm6_dp_regression <- function(Y, X, Z,
                                     eps1, delta1, eps2, delta2,
                                     T = NULL, eta = NULL,
                                     CX = 1, CZ = 1,
                                     CbetaX, CbetaZ) {
  
  Cbeta <- sqrt(CbetaX^2 + CbetaZ^2)
  
  X <- as.matrix(X); Z <- as.matrix(Z)

  n  <- length(Y)
  dX <- ncol(X)
  dZ <- ncol(Z)
  
  XZ <- cbind(X,Z)
  
  stopifnot(nrow(X) == n, nrow(Z) == n)
  
  eps1_tilde <- eps1 / sqrt(log(2 / delta1))
  eps2_tilde <- eps2 / sqrt(log(2 / delta2))
  
  if (is.null(T))   T   <- max(1, ceiling(log(n)))
  # Theorem 4.3's contraction condition is on eta * lambda_max(Sigma), not on
  # eta/T -- eta should NOT shrink as T grows. 0.5 is a generic placeholder
  # assuming roughly unit-scale covariates; TUNE against lambda_max(Sigma).
  if (is.null(eta)) eta <- 0.5
  
  block_size <- n#floor(n / (2 * T))
  if (block_size < 1) stop("n is too small for 2*T blocks of positive size; reduce T.")
  used_n <- 2 * T * block_size
  J <- lapply(seq_len(2 * T), function(k) ((k - 1) * block_size + 1):(k * block_size))
  
  J <- lapply(seq_len(2 * T), function(k) seq(1:n))
  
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
  
  betaXZ <- rep(0, dX+dZ)

  betaXZ_path <- matrix(NA_real_, nrow = T, ncol = dX+dZ)

  for (t in 0:(T - 1)) {
    
    ## ---------------- Server 1: X-update, using block J_{2t+1} ----------
    blk_X <- seq(1:n)
    resid_X <- as.numeric(XZ %*% betaXZ) - Y[blk_X]
    
    R_x_yz <- 2 #quantile(abs(resid_X),.9)
    resid_X_c <- clip_scalar(resid_X, R_x_yz)
    grad_sum <- colSums(XZ[blk_X, , drop = FALSE] * resid_X_c)/(2*T)
    
    wXZ_sd <- eta * R_x_yz * sqrt(2 * (dX +dZ)* log(2 / delta1)*(2*T)) / (length(blk_X) * eps1)
    wXZ <- rnorm(dX+dZ, mean = 0, sd = wXZ_sd)
    
    betaXZ_new <- betaXZ - (eta * 2*T / n) * grad_sum + wXZ
    betaXZ_new <- clip_l2(betaXZ_new, Cbeta)   # projection onto B_XZ's X-block
    
    
    betaXZ <- betaXZ_new
    
    betaXZ_path[t + 1, ] <- betaXZ
  }
  
  list(
    betaX_hat = betaXZ[1:dX], betaZ_hat = betaXZ[(dX+1):(dX+dZ)],
    betaXZ_path = betaXZ_path,
    T = T, eta = eta, used_n = used_n, block_size = block_size,
    #RX = RX, RZ = RZ, 
    R_x_yz = R_x_yz#, R_z_xy = R_z_xy
  )
}

## ===========================================================================
## Demo / sanity check against OLS on synthetic data
## ===========================================================================
if (sys.nframe() == 0) {   # only runs when script is Rscript'd directly
  #set.seed(1)
  
  n  <- 4000
  dX <- 3
  dZ <- 3
  betaX_true <- rep(c(0.5, -0.5, 0.5), dX/3)
  betaZ_true <- rep(c(0.5, 0.5, -0.5), dZ/3)
  
  betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
  betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))
  
  sigma_true <- .7
  
  X <- matrix(rnorm(n * dX), n, dX)
  Z <- matrix(rnorm(n * dZ), n, dZ)   # independent of X for this sanity check
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_true))
  
  fit <- algorithm6_dp_regression(
    Y, X, Z,
    eps1 = 0.1, delta1 = 1e-4,
    eps2 = 0.1, delta2 = 1e-4,
    T = 20, eta = .75,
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
  
  cat("\nbeta_XZ convergence across rounds (L2 error to truth):\n")
  print(round(sqrt(rowSums(sweep(fit$betaXZ_path, 2, c(betaX_true,betaZ_true))^2)), 3))
  
}