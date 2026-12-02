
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


## ===========================================================================
## Main routine: interactive DP regression, asymmetric budgets,
##               Server 1 (X, Y) speaks first in every round
## ===========================================================================
#
# Intended regime: eps1_tilde^2 >= dX * eps2_tilde^2  (tighter privacy at Server 2)
#
# Y  : length-n response vector          (held at Server 1, together with X)
# X  : n x dX covariate matrix           (held at Server 1)
# Z  : n x dZ covariate matrix           (held at Server 2)
# eps1, delta1 : Server 1's DP budget  -- split 3 ways: (eps1/3, delta1/3) per release
# eps2, delta2 : Server 2's DP budget  -- split 2 ways: (eps2/2, delta2/2) per release
# T            : number of iterations = number of blocks (default: ceiling(log n))
# eta          : step size (default: generic placeholder; TUNE THIS)
# CbetaX, CbetaZ : projection radii (C_p) for the X- and Z-blocks
#
# Clipping radii (Theorem 4.3 / App. D, with l = log n, a1 = log(2/delta1)/eps1^2):
#   Rx     : raw x coordinates, x~_i                 theory: sqrt(l)
#   Rxy    : scalar residual x'b_X - y, v~_{X,Y}     theory: sqrt(l)
#   Rx_y   : local X-gradient  (x'b_X - y) x         theory: l
#   Rz_x   : cross X-gradient  (z'b_Z) x~            theory: l^{3/2} sqrt(1 v dX a1)
#   Rz_x_y : Z-gradient (z'b_Z + v~_{X,Y}) z         theory: l^{3/2} sqrt(1 v a1)
# As in the alternating-order code, the log n factors are replaced by R0. Rz_x and Rz_x_y
# must still scale with the noise in x~ and v~_{X,Y}; by default they are R0 times
# the coordinate sd of those (signal + privacy noise), which has the same
# sqrt(dX a1) / sqrt(a1) scaling as the theory radii.
#
dp_regression_asym_server1_first <- function(Y, X, Z,
                                             eps1, delta1, eps2, delta2,
                                             T = NULL, eta = NULL,
                                             CbetaX, CbetaZ,
                                             R0,
                                             Rz_x = NULL, Rz_x_y = NULL) {
  X <- as.matrix(X); Z <- as.matrix(Z)
  n  <- length(Y)
  dX <- ncol(X)
  dZ <- ncol(Z)
  stopifnot(nrow(X) == n, nrow(Z) == n)
  
  Rx = R0
  Rxy = R0
  Rx_y = R0
  
  #eps1_tilde <- eps1 / sqrt(log(2 / delta1))
  #eps2_tilde <- eps2 / sqrt(log(2 / delta2))
  #if (eps1_tilde^2 < dX * eps2_tilde^2)
  #  warning("eps1_tilde^2 < dX * eps2_tilde^2: this procedure is designed for tighter privacy at Server 2.")
  
  kappa1 <- kappafun(epsilon = eps1 / 3, delta = delta1 / 3)   # Server 1: 3 releases per round
  kappa2 <- kappafun(epsilon = eps2 / 2, delta = delta2 / 2)   # Server 2: 2 releases per round
  
  if (is.null(T))   T   <- max(1, ceiling(log(n)))
  if (is.null(eta)) eta <- 0.5
  
  block_size <- floor(n / T)
  if (block_size < 1) stop("n is too small for T blocks of positive size; reduce T.")
  used_n <- T * block_size
  J <- lapply(seq_len(T), function(k) ((k - 1) * block_size + 1):(k * block_size))
  
  ## per-coordinate noise sd of Server 1's row-level messages
  sd_xtilde <- sqrt(4 * dX) * Rx * kappa1    # x~_i      = Pi_Rx(x_i) + w_{X,i}
  sd_vxy    <- sqrt(4) * Rxy * kappa1        # v~_{XY,i} = Pi_Rxy(x_i'b_X - y_i) + w_{XY,i}
  
  if (is.null(Rz_x))   Rz_x   <- R0 * sqrt(max(1, sd_xtilde^2))/4
  if (is.null(Rz_x_y)) Rz_x_y <- R0 * sqrt(max(1, sd_vxy^2))
  
  betaX <- rep(0, dX)
  betaZ <- rep(0, dZ)
  
  betaX_path <- matrix(NA_real_, nrow = T, ncol = dX)
  betaZ_path <- matrix(NA_real_, nrow = T, ncol = dZ)
  
  # The paper's counter k alternates odd (Server 1) / even (Server 2) inside each
  # iteration, so both halves below run once per t, on the same block J_{t+1},
  # and both use the frozen pair (betaX, betaZ) = (beta_{X,t}, beta_{Z,t}).
  for (t in 0:(T - 1)) {
    
    blk <- J[[t + 1]]
    Xb  <- X[blk, , drop = FALSE]
    Zb  <- Z[blk, , drop = FALSE]
    Yb  <- Y[blk]
    
    ## ---------------- k odd -- Server 1 speaks (steps 6-11) ---------------
    resid_X <- as.numeric(Xb %*% betaX) - Yb
    
    # step 9: local X step  b_{X,t+0.5}
    grad_X <- clip_scalar(Xb * resid_X, Rx_y)
    wX1_sd <- eta * Rx_y * kappa1 * sqrt(4 * dX) / (n / T)
    wX1    <- rnorm(dX, mean = 0, sd = wX1_sd)
    bX_half <- betaX - (eta * T / n) * colSums(grad_X) + wX1
    
    # step 10: private scalar residuals v~_{X,Y,i} and private vectors x~_i
    vXY    <- clip_scalar(resid_X, Rxy) +
      rnorm(length(blk), mean = 0, sd = sd_vxy)
    Xtilde <- clip_scalar(Xb, Rx) +
      matrix(rnorm(length(blk) * dX, mean = 0, sd = sd_xtilde), length(blk), dX)
    
    # step 11: publish bX_half, {(Xtilde_i, vXY_i) : i in J_{t+1}}
    
    ## ---------------- k even -- Server 2 responds (steps 14-18) -----------
    zb <- as.numeric(Zb %*% betaZ)
    
    # step 16: cross X step, using the private x~_i
    grad_X2 <- clip_scalar(Xtilde * zb, Rz_x)
    wX2_sd  <- eta * Rz_x * kappa2 * sqrt(4 * dX) / (n / T)
    wX2     <- rnorm(dX, mean = 0, sd = wX2_sd)
    bX_new  <- bX_half - (eta * T / n) * colSums(grad_X2) + wX2
    
    # step 17: full Z step, using the private residuals v~_{X,Y,i}
    grad_Z <- clip_scalar(Zb * (zb + vXY), Rz_x_y)
    wZ_sd  <- eta * Rz_x_y * kappa2 * sqrt(4 * dZ) / (n / T)
    wZ     <- rnorm(dZ, mean = 0, sd = wZ_sd)
    bZ_new <- betaZ - (eta * T / n) * colSums(grad_Z) + wZ
    
    # step 18: project and broadcast
    betaX <- clip_l2(bX_new, CbetaX)
    betaZ <- clip_l2(bZ_new, CbetaZ)
    
    betaX_path[t + 1, ] <- betaX
    betaZ_path[t + 1, ] <- betaZ
  }
  
  list(
    betaX_hat = betaX, betaZ_hat = betaZ,
    betaX_path = betaX_path, betaZ_path = betaZ_path,
    T = T, eta = eta, used_n = used_n, block_size = block_size,
    Rx = Rx, Rxy = Rxy, Rx_y = Rx_y, Rz_x = Rz_x, Rz_x_y = Rz_x_y
  )
}


## ===========================================================================
## Demo / sanity check against OLS on synthetic data
## ===========================================================================
if (sys.nframe() == 0) {   # only runs when script is Rscript'd directly
  #set.seed(1)
  
  # The asymmetric regime forces one budget to be tiny (eps_small^2 <~ eps_big^2 / d),
  # and the row-level vector messages carry sqrt(d)-scaled noise, so these
  # procedures need more data per dimension than the alternating-order version.
  n  <- 20000
  dX <- 9
  dZ <- 9
  betaX_true <- rep(c(0.5, -0.5, 0.5), dX/3)
  betaZ_true <- rep(c(0.5, 0.5, -0.5), dZ/3)
  
  betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
  betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))
  
  sigma_true <- 1
  
  X <- matrix(rnorm(n * dX), n, dX)
  Z <- matrix(rnorm(n * dZ), n, dZ)   # independent of X for this sanity check
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_true))
  
  ols <- lm(Y ~ X + Z - 1)
  
  report <- function(fit, label) {
    cat("=====", label, "=====\n")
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
    cat("\n")
  }
  
  ## generous budget at Server 1, tight at Server 2
  fit <- dp_regression_asym_server1_first(
    Y, X, Z,
    eps1 = 8, delta1 = 1e-4,
    eps2 = 1, delta2 = 1e-4,
    T = 10, eta = .75,
    CbetaX = sqrt(sum(betaX_true^2)),
    CbetaZ = sqrt(sum(betaZ_true^2))
  )
  report(fit, "Server 1 speaks first")
}
