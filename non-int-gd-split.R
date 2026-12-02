# ============================================================================
# Non-interactive Multi-Step Linear Regression in Two Servers
# (Section 4.1, eq. (16); privacy calibration as in Appendix D.1)
#
# Model: Y_i = X_i^T beta_X + Z_i^T beta_Z + xi_i
#   Server 1 holds (Y, X), Server 2 holds Z. The sample is split into 2T
#   disjoint blocks; odd blocks update beta_X, even blocks update beta_Z.
#   Within a round neither server sees the other's current message, and both
#   updates of an iteration use the preceding public pair (beta_X, beta_Z).
#
# PRIVACY ACCOUNTING (analytic Gaussian mechanism, sd = sensitivity * kappa):
#   odd block : Server 2 -> S^(z)(2)(beta_Z), scalar, at (eps2, delta2)
#                 sd = 2 R_zbeta kappa(eps2, delta2) / mXZ
#               Server 1 -> 3 releases, each at (eps1/3, delta1/3):
#                 S^(x)(1)      sd = 2 sqrt(dX) RX kappa / mXZ
#                 Sigma_hat_XX  Frobenius sd (2 dX RX^2 / N) kappa
#                 nu_hat_X      sd = 2 sqrt(dX) R_xy kappa / N
#   even block: Server 1 -> S^(y,x)(2)(beta_X), ONE scalar release of the
#                 batch means of Pi_RY(Y) - Pi_R_xbeta(X^T beta_X), at (eps1, delta1)
#                 sd = 2 (RY + R_xbeta) kappa(eps1, delta1) / mZY
#               Server 2 -> 2 releases, each at (eps2/2, delta2/2):
#                 S^(z)(1)      sd = 2 sqrt(dZ) RZ kappa / mZY
#                 Sigma_hat_ZZ  Frobenius sd (2 dZ RZ^2 / N) kappa
#   N = block size. Blocks are disjoint, so the per-block budgets do not add.
#   (Eq. (16) prints R_y and kappa(eps1/2, delta1/2) for w_ZY; since S^(z)(1)
#   is Server 2's release of Z, R_z and (eps2/2, delta2/2) are used.)
# ============================================================================

## ---- shared utilities -----------------------------------------------

clip_linf   <- function(v, R) pmin(pmax(v, -R), R)
clip_l2     <- function(v, R) { nv <- sqrt(sum(v^2)); if (nv > R) v * (R / nv) else v }
clip_scalar <- function(x, R) sign(x) * pmin(abs(x), R)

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

## batched, noised transcript of VECTOR data (X or Z). Mat must already be
## clipped elementwise before calling this.
private_batch_transcript <- function(Mat, m, noise_sd_per_coord) {
  Mat <- as.matrix(Mat)
  n <- nrow(Mat); d <- ncol(Mat)
  B <- floor(n / m)
  
  #print(c(n,m,B))
  if (B < 1) stop("Batch size m exceeds sample size n.")
  S <- matrix(0, nrow = B, ncol = d)
  for (b in seq_len(B)) {
    idx <- ((b - 1) * m + 1):(b * m)
    batch_mean <- colMeans(Mat[idx, , drop = FALSE])
    w <- rnorm(d, mean = 0, sd = noise_sd_per_coord)
    S[b, ] <- sqrt(m) * (batch_mean + w)
  }
  list(S = S, B = B)
}

## batched, noised transcript of a SCALAR quantity (Y, or X^T beta, or
## Z^T beta)
private_batch_transcript_scalar <- function(vec, m, noise_sd) {
  n <- length(vec)
  B <- floor(n / m)
  
  #print(c(n,m,B))
  if (B < 1) stop("Batch size m exceeds sample size n.")
  S <- numeric(B)
  for (b in seq_len(B)) {
    idx <- ((b - 1) * m + 1):(b * m)
    batch_mean <- mean(vec[idx])
    w <- rnorm(1, mean = 0, sd = noise_sd)
    S[b] <- sqrt(m) * (batch_mean + w)
  }
  list(S = S, B = B)
}

## clip-and-Gaussian-mechanism covariance estimator (Lemma B.2): rows have
## ||a||_2 <= sqrt(d) R_clip, so the Frobenius sensitivity is 2 d R_clip^2 / n;
## symmetrizing iid noise gives variance s^2 on the diagonal and s^2/2 off it
private_covariance_gd <- function(Mat, R_clip, eps, delta) {
  Mat <- as.matrix(Mat)
  n <- nrow(Mat); d <- ncol(Mat)
  Mat_c <- t(apply(Mat, 1, clip_linf, R = R_clip))
  
  Sigma_hat <- matrix(NA, d, d)
  
  for(i in 1:d){
    Sigma_hat[,i] <- colSums((Mat_c)*Mat_c[,i])/n
  }
  
  #Sigma_hat <- crossprod(Mat_c) / n
  sens <- 2 * d * R_clip^2 / n
  sigma_dp <- sens * kappafun(epsilon = eps, delta = delta)
  noise <- matrix(rnorm(d * d, sd = sigma_dp), d, d)
  noise <- (noise + t(noise)) / 2
  Sigma_hat + noise
}

## nu_hat_X,t = (2T/n) * sum_{i in block} Pi_Rxy(X_i*Y_i) + noise, i.e. the
## coordinatewise-clipped mean over that round's block only (sample splitting);
## sensitivity 2 sqrt(dX) R_xy / n_block
private_nu_X_block <- function(Xb, Yb, R_x, R_y, kappa) {
  n_block <- nrow(Xb); dX <- ncol(Xb)
  R_xy <- R_x * R_y
  XY_clipped <- clip_linf(Xb * Yb, R_xy)
  nu_raw <- colMeans(XY_clipped)
  noise_sd <- 2 * sqrt(dX) * R_xy * kappa / n_block
  nu_raw + rnorm(dX, mean = 0, sd = noise_sd)
}

## ===========================================================================
## Main routine
## ===========================================================================
#
# Y  : length-n response vector          (held at Server 1, together with X)
# X  : n x dX covariate matrix           (held at Server 1)
# Z  : n x dZ covariate matrix           (held at Server 2)
# eps1, delta1 : Server 1's DP budget
# eps2, delta2 : Server 2's DP budget
# sigma        : (assumed known/bounded) sd of the regression noise xi_i,
#                used only to set the clipping radius R_Y
# T            : number of alternating rounds (default: ceiling(log n));
#                the algorithm runs 2T half-steps total (T beta_X updates
#                interleaved with T beta_Z updates)
# eta          : step size (default: a generic value; TUNE against
#                lambda_max(Sigma))
# CX, CZ, CY   : clipping-radius constants (R_X = CX*sqrt(log n), etc.)
# C_batch      : constant multiplying the Theorem 4.2 batch-size formulas
# project_final: see caveat (6) above
#
algorithm2_dp_regression_split <- function(Y, X, Z,
                                           eps1, delta1, eps2, delta2,
                                           sigma = 1,
                                           T = NULL, eta = NULL,
                                           CX = 1, CZ = 1, CY = 1,
                                           C_batch = 1, R0, R1,
                                           project_final = TRUE,
                                           CbetaX, CbetaZ
) {
  X <- as.matrix(X); Z <- as.matrix(Z)
  n  <- length(Y)
  dX <- ncol(X)
  dZ <- ncol(Z)
  stopifnot(nrow(X) == n, nrow(Z) == n)
  
  eps1_tilde <- eps1 / sqrt(log(2 / delta1))
  eps2_tilde <- eps2 / sqrt(log(2 / delta2))
  
  kappa1  <- kappafun(epsilon = eps1,     delta = delta1)       # S^(y,x)(2)
  kappa13 <- kappafun(epsilon = eps1 / 3, delta = delta1 / 3)   # S^(x)(1), Sigma_XX, nu_X
  
  kappa2  <- kappafun(epsilon = eps2,     delta = delta2)       # S^(z)(2)
  kappa22 <- kappafun(epsilon = eps2 / 2, delta = delta2 / 2)   # S^(z)(1), Sigma_ZZ
  
  if (is.null(T))   T   <- max(1, ceiling(log(n)))
  if (is.null(eta)) eta <- 0.5   # generic default -- TUNE against lambda_max(Sigma)
  
  block_size <- floor(n / (2 * T))
  if (block_size < 1) stop("n is too small for 2*T blocks of positive size; reduce T.")
  J <- lapply(seq_len(2 * T), function(k) ((k - 1) * block_size + 1):(k * block_size))
  
  ## clipping radii (Theorem 4.2)
  RX <- R0 #quantile(abs(X), 0.9) #CX * sqrt(log(n))
  RZ <- R0 #quantile(abs(Z), 0.9) #CZ * sqrt(log(n))
  RY <- R0 #quantile(abs(Y), 0.9) #CY * sigma * sqrt(log(n))
  
  ## batch sizes (Theorem 4.2)
  mZY <- min(max(1, ceiling(
    C_batch * log(n) * sqrt(dZ * log(2 / delta1) * log(2 / delta2)) / (eps1 * eps2)
  )), block_size)
  mXZ <- min(max(1, ceiling(
    C_batch * log(n) * sqrt(dX * log(2 / delta1) * log(2 / delta2)) / (eps1 * eps2)
  )), block_size)
  
  #print(c(mXZ,block_size))
  
  ## noise sd's for each transcript type, reused every round (see caveats 2-3)
  sd_x1 <- 2 * sqrt(dX) * RX * kappa13 / (mXZ)  # S^(x)(1)_t
  sd_z2 <- 2 * sqrt(dZ) * RZ * kappa22 / (mZY)  # S^(z)(1)_t in eq. (16)
  R_xbeta <- R1 #RX #* sqrt(dX)
  R_zbeta <- R1 #RZ #* sqrt(dZ)
  sd_yx <- 2 * (RY + R_xbeta) * kappa1 / (mZY)   # S^(y,x)(2)_t(betaX), scalar
  sd_z3 <- 2 * R_zbeta * kappa2 / (mXZ)          # S^(z)(2)_t(betaZ), scalar
  
  ## clip raw data before any aggregation
  X_c <- t(apply(X, 1, clip_linf, R = RX)); if (dX == 1) X_c <- matrix(X_c, ncol = 1)
  Z_c <- t(apply(Z, 1, clip_linf, R = RZ)); if (dZ == 1) Z_c <- matrix(Z_c, ncol = 1)
  Y_c <- clip_scalar(Y, RY)
  
  betaX <- rep(0, dX)
  betaZ <- rep(0, dZ)
  betaX_path <- matrix(NA_real_, nrow = T, ncol = dX)
  betaZ_path <- matrix(NA_real_, nrow = T, ncol = dZ)
  
  k <- 1   # tracks completed full rounds, for the path matrices only
  for (t in seq_len(2 * T)) {
    blk <- J[[t]]
    Xb <- X_c[blk, , drop = FALSE]
    Zb <- Z_c[blk, , drop = FALSE]
    Yb <- Y_c[blk]
    
    if (t %% 2 == 1) {
      ## ---------------- odd round: update beta_X ----------------------
      betaX_prev <- betaX   # even block must use the preceding public betaX
      
      Sigma_hat_XX_t <- private_covariance_gd(Mat = Xb, R_clip = RX, eps = eps1/3, delta = delta1/3)
      nu_hat_X_t     <- private_nu_X_block(Xb, Yb, RX, RY, kappa13)
      
      Sx1 <- private_batch_transcript(Xb, mXZ, sd_x1)                 # S^(x)(1)_t
      z_proj <- as.numeric(Zb %*% betaZ)
      
      #R_zbeta <- R0 #quantile(abs(z_proj), 0.9)
      
      z_proj <- clip_scalar(z_proj, R_zbeta)
      
      Sz3 <- private_batch_transcript_scalar(z_proj, mXZ, sd_z3)      # S^(z)(2)_t(betaZ)
      stopifnot(Sx1$B == Sz3$B)
      
      cross_XZ <- colMeans(Sx1$S * matrix(Sz3$S, nrow = Sx1$B, ncol = dX))
      
      betaX <- betaX - eta * (as.numeric(Sigma_hat_XX_t %*% betaX) + cross_XZ - nu_hat_X_t)
      
      betaX <- clip_l2(betaX, CbetaX)
      
    } else {
      ## ---------------- even round: update beta_Z ----------------------
      Sigma_hat_ZZ_t <- private_covariance_gd(Zb, RZ, eps2/2, delta2/2)
      
      x_proj <- as.numeric(Xb %*% betaX_prev)
      
      #R_xbeta <- R0 #quantile(abs(x_proj), 0.9)
      
      x_proj <- clip_scalar(x_proj, R_xbeta)
      
      # single release of the residual batch means (not two separate releases)
      Syx2 <- private_batch_transcript_scalar(Yb - x_proj, mZY, sd_yx) # S^(y,x)(2)_t
      
      Sz2 <- private_batch_transcript(Zb, mZY, sd_z2)                 # S^(z)(1)_t
      stopifnot(Syx2$B == Sz2$B)
      
      cross_ZY <- colMeans(matrix(Syx2$S, nrow = Sz2$B, ncol = dZ) * Sz2$S)
      
      betaZ <- betaZ - eta * (as.numeric(Sigma_hat_ZZ_t %*% betaZ) - cross_ZY)
      
      betaZ <- clip_l2(betaZ, CbetaZ)
      
      betaX_path[k, ] <- betaX
      betaZ_path[k, ] <- betaZ
      k <- k + 1
    }
  }
  
  #if (project_final) {
  #  betaX <- clip_l2(betaX, 1)
  #  betaZ <- clip_l2(betaZ, 1)
  #}
  
  list(
    betaX_hat = betaX, betaZ_hat = betaZ,
    betaX_path = betaX_path, betaZ_path = betaZ_path,
    T = T, eta = eta, block_size = block_size,
    mZY = mZY, mXZ = mXZ, RX = RX, RZ = RZ, RY = RY
  )
}

## ===========================================================================
## Demo / sanity check against OLS on synthetic data
## ===========================================================================
if (sys.nframe() == 0) {
  set.seed(1)
  
  n  <- 20000
  dX <- 30
  dZ <- 30
  betaX_true <- rep(c(0.5, -0.3, 0.2), dX/3)
  betaZ_true <- rep(c(0.4, 0.1, -0.2), dZ/3)
  
  betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
  betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))
  
  sigma_true <- .7
  
  X <- matrix(rnorm(n * dX), n, dX)
  Z <- matrix(rnorm(n * dZ), n, dZ)   # independent of X for this sanity check
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_true))
  
  fit <- algorithm2_dp_regression_split(
    Y, X, Z,
    eps1 = .3, delta1 = 1e-5,
    eps2 = .3, delta2 = 1e-5,
    sigma = sigma_true,
    T = 10, eta = 0.5, R0 =1.2, R1 =1.2,
    CbetaX = 1, CbetaZ = 1
  )
  
  ols <- lm(Y ~ X + Z - 1)
  
  cat("True beta_X:  ", round(betaX_true, 3), "\n")
  cat("DP estimate:  ", round(fit$betaX_hat, 3), "\n")
  cat("OLS estimate: ", round(coef(ols)[1:dX], 3), "\n\n")
  
  cat("True beta_Z:  ", round(betaZ_true, 3), "\n")
  cat("DP estimate:  ", round(fit$betaZ_hat, 3), "\n")
  cat("OLS estimate: ", round(coef(ols)[(dX + 1):(dX + dZ)], 3), "\n\n")
  
  cat("T =", fit$T, ", eta =", fit$eta,
      ", block size =", fit$block_size, "(uses", fit$block_size * 2 * fit$T, "of", n, "samples)\n")
  cat("mZY =", fit$mZY, ", mXZ =", fit$mXZ, "\n")
  
  cat("\nbeta_X convergence across rounds (L2 error to truth):\n")
  print(round(sqrt(rowSums(sweep(fit$betaX_path, 2, betaX_true)^2)), 3))
  cat("\nbeta_Z convergence across rounds (L2 error to truth):\n")
  print(round(sqrt(rowSums(sweep(fit$betaZ_path, 2, betaZ_true)^2)), 3))
}