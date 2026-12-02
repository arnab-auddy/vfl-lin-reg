# ============================================================================
# Algorithm 5: Local Linear Regression in Two Servers
#
# Model: Y_i = X_i^T beta_X + Z_i^T beta_Z + xi_i
#   Server 1 holds (Y, X), Server 2 holds Z. Communication is NON-interactive
#   within each round (both servers release a message computed only from
#   their own fresh block plus the past transcript, never seeing each
#   other's current-round message before speaking) -- but the algorithm
#   runs for T rounds, alternating which coefficient block gets updated.
#   This is the "iterative moment matching" alternative to Algorithm 1's
#   one-shot estimator, meant to close the extra dX*dZ/(n*eps^2) gap that
#   Algorithm 1 pays for jointly estimating the whole cross-covariance
#   matrix Sigma_XZ instead of only the two linear forms it actually needs
#   (Sigma_XZ*beta_Z and Sigma_XZ^T*beta_X).
#

## ---- shared utilities -----------------------------------------------

clip_linf   <- function(v, R) pmin(pmax(v, -R), R)
clip_l2     <- function(v, R) { nv <- sqrt(sum(v^2)); if (nv > R) v * (R / nv) else v }
clip_scalar <- function(x, R) sign(x) * pmin(abs(x), R)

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


## clip-and-Gaussian-mechanism covariance estimator (same construction used
## for Sigma_hat_XX / Sigma_hat_ZZ in the Algorithm 1 script; the paper
## doesn't specify this mechanism there either -- see that script's header)
private_covariance <- function(Mat, R_clip, eps, delta) {
  Mat <- as.matrix(Mat)
  n <- nrow(Mat); d <- ncol(Mat)
  Mat_c <- t(apply(Mat, 1, clip_linf, R = R_clip))
  Sigma_hat <- crossprod(Mat_c) / n
  sens <- 2 * d * R_clip^2 / n
  sigma_dp <- sens * sqrt(2 * log(1.25 / delta)) / eps
  noise <- matrix(rnorm(d * d, sd = sigma_dp), d, d)
  noise <- (noise + t(noise)) / 2
  Sigma_hat + noise
}

## nu_hat_X,t = (2T/n_block) * sum_{i in block} clip(X_i*Y_i) + noise, which
## for a full block reduces to the clipped mean -- computed fresh each
## round from that round's block only (sample splitting)
private_nu_X_block <- function(Xb, Yb, R_x, R_y, eps1_tilde) {
  n_block <- nrow(Xb); dX <- ncol(Xb)
  R_xy <- R_x * R_y
  XY_clipped <- t(sapply(seq_len(n_block), function(i) clip_l2(Xb[i, ] * Yb[i], R_xy)))
  if (dX == 1) XY_clipped <- matrix(XY_clipped, ncol = 1)
  nu_raw <- colMeans(XY_clipped)
  noise_sd <- dX * R_xy / (n_block * eps1_tilde)
  nu_raw + rnorm(dX, mean = 0, sd = noise_sd)
}

## ===========================================================================
## Main routine: Algorithm 2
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
algorithm5_dp_regression <- function(Y, X, Z,
                                           eps1, delta1, eps2, delta2,
                                           sigma = 1,
                                           T = NULL, eta = NULL,
                                           CX = 1, CZ = 1, CY = 1,
                                           C_batch = 1,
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
  
  
  ## clipping radii (Theorem 4.2)
  RX <- quantile(abs(X), 0.9) #CX * sqrt(log(n))
  RZ <- quantile(abs(Z), 0.9) #CZ * sqrt(log(n))
  RY <- quantile(abs(Y), 0.9) #CY * sigma * sqrt(log(n))
  
  
  
  ## noise sd's for each transcript type, reused every round (see caveats 2-3)
  sd_x <- sqrt(2 * dX) * RX * sqrt(log(1 / delta1)) / (eps1/sqrt(2))   # S^(x)(1)_t
  sd_z <- sqrt(2 * dZ) * RZ * sqrt(log(1 / delta2)) / (eps2)   # S^(z)(2)_t
  sd_y <- sqrt(2)      * RY * sqrt(log(1 / delta1)) / (eps1/sqrt(2))   # S^(y)(2)_t (scalar)
  
  ## clip raw data before any aggregation
  X_c <- t(apply(X, 1, clip_linf, R = RX)); if (dX == 1) X_c <- matrix(X_c, ncol = 1)
  Z_c <- t(apply(Z, 1, clip_linf, R = RZ)); if (dZ == 1) Z_c <- matrix(Z_c, ncol = 1)
  Y_c <- clip_scalar(Y, RY)
  
  X_l <- X_c + matrix(rnorm(length(X_c)), nrow(X_c), ncol(X_c)) * sd_x 
  Z_l <- Z_c + matrix(rnorm(length(Z_c)), nrow(Z_c), ncol(Z_c)) * sd_z
  
  Y_l <- Y_c + rnorm(length(Y_c)) * sd_y
  
  beta_hat <- coef(lm(Y_l ~ X_l + Z_l-1))
  
  
  list(
    betaX_hat = beta_hat[1:dX] , betaZ_hat = beta_hat[(dX+1):(dX+dZ)] ,
    mZY = mZY, mXZ = mXZ, RX = RX, RZ = RZ, RY = RY
  )
}

## ===========================================================================
## Demo / sanity check against OLS on synthetic data
## ===========================================================================
if (sys.nframe() == 0) {
  set.seed(1)
  
  n  <- 200000
  #dX <- 21
  #dZ <- 21
  #betaX_true <- c(0.5, -0.3, 0.2)
  #betaZ_true <- c(0.4, 0.1, -0.2)
  
  #betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
  #betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))
  
  dX <- 4
  dZ <- 4
  betaX_true <- rep(c(1,-1,1,-1), dX/4)
  betaZ_true <- rep(c(1,1, -1,-1), dZ/4)
  
  betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
  betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))
  
  sigma_true <- .7
  
  X <- matrix(rnorm(n * dX), n, dX)
  Z <- matrix(rnorm(n * dZ), n, dZ)   # independent of X for this sanity check
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_true))
  
  fit <- algorithm5_dp_regression(
    Y, X, Z,
    eps1 = 100, delta1 = 1e-5,
    eps2 = 100, delta2 = 1e-5,
    sigma = sigma_true,
    T = 10, eta = 0.5,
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
 }