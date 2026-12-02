# ============================================================================
# Parallel One-Step Moment Estimator: Non-interactive Linear Regression
# in Two Servers (Vertically Federated Linear Regression, Appendix D.3.1)
#
# Model: Y_i = X_i^T beta_X + Z_i^T beta_Z + xi_i
#   Server 1 holds (Y, X), Server 2 holds Z.
#
# PRIVACY ACCOUNTING (Appendix D.1 / D.3.1):
#   Every query uses the analytic Gaussian mechanism: the per-coordinate noise
#   sd is (replacement L2 sensitivity) * kappa(eps', delta'), with kappa the
#   analytic multiplier solving
#       delta = Phi(1/(2k) - eps k) - e^eps Phi(-1/(2k) - eps k).
#   All releases of a server read the same n rows, so they compose:
#     Server 1: 4 releases, each at (eps1/4, delta1/4)
#               S^(y), S^(x), Sigma_hat_XX, nu_hat_X
#     Server 2: 3 releases, each at (eps2/3, delta2/3)
#               S^(z)(1), S^(z)(2), Sigma_hat_ZZ
#   Within a batch transcript the batches are disjoint (parallel composition).
#   Sensitivities (one row replaced):
#     batch mean, scalar clipped at R          : 2 R / m
#     batch mean, coordinatewise clip at R, dim p : 2 R sqrt(p) / m
#     nu_hat_X, coordinatewise clip at R_xy      : 2 R_xy sqrt(dX) / n
#     covariance, radial clip at rho = sqrt(p) R : 2 rho^2 / n   (Frobenius)
#   Clipping radii and batch sizes are public (no data-dependent tuning).
# ============================================================================

## ---- small utilities -------------------------------------------------

# elementwise (L-infinity) clipping of a vector to [-R, R]
clip_linf <- function(v, R) pmin(pmax(v, -R), R)

# L2-norm clipping of a vector to radius R
clip_l2 <- function(v, R) {
  nv <- sqrt(sum(v^2))
  if (nv > R) v * (R / nv) else v
}

# sign(x) * min(|x|, R) clipping for a scalar
clip_scalar <- function(x, R) sign(x) * pmin(abs(x), R)

# analytic Gaussian multiplier kappa(epsilon, delta):
# noise sd = kappa * (L2 sensitivity) gives exactly (epsilon, delta)-DP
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

## ---- private batch-mean transcript (used for S^(y), S^(x), S^(z)(1), S^(z)(2)) ----
#
# Mat: n x d matrix of (already clipped) data
# m  : batch size
# noise_sd_per_coord: sd of the iid Gaussian noise added to each coordinate
#                      of each batch mean (this is the w in (75)/(76))
#
# Returns S, a B x d matrix whose j-th row is sqrt(m) * (batch_mean_j + w_j),
# matching the definition in the paper. The last n - B*m rows are ignored.
private_batch_transcript <- function(Mat, m, noise_sd_per_coord) {
  Mat <- as.matrix(Mat)
  n <- nrow(Mat); d <- ncol(Mat)
  B <- floor(n / m)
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

## ---- private covariance estimator for Sigma_hat_XX / Sigma_hat_ZZ ----
#
# Local covariance query: clip each row radially at rho = sqrt(d) * R_clip,
# form (1/n) sum_i a_i a_i^T, and add isotropic Gaussian noise in the
# Frobenius geometry of symmetric matrices. Replacing one row moves the mean
# by at most 2 rho^2 / n in Frobenius norm, so each Frobenius-orthonormal
# coordinate gets sd s = (2 rho^2 / n) * kappa: diagonal entries have
# variance s^2, off-diagonal entries s^2 / 2 (upper triangle, reflected).
private_covariance <- function(Mat, R_clip, kappa) {
  Mat <- as.matrix(Mat)
  n <- nrow(Mat); d <- ncol(Mat)
  rho <- sqrt(d) * R_clip
  Mat_c <- t(apply(Mat, 1, clip_l2, R = rho))
  if (d == 1) Mat_c <- matrix(Mat_c, ncol = 1)
  Sigma_hat <- crossprod(Mat_c) / n          # (1/n) sum_i a_i a_i^T
  s <- (2 * rho^2 / n) * kappa
  noise <- matrix(0, d, d)
  up <- upper.tri(noise)
  noise[up] <- rnorm(sum(up), mean = 0, sd = s / sqrt(2))
  noise <- noise + t(noise)                  # reflect off-diagonal noise
  diag(noise) <- rnorm(d, mean = 0, sd = s)
  Sigma_hat + noise
}

## ---- private mean estimator for nu_hat_X = E[XY] (Server 1, uses full data) ----
#
# Each product X_j Y_j is clipped coordinatewise at R_xy, so its Euclidean
# norm is at most sqrt(dX) R_xy and the mean has sensitivity 2 sqrt(dX) R_xy / n.
private_nu_X <- function(X, Y, R_xy, kappa) {
  X <- as.matrix(X)
  n <- nrow(X); dX <- ncol(X)
  XY_clipped <- clip_linf(X * Y, R_xy)       # coordinatewise, row-by-row
  nu_raw <- colMeans(XY_clipped)
  noise_sd <- 2 * sqrt(dX) * R_xy * kappa / n
  nu_raw + rnorm(dX, mean = 0, sd = noise_sd)
}

## ---- projection onto B_XZ = {||beta_X||_2 <= 1} x {||beta_Z||_2 <= 1} ----
project_BXZ <- function(betaX, betaZ, C1, C2) {
  list(betaX = clip_l2(betaX, C1), betaZ = clip_l2(betaZ, C2))
}

## ===========================================================================
## Main routine: parallel one-step moment estimator
## ===========================================================================
#
# Y  : length-n response vector          (held at Server 1, together with X)
# X  : n x dX covariate matrix           (held at Server 1)
# Z  : n x dZ covariate matrix           (held at Server 2)
# eps1, delta1 : Server 1's DP budget  -- split 4 ways: (eps1/4, delta1/4) per release
# eps2, delta2 : Server 2's DP budget  -- split 3 ways: (eps2/3, delta2/3) per release
# sigma        : (assumed known/bounded) sd of the regression noise xi_i
#                (not used by the public tuning below; kept for compatibility)
# RX, RZ, RY   : coordinatewise clipping radii for X, Z and Y
#                (default sqrt(log n), Appendix D.1 with multiplier 1)
# RXY          : coordinatewise clipping radius for the products X*Y
#                (default log n)
#                The radii MUST be public: fixed in advance or derived from
#                public information only, never from the data (e.g. not sd(Y)
#                or sample quantiles), otherwise the privacy guarantee fails.
#                The covariance queries clip radially at sqrt(dX)*RX and
#                sqrt(dZ)*RZ.
# C_batch      : constant multiplying the batch-size formulas
#
dp_regression_one_step <- function(Y, X, Z,
                                   eps1, delta1, eps2, delta2,
                                   sigma = 1,
                                   R0  = sqrt(log(length(Y))),
                                   C_batch = 1, CbetaX, CbetaZ) {
  
  RX  = R0
  RZ  = R0
  RY  = R0
  RXY = R0
  
  X <- as.matrix(X); Z <- as.matrix(Z)
  n  <- length(Y)
  dX <- ncol(X)
  dZ <- ncol(Z)
  stopifnot(nrow(X) == n, nrow(Z) == n)
  
  ## clipping bounds: public inputs (defaults follow Appendix D.1)
  for (R in list(RX, RZ, RY, RXY))
    if (!is.numeric(R) || length(R) != 1 || !is.finite(R) || R <= 0)
      stop("Clipping radii RX, RZ, RY, RXY must be positive finite scalars.")
  ell <- log(n)                              # used in the batch-size formula
  
  ## per-release budgets and analytic Gaussian multipliers
  e1 <- eps1 / 4; d1 <- delta1 / 4           # Server 1: 4 releases
  e2 <- eps2 / 3; d2 <- delta2 / 3           # Server 2: 3 releases
  kappa1 <- kappafun(epsilon = e1, delta = d1)
  kappa2 <- kappafun(epsilon = e2, delta = d2)
  
  ## batch sizes at the allocated budgets:
  ## m = min{ n, max(1, ceil( ell * sqrt(p * log(2/d1)/e1^2 * log(2/d2)/e2^2) )) }
  ## with p = dZ for nu_Z and p = dX*dZ for Sigma_XZ
  a1 <- log(2 / d1) / e1^2
  a2 <- log(2 / d2) / e2^2
  mZY <- min(n, max(1, ceiling(C_batch * ell * sqrt(dZ * a1 * a2))))
  mXZ <- min(n, max(1, ceiling(C_batch * ell * sqrt(dX * dZ * a1 * a2))))
  
  ## clip raw data coordinatewise before batch averaging
  X_c <- t(apply(X, 1, clip_linf, R = RX))
  Z_c <- t(apply(Z, 1, clip_linf, R = RZ))
  Y_c <- clip_scalar(Y, RY)
  if (dX == 1) X_c <- matrix(X_c, ncol = 1)
  if (dZ == 1) Z_c <- matrix(Z_c, ncol = 1)
  
  ## ---------------- Server 1's transcript: 4 x (eps1/4, delta1/4) ----------------
  # S^(y): batches of size mZY from Y, noise var 4*RY^2*kappa1^2/mZY^2
  sd_y <- 2 * RY * kappa1 / mZY
  S_y  <- private_batch_transcript(matrix(Y_c, ncol = 1), mZY, sd_y)
  
  # S^(x): batches of size mXZ from X, per-coord noise var 4*dX*RX^2*kappa1^2/mXZ^2
  sd_x <- 2 * sqrt(dX) * RX * kappa1 / mXZ
  S_x  <- private_batch_transcript(X_c, mXZ, sd_x)
  
  # Sigma_hat_XX: radial clip at sqrt(dX)*RX, Frobenius sd (2*dX*RX^2/n)*kappa1
  Sigma_hat_XX <- private_covariance(X, RX, kappa1)
  
  # nu_hat_X: coordinatewise clip of X*Y at RXY, noise var 4*dX*RXY^2*kappa1^2/n^2
  nu_hat_X     <- private_nu_X(X, Y, RXY, kappa1)
  
  ## ---------------- Server 2's transcript: 3 x (eps2/3, delta2/3) ----------------
  # S^(z)(1): batches of size mZY from Z, per-coord noise var 4*dZ*RZ^2*kappa2^2/mZY^2
  sd_z1 <- 2 * sqrt(dZ) * RZ * kappa2 / mZY
  S_z1  <- private_batch_transcript(Z_c, mZY, sd_z1)
  
  # S^(z)(2): batches of size mXZ from Z, per-coord noise var 4*dZ*RZ^2*kappa2^2/mXZ^2
  # (same rows as S^(z)(1) under a different batching -> composed, not parallel)
  sd_z2 <- 2 * sqrt(dZ) * RZ * kappa2 / mXZ
  S_z2  <- private_batch_transcript(Z_c, mXZ, sd_z2)
  
  # Sigma_hat_ZZ: radial clip at sqrt(dZ)*RZ, Frobenius sd (2*dZ*RZ^2/n)*kappa2
  Sigma_hat_ZZ <- private_covariance(Z, RZ, kappa2)
  
  ## ---------------- combine into moment estimates (post-processing) ----------------
  # nu_hat_Z = (1/B_zy) sum_j (S_z1)_j * (S_y)_j   [(S_y)_j is scalar]
  Bzy <- S_y$B
  stopifnot(S_z1$B == Bzy)
  nu_hat_Z <- colMeans(S_z1$S * matrix(S_y$S[, 1], nrow = Bzy, ncol = dZ))
  
  # Sigma_hat_XZ = (1/B_xz) sum_j (S_x)_j (S_z2)_j^T
  Bxz <- S_x$B
  stopifnot(S_z2$B == Bxz)
  Sigma_hat_XZ <- matrix(0, dX, dZ)
  for (j in seq_len(Bxz)) {
    Sigma_hat_XZ <- Sigma_hat_XZ + outer(S_x$S[j, ], S_z2$S[j, ])
  }
  Sigma_hat_XZ <- Sigma_hat_XZ / Bxz
  
  ## ---------------- assemble and solve ----------------
  Sigma_hat <- rbind(
    cbind(Sigma_hat_XX, Sigma_hat_XZ),
    cbind(t(Sigma_hat_XZ), Sigma_hat_ZZ)
  )
  nu_hat <- c(nu_hat_X, nu_hat_Z)
  
  # solve() may fail if Sigma_hat is (numerically) singular / not PD due to
  # noise; fall back to a pseudo-inverse via MASS::ginv in that case.
  beta_hat <- tryCatch(
    solve(Sigma_hat, nu_hat),
    error = function(e) {
      if (!requireNamespace("MASS", quietly = TRUE)) stop(e)
      MASS::ginv(Sigma_hat) %*% nu_hat
    }
  )
  beta_hat <- as.numeric(beta_hat)
  
  betaX_hat <- beta_hat[1:dX]
  betaZ_hat <- beta_hat[(dX + 1):(dX + dZ)]
  
  proj <- project_BXZ(betaX_hat, betaZ_hat, CbetaX, CbetaZ)
  
  list(
    betaX_hat = proj$betaX,
    betaZ_hat = proj$betaZ,
    beta_hat_raw = beta_hat,       # pre-projection
    Sigma_hat_XX = Sigma_hat_XX,
    Sigma_hat_ZZ = Sigma_hat_ZZ,
    Sigma_hat_XZ = Sigma_hat_XZ,
    nu_hat_X = nu_hat_X,
    nu_hat_Z = nu_hat_Z,
    mZY = mZY, mXZ = mXZ,
    RX = RX, RZ = RZ, RY = RY, RXY = RXY,
    kappa1 = kappa1, kappa2 = kappa2
  )
}

## ===========================================================================
## Demo / sanity check against OLS on synthetic data
## ===========================================================================
if (sys.nframe() == 0) {   # only runs when script is Rscript'd directly
  set.seed(1)
  
  n  <- 80000
  dX <- 3
  dZ <- 3
  betaX_true <- 2*rep(c(0.5, -0.3, 0.2),dX/3)
  betaZ_true <- 2*rep(c(0.4, 0.1, -0.2),dZ/3)
  sigma_true <- 1
  
  Sigma_true <- diag(dX + dZ)   # independent covariates for this sanity check
  L <- chol(Sigma_true)
  W <- matrix(rnorm(n * (dX + dZ)), n, dX + dZ) %*% L
  X <- W[, 1:dX]
  Z <- W[, (dX + 1):(dX + dZ)]
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_true))
  
  fit <- dp_regression_one_step(
    Y, X, Z,
    eps1 = 1, delta1 = 1e-5,
    eps2 = 1, delta2 = 1e-5,
    sigma = sigma_true,
    CbetaX = sqrt(sum(betaX_true^2)), 
    CbetaZ = sqrt(sum(betaZ_true^2))
  )
  
  ols <- lm(Y ~ X + Z - 1)
  
  cat("True beta_X:      ", round(betaX_true, 3), "\n")
  cat("DP estimate:       ", round(fit$betaX_hat, 3), "\n")
  cat("OLS estimate:       ", round(coef(ols)[1:dX], 3), "\n\n")
  
  cat("True beta_Z:      ", round(betaZ_true, 3), "\n")
  cat("DP estimate:       ", round(fit$betaZ_hat, 3), "\n")
  cat("OLS estimate:       ", round(coef(ols)[(dX + 1):(dX + dZ)], 3), "\n\n")
  
  cat("Batch sizes: mZY =", fit$mZY, ", mXZ =", fit$mXZ, "\n")
  cat("Clip radii:  RX =", round(fit$RX, 2), ", RZ =", round(fit$RZ, 2),
      ", RY =", round(fit$RY, 2), ", RXY =", round(fit$RXY, 2), "\n")
  cat("kappa:       kappa1 =", round(fit$kappa1, 3),
      ", kappa2 =", round(fit$kappa2, 3), "\n")
}