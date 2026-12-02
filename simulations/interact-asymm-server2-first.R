  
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
  ##               Server 2 (Z) speaks first in every round
  ## ===========================================================================
  #
  # Intended regime: eps1_tilde^2 <= eps2_tilde^2 / dZ  (tighter privacy at Server 1)
  #
  # Y  : length-n response vector          (held at Server 1, together with X)
  # X  : n x dX covariate matrix           (held at Server 1)
  # Z  : n x dZ covariate matrix           (held at Server 2)
  # eps2, delta2 : Server 2's DP budget  -- split 3 ways: (eps2/3, delta2/3) per release
  # eps1, delta1 : Server 1's DP budget  -- split 2 ways: (eps1/2, delta1/2) per release
  # T            : number of iterations = number of blocks (default: ceiling(log n))
  # eta          : step size (default: generic placeholder; TUNE THIS)
  # CbetaX, CbetaZ : projection radii (C_p) for the X- and Z-blocks
  #
  # Clipping radii (mirror image of the Server-1-first version, a2 = log(2/delta2)/eps2^2):
  #   Rz           : raw z coordinates z~_i and scalar projection z'b_Z, v~_Z
  #   Rz_z         : local Z-gradient (z'b_Z) z
  #   Rx_y_z_cross : cross Z-gradient (x'b_X - y) z~        ~ l^{3/2} sqrt(1 v dZ a2)
  #   Rx_y_z       : X-gradient (x'b_X - y + v~_Z) x         ~ l^{3/2} sqrt(1 v a2)
  # The paper writes a single R_{x,(y),(z)} for both of the last two (steps 14-17).
  # They are separate parameters here because z~_i is sqrt(dZ) times noisier than
  # v~_{Z,i}; pass the same value to both to recover the single-radius version.
  # As in the alternating-order code, the log n factors are replaced by R0; by
  # default Rx_y_z and Rx_y_z_cross are R0 times the coordinate sd of v~_{Z,i} and
  # z~_i (signal + privacy noise), matching the sqrt(a2) / sqrt(dZ a2) scaling.
  #
  dp_regression_asym_server2_first <- function(Y, X, Z,
                                               eps1, delta1, eps2, delta2,
                                               T = NULL, eta = NULL,
                                               CbetaX, CbetaZ, R0,
                                               Rx_y_z_cross = NULL) {
    X <- as.matrix(X); Z <- as.matrix(Z)
    n  <- length(Y)
    dX <- ncol(X)
    dZ <- ncol(Z)
    stopifnot(nrow(X) == n, nrow(Z) == n)
    
    Rz = R0 
    Rz_z = R0
    Rx_y_z = R0 
    
    eps1_tilde <- eps1 / sqrt(log(2 / delta1))
    eps2_tilde <- eps2 / sqrt(log(2 / delta2))
    if (eps1_tilde^2 > eps2_tilde^2 / dZ)
      warning("eps1_tilde^2 > eps2_tilde^2 / dZ: this procedure is designed for tighter privacy at Server 1.")
    
    kappa2 <- kappafun(epsilon = eps2 / 3, delta = delta2 / 3)   # Server 2: 3 releases per round
    kappa1 <- kappafun(epsilon = eps1 / 2, delta = delta1 / 2)   # Server 1: 2 releases per round
    
    if (is.null(T))   T   <- max(1, ceiling(log(n)))
    if (is.null(eta)) eta <- 0.5
    
    block_size <- floor(n / T)
    if (block_size < 1) stop("n is too small for T blocks of positive size; reduce T.")
    used_n <- T * block_size
    J <- lapply(seq_len(T), function(k) ((k - 1) * block_size + 1):(k * block_size))
    
    ## per-coordinate noise sd of Server 2's row-level messages
    sd_ztilde <- sqrt(4 * dZ) * Rz * kappa2    # z~_i     = Pi_Rz(z_i) + w_{Z,i}
    sd_vz     <- sqrt(4) * Rz * kappa2         # v~_{Z,i} = Pi_Rz(z_i'b_Z) + w_{Z,i}
    
    if (is.null(Rx_y_z))       Rx_y_z       <- R0 * sqrt(1 + sd_vz^2)
    if (is.null(Rx_y_z_cross)) Rx_y_z_cross <- R0 * sqrt(1 + sd_ztilde^2)
    
    betaX <- rep(0, dX)
    betaZ <- rep(0, dZ)
    
    betaX_path <- matrix(NA_real_, nrow = T, ncol = dX)
    betaZ_path <- matrix(NA_real_, nrow = T, ncol = dZ)
    
    for (t in 0:(T - 1)) {
      
      blk <- J[[t + 1]]
      Xb  <- X[blk, , drop = FALSE]
      Zb  <- Z[blk, , drop = FALSE]
      Yb  <- Y[blk]
      
      ## ---------------- k odd -- Server 2 speaks (steps 6-11) ---------------
      zb <- as.numeric(Zb %*% betaZ)
      
      # step 9: local Z step  b_{Z,t+0.5}
      grad_Z <- clip_scalar(Zb * zb, Rz_z)
      wZ1_sd <- eta * Rz_z * kappa2 * sqrt(4 * dZ) / (n / T)
      wZ1    <- rnorm(dZ, mean = 0, sd = wZ1_sd)
      bZ_half <- betaZ - (eta * T / n) * colSums(grad_Z) + wZ1
      
      # step 10: private scalar projections v~_{Z,i} and private vectors z~_i
      # (paper writes Pi_{R_x}(z_i); R_z is the radius for z's coordinates)
      vZ     <- clip_scalar(zb, Rz) +
        rnorm(length(blk), mean = 0, sd = sd_vz)
      Ztilde <- clip_scalar(Zb, Rz) +
        matrix(rnorm(length(blk) * dZ, mean = 0, sd = sd_ztilde), length(blk), dZ)
      
      # step 11: publish bZ_half, {(Ztilde_i, vZ_i) : i in J_{t+1}}
      
      ## ---------------- k even -- Server 1 responds (steps 14-18) -----------
      resid_X <- as.numeric(Xb %*% betaX) - Yb
      
      #Rx_y_z_cross <- quantile(abs(Ztilde * resid_X),0.9)
      
      #print(Rx_y_z_cross)
      
      # step 16: cross Z step, using the private z~_i
      grad_Z2 <- clip_scalar(Ztilde * resid_X, Rx_y_z_cross)
      wZ2_sd  <- eta * Rx_y_z_cross * kappa1 * sqrt(4 * dZ) / (n / T)
      wZ2     <- rnorm(dZ, mean = 0, sd = wZ2_sd)
      bZ_new  <- bZ_half - (eta * T / n) * colSums(grad_Z2) + wZ2
      
      # step 17: full X step, using the private projections v~_{Z,i}
      grad_X <- clip_scalar(Xb * (resid_X + vZ), Rx_y_z)
      wX_sd  <- eta * Rx_y_z * kappa1 * sqrt(4 * dX) / (n / T)
      wX     <- rnorm(dX, mean = 0, sd = wX_sd)
      bX_new <- betaX - (eta * T / n) * colSums(grad_X) + wX
      
      # step 18: project and broadcast (post-processing of Server 1's noisy b's)
      betaX <- clip_l2(bX_new, CbetaX)
      betaZ <- clip_l2(bZ_new, CbetaZ)
      
      betaX_path[t + 1, ] <- betaX
      betaZ_path[t + 1, ] <- betaZ
    }
    
    list(
      betaX_hat = betaX, betaZ_hat = betaZ,
      betaX_path = betaX_path, betaZ_path = betaZ_path,
      T = T, eta = eta, used_n = used_n, block_size = block_size,
      Rz = Rz, Rz_z = Rz_z, Rx_y_z = Rx_y_z, Rx_y_z_cross = Rx_y_z_cross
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
    dX <- 58
    dZ <- 2
    betaX_true <- c(rep(c(0.5, -0.5, 0.5), (dX-1)/3),0.5)
    betaZ_true <- rep(1,2)#rep(c(0.5, 0.5, -0.5), dZ/3)
    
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
    
    ## tight budget at Server 1, generous at Server 2
    fit <- dp_regression_asym_server2_first(
      Y, X, Z,
      eps1 = 1, delta1 = 1e-4,
      eps2 = 4, delta2 = 1e-4,
      T = 5, eta = .7, R0 = 1.3, Rx_y_z_cross = 27,
      CbetaX = sqrt(sum(betaX_true^2)),
      CbetaZ = sqrt(sum(betaZ_true^2))
    )
    report(fit, "Server 2 speaks first")
  }
