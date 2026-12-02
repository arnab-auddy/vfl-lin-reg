# ============================================================================
# Compare Algorithm 1 (non-interactive, NI) vs Algorithm 3 (interactive, INT)
# on the three settings discussed: symmetric-eps phase transition, dimension
# asymmetry at fixed eps, and mild asymmetric eps within Algorithm 3's valid
# regime. See the two algorithm scripts for their own caveats (clipping
# radii, unspecified covariance mechanism, etc.) -- those all still apply
# here since this just calls into them.
# ============================================================================

#source("interact-symm.R")
#source("non-int-gd-nonsplit.R")
source("interact-symm-split.R")
source("non-int-gd-split.R")

make_beta <- function(d, target_norm = 1) {
  v <- rnorm(d) #rep(c(1, -1), length.out = d)
  v / sqrt(sum(v^2)) * target_norm
}

rho <- 0.25

## one replication: same data, both algorithms, return both estimation errors
run_once <- function(n, dX, dZ, betaX_true, betaZ_true,
                     eps1, delta1, eps2, delta2, sigma = 1,
                     T = NULL, eta = 0.5, C_noise = 1) {
  
  Sigma0 <- diag(dX + dZ)
  
  kdim <- min(dX, dZ)
  
  for(i in 1:kdim){
    Sigma0[kdim, dX+ kdim] <- rho
    Sigma0[dX + kdim, kdim] <- rho
  }
  
  L <- chol(Sigma0)
  
  ## training data
  W  <- matrix(rnorm(n * (dX + dZ)), n, dX + dZ) %*% L
  X  <- W[, 1:dX, drop = FALSE]
  Z  <- W[, (dX + 1):(dX + dZ), drop = FALSE]
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma))
  
  #fit_ni  <- algorithm2_dp_regression(Y, X, Z, eps1 = eps1, delta1 = delta1,
  #                                    eps2 = eps2, delta2 = delta2, sigma = sigma,
  #                                    T = T, eta = eta,
  #                                    CbetaX = sqrt(sum(betaX_true^2)), CbetaZ = sqrt(sum(betaZ_true^2)))
  
  fit_ni  <- algorithm2_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                            eps2 = eps2, delta2 = delta2, #sigma = sigma,
                                            T = T, eta = eta,
                                            CbetaX = sqrt(sum(betaX_true^2)), CbetaZ = sqrt(sum(betaZ_true^2)))
  
  #,
  #                                    C_noise = C_noise)
  fit_int <- algorithm3_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                            eps2 = eps2, delta2 = delta2, T = T, eta = eta,
                                            , CbetaX = sqrt(sum(betaX_true^2)), CbetaZ = sqrt(sum(betaZ_true^2))
  )
  
  err_ni  <- sum((fit_ni$betaX_hat  - betaX_true)^2) + sum((fit_ni$betaZ_hat  - betaZ_true)^2)
  err_int <- sum((fit_int$betaX_hat - betaX_true)^2) + sum((fit_int$betaZ_hat - betaZ_true)^2)
  c(ni = err_ni, int = err_int)
}

run_grid <- function(grid, nrep = 50, seed = 1, verbose = TRUE, C_noise = 1) {
  out <- vector("list", nrow(grid) * nrep)
  row_i <- 1
  for (k in seq_len(nrow(grid))) {
    g <- grid[k, ]
    betaX_true <- make_beta(g$dX)
    betaZ_true <- make_beta(g$dZ)
    if (verbose) cat(sprintf("cell %d/%d: n=%d dX=%d dZ=%d eps1=%.3g eps2=%.3g\n",
                             k, nrow(grid), g$n, g$dX, g$dZ, g$eps1, g$eps2))
    for (r in seq_len(nrep)) {
      set.seed(seed + 1000 * k + r)
      res <- run_once(g$n, g$dX, g$dZ, betaX_true, betaZ_true,
                      eps1 = g$eps1, delta1 = 1e-5, eps2 = g$eps2, delta2 = 1e-5,
                      T = 10, eta = 0.75,
                      C_noise = C_noise)
      out[[row_i]] <- data.frame(n = g$n, dX = g$dX, dZ = g$dZ,
                                 eps1 = g$eps1, eps2 = g$eps2, rep = r,
                                 ni_error = res["ni"], int_error = res["int"])
      row_i <- row_i + 1
    }
  }
  do.call(rbind, out)
}

fixed_dX_symm <- 30
fixed_dZ_symm <- 30

n_fixed <- 20000

#dZ_vec <- 3^seq(0,4,1)
eps1_vec <- 2^seq(-1,3,1)/2
eps2_vec <- 2^seq(-1,3,1)/2

params <- expand.grid(
  eps1 = eps1_vec,
  eps2 = eps2_vec
)

dX_symm <- rep(fixed_dX_symm, nrow(params))
dZ_symm <- rep(fixed_dZ_symm, nrow(params))
n <- rep(n_fixed, nrow(params))


full_grid_symm <- cbind(n,dX_symm,dZ_symm,params)

results_symm <- run_grid(full_grid_symm)

library(tidyverse)

# Read data
df2_symm <- results_symm


common_min <- 0
common_max <- 2

# Filter and average over repetitions
plot_df_symm <- df2_symm %>%
  filter(dX == fixed_dX_symm,
         dZ == fixed_dZ_symm) %>%
  group_by(eps1, eps2) %>%
  summarise(
    MSE = mean(int_error/2),
    SE = sd(int_error/2, na.rm = TRUE) / sqrt(sum(!is.na(int_error))),
    .groups = "drop"
  ) %>%
  mutate(
    label = sprintf("%.3f\n(%.3f)", MSE, SE)
  )

common_scale <- scale_fill_viridis_c(
  limits = c(0, 2),       # same MSE range for both
  oob = scales::squish,
  name = "Scaled MSE"
)

p_symm <- ggplot(plot_df_symm, aes(x = as.factor(eps1), y = as.factor(eps2), fill = MSE)) +
  geom_tile() +
  geom_text(
    aes(
      label = label,
      color = MSE < (common_min + common_max) / 2
    ),
    size = 4
    #,
    #fontface = "bold"
  ) +
  #scale_x_log10() +
  #scale_y_log10() +
  common_scale +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_viridis_c(
    limits = c(common_min, common_max),
    oob = scales::squish
  ) +
  labs(
    x = expression(epsilon[1]),
    y = expression(epsilon[2]),
    fill = "MSE"
  ) +
  theme_bw(base_size = 14)

fixed_dX_asym <- 2
fixed_dZ_asym <- 58

dX_asym <- rep(fixed_dX_asym, nrow(params))
dZ_asym <- rep(fixed_dZ_asym, nrow(params))
n <- rep(n_fixed, nrow(params))


full_grid_asym <- cbind(n,dX_asym,dZ_asym,params)

results_asym <- run_grid(full_grid_asym)

library(tidyverse)

# Read data
df4_asym <- results_asym




# Filter and average over repetitions
plot_df_asym <- df4_asym %>%
  filter(dX == fixed_dX_asym,
         dZ == fixed_dZ_asym) %>%
  group_by(eps1, eps2) %>%
  summarise(
    MSE = mean(int_error/2),
    SE = sd(int_error/2, na.rm = TRUE) / sqrt(sum(!is.na(int_error))),
    .groups = "drop"
  ) %>%
  mutate(
    label = sprintf("%.3f\n(%.3f)", MSE, SE)
  )

# Heatmap
p_asym <- ggplot(plot_df_asym, aes(x = as.factor(eps1), 
                               y = as.factor(eps2), fill = MSE)) +
  geom_tile() +
  geom_text(
    aes(
      label = label,
      color = MSE < (common_min + common_max) / 2
    ),
    size = 4
    #,
    #fontface = "bold"
  ) +
  #scale_x_log10() +
  #scale_y_log10() +
  common_scale +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_viridis_c(
    limits = c(common_min, common_max),
    oob = scales::squish
  ) +
  labs(
    x = expression(epsilon[1]),
    y = expression(epsilon[2]),
    fill = "MSE"
  ) +
  theme_bw(base_size = 14)


#ggsave("heatmap-asymm2.png", plot = p_asym,
#       width = 7, height = 5, dpi = 300)




#ggsave("heatmap-symm3.png", plot = p_symm,
#       width = 7, height = 5, dpi = 300)