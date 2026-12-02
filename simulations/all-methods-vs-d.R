# Estimation error versus common dimension d = dX = dZ.
# The three methods active in the original script are retained.
# All original method tuning is unchanged.

source("non-int-gd-split.R")
source("interact-symm-split.R")
source("cent-pvt-reg.R")

library(ggplot2)

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

n_grid <- c(20000L, 40000L)
#d_grid <- seq(2L, 32L, by = 4L)  # EDIT: desired dimension values

d_grid <- 2^seq(1L, 5L, by = 1L)

eps <- 2                      # eps1 = eps2 = 2
delta1 <- 1e-5
delta2 <- 1e-5
rho <- 0.25
sigma_noise <- 1
nrep <- 50L
T <- 10L
eta <- 0.75
seed <- 1L

# 'local' was commented out in the original simulation, so it remains off.
methods <- c("non-int", "interactive")#, "central")
method_labels <- c(
  "non-int" = "non-interactive",
  "interactive" = "interactive"#,
  #"central" = "central"
)

# ---------------------------------------------------------------------------
# Data-generating model (same as original, with varying dimension)
# ---------------------------------------------------------------------------

make_beta <- function(d, pattern) {
  v <- rnorm(d) #rep(pattern, length.out = d)
  v / sqrt(sum(v^2))
}

make_sigma <- function(d, rho) {
  Sigma <- diag(2L * d)
  ix <- seq_len(d)
  Sigma[cbind(ix, d + ix)] <- rho
  Sigma[cbind(d + ix, ix)] <- rho
  Sigma
}

simulate_data <- function(n, d, betaX_true, betaZ_true, L, sigma_noise) {
  W <- matrix(rnorm(n * 2L * d), nrow = n, ncol = 2L * d) %*% L
  X <- W[, seq_len(d), drop = FALSE]
  Z <- W[, d + seq_len(d), drop = FALSE]
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true +
                    rnorm(n, sd = sigma_noise))
  list(X = X, Z = Z, Y = Y)
}

# ---------------------------------------------------------------------------
# Fit one method; retain original T, eta, R0, and parameter projections.
# ---------------------------------------------------------------------------

estimate_once <- function(dat, betaX_true, betaZ_true,
                          method, eps, delta1, delta2, T, eta) {
  #args <- list(
    Y = dat$Y
    X = dat$X
    Z = dat$Z
    eps1 = eps
    delta1 = delta1
    eps2 = eps
    delta2 = delta2
    eta = eta
    CbetaX = sqrt(sum(betaX_true^2))
    CbetaZ = sqrt(sum(betaZ_true^2))
  #)

  
  if(method == "non-int"){
    fit <- algorithm2_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                          eps2 = eps2, delta2 = delta2, T = T/2, eta = eta,
                                          R0 = 1.2, R1 = 1.2,
                                          CbetaX = sqrt(sum(betaX_true^2)), 
                                          CbetaZ = sqrt(sum(betaZ_true^2))
    )
  }
  
  if(method == "interactive"){
    fit <- algorithm3_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                          eps2 = eps2, delta2 = delta2, T = T, eta = eta,
                                          R0 = 1.5,
                                          CbetaX = sqrt(sum(betaX_true^2)), 
                                          CbetaZ = sqrt(sum(betaZ_true^2))
    )
  }
  
  if(method == "local"){
    fit <- algorithm2_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                          eps2 = eps2, delta2 = delta2, T = nrow(X)/2, eta = eta,
                                          CbetaX = sqrt(sum(betaX_true^2)), 
                                          CbetaZ = sqrt(sum(betaZ_true^2))
    )
  }
  
  if(method == "central"){
    fit <- algorithm6_dp_regression(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                    eps2 = eps2, delta2 = delta2, T = T, eta = eta,
                                    CbetaX = sqrt(sum(betaX_true^2)), 
                                    CbetaZ = sqrt(sum(betaZ_true^2))
    )
  }

  # The original plotter divided the squared estimation error by two.
  (sum((fit$betaX_hat - betaX_true)^2) +
     sum((fit$betaZ_hat - betaZ_true)^2)) / 2
}

# ---------------------------------------------------------------------------
# Sweep n and d; the methods use the same simulated data within a replication.
# ---------------------------------------------------------------------------

run_simulation <- function(n_grid, d_grid, methods, nrep = 50L,
                           eps = 2, delta1 = 1e-5, delta2 = 1e-5,
                           rho = 0.25, sigma_noise = 1,
                           T = 10L, eta = 0.75, seed = 1L, verbose = TRUE) {
  stopifnot(length(n_grid) >= 1L, length(d_grid) >= 1L,
            all(d_grid >= 1), all(d_grid == as.integer(d_grid)),
            all(n_grid >= 1), nrep >= 1L)

  grid <- expand.grid(n = n_grid, d = d_grid, KEEP.OUT.ATTRS = FALSE)
  out <- vector("list", nrow(grid) * nrep * length(methods))
  idx <- 1L

  for (k in seq_len(nrow(grid))) {
    n <- grid$n[k]
    d <- grid$d[k]
    betaX_true <- make_beta(d, c(1, -1, 1, -1))
    betaZ_true <- make_beta(d, c(1, 1, -1, -1))
    L <- chol(make_sigma(d, rho))

    if (verbose) {
      cat(sprintf("Cell %d/%d: n=%d, dX=dZ=%d, eps1=eps2=%g\n",
                  k, nrow(grid), n, d, eps))
    }

    for (r in seq_len(nrep)) {
      set.seed(seed + 1000L * k + r)
      dat <- simulate_data(n, d, betaX_true, betaZ_true, L, sigma_noise)

      for (method in methods) {
        err <- estimate_once(dat, betaX_true, betaZ_true,
                             method, eps, delta1, delta2, T, eta)
        out[[idx]] <- data.frame(
          n = n, d = d, dX = d, dZ = d,
          eps1 = eps, eps2 = eps, rep = r,
          method_col = unname(method_labels[method]),
          estimation_error = err
        )
        idx <- idx + 1L
      }
    }
  }

  results <- do.call(rbind, out)
  rownames(results) <- NULL
  results$method_col <- factor(results$method_col,
                                levels = c("interactive", "non-interactive"))#, "central"))
  results
}

results <- run_simulation(
  n_grid = n_grid, d_grid = d_grid, methods = methods, nrep = nrep,
  eps = eps, delta1 = delta1, delta2 = delta2,
  rho = rho, sigma_noise = sigma_noise,
  T = T, eta = eta, seed = seed
)

# ---------------------------------------------------------------------------
# Average squared estimation errors and calculate Monte Carlo standard errors.
# ---------------------------------------------------------------------------

keys <- c("n", "d", "method_col")
agg_mean <- aggregate(results$estimation_error,
                      by = results[keys], FUN = mean)
names(agg_mean)[4] <- "mean"

agg_se <- aggregate(results$estimation_error,
                    by = results[keys],
                    FUN = function(v) sd(v) / sqrt(length(v)))
names(agg_se)[4] <- "se"

agg <- merge(agg_mean, agg_se, by = keys)
agg <- agg[order(agg$method_col, agg$n, agg$d), ]

# ---------------------------------------------------------------------------
# One graph: common dimension on x-axis, sample size by color, method by
# point shape and line type, exactly as in the earlier plotter.
# ---------------------------------------------------------------------------

p_est <- ggplot(
  agg,
  aes(x = d, y = mean, color = factor(n),
      shape = method_col, linetype = method_col,
      group = interaction(n, method_col))
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  # Uncomment to show +/- 1 Monte Carlo SE:
  # geom_errorbar(aes(ymin = pmax(mean - se, .Machine$double.eps),
  #                   ymax = mean + se), width = 0.3) +
  scale_color_manual(
    values = c("20000" = "#7B2CBF", "40000" = "#2A9D8F")
  ) +
  scale_shape_manual(values = c(
    #"central" = 16, 
    "interactive" = 17, "non-interactive" = 16
  )) +
  scale_linetype_manual(values = c(
    "interactive" = "solid", "non-interactive" = "dotdash"
    #,
    #"central" = "dotted"
  )) +
  scale_x_log10(breaks = sort(unique(d_grid))) +
  scale_y_continuous(
    trans = scales::log_trans(base = 2),
    labels = scales::label_number(accuracy = 0.001)
  ) +
  labs(
    x = expression(d ~ "(" * d[X] == d[Z] * ")"),
    y = "Scaled MSE",
    title = bquote(
      paste("Estimation error vs d for ", epsilon[1], " = ", epsilon[2], " = ", .(eps))
    ),
    color = "n", shape = "method", linetype = "method"
  ) +
  theme_bw(base_size = 13) +
  theme(
    axis.title = element_text(size = 16),
    plot.title = element_text(face = "bold")
  )+geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "blue",
    linewidth = 0.8
  )

print(p_est)

write.csv(results, "estimation_error_vs_d_replications.csv", row.names = FALSE)
write.csv(agg, "estimation_error_vs_d_summary.csv", row.names = FALSE)
saveRDS(results, "estimation_error_vs_d_replications.rds")

ggsave("mse_vs_d_eps2.pdf", p_est, width = 7, height = 5)
ggsave("mse_vs_d_eps2.png", p_est, width = 7, height = 5, dpi = 300)
