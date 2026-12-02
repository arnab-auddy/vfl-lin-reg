# ============================================================================
# Scaled MSE heatmaps over (eta, T), at a user-chosen n, (dX,dZ), (eps1,eps2).
#
# TWO MODES:
#   run_simulation <- TRUE:  run 50 replications for int-alt, asym1, asym2,
#                            preserving all other tuning from
#                            heatmap_asym_3x1_updated.R.
#   run_simulation <- FALSE: read existing replication-level .csv or .rds.
#                            Older grid files have int, asym1, ni (no asym2).
#
# Each tile: mean scaled MSE and (Monte Carlo SE) across replications.
# ============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# -------------------------- USER CHOICES ----------------------------------
n_choice    <- 30000L
dX_choice   <- 30L
dZ_choice   <- 30L
eps1_choice <- 2
eps2_choice <- 2
nrep        <- 50L
seed        <- 1L

eta_vec <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
T_vec   <- c(3, 5, 8, 10, 12, 15, 17, 20) #, 25, 30, 35, 40)

run_simulation <- TRUE
# To use earlier cluster output, change to FALSE and set, for example:
# input_file <- "OutputFile_grid_all_reps.csv"
input_file <- "eta_T_results/all_replications.rds"
out_dir    <- "eta_T_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Plotting: same common fill scale and white/bold vs black/plain convention
# as your earlier heatmap plotter. Increase common_max if errors exceed 2.
common_min <- 0
common_max <- 2
text_cutoff <- 1

# ------------------ OPTIONAL: NEW SIMULATIONS ----------------------------
# The three methods in the MOST RECENT heatmap script are int-alt/asym1/asym2.
# Same covariance, truth generation, noise, clipping, and per-cell simulation
# design as in heatmap_asym_3x1_updated.R. Only eta and T vary.

make_beta <- function(d, target_norm = 1) {
  v <- rnorm(d)
  v / sqrt(sum(v^2)) * target_norm
}

run_once <- function(n, dX, dZ, betaX_true, betaZ_true,
                     eps1, delta1 = 1e-5, eps2, delta2 = 1e-5,
                     sigma = 1, eta, T, rho = 0.25) {
  Sigma0 <- diag(dX + dZ)
  kdim <- min(dX, dZ)
  # PRESERVED from the uploaded script: only one coordinate pair is correlated.
  Sigma0[kdim, dX + kdim] <- rho
  Sigma0[dX + kdim, kdim] <- rho

  L <- chol(Sigma0)
  W <- matrix(rnorm(n * (dX + dZ)), n, dX + dZ) %*% L
  X <- W[, seq_len(dX), drop = FALSE]
  Z <- W[, dX + seq_len(dZ), drop = FALSE]
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true +
                    rnorm(n, sd = sigma))

  CbetaX <- sqrt(sum(betaX_true^2))
  CbetaZ <- sqrt(sum(betaZ_true^2))

  # The ONLY changed tuning arguments relative to the latest heatmap code
  # are eta and T. R0 and cross-clipping values are unchanged.
  
  #fit_ni  <- algorithm2_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
  #                                          eps2 = eps2, delta2 = delta2, #sigma = sigma,
  #                                          T = T, eta = eta, 
  #                                          CbetaX = sqrt(sum(betaX_true^2)), CbetaZ = sqrt(sum(betaZ_true^2)))
  
  
  fit_int <- algorithm3_dp_regression_split(
    Y, X, Z, eps1 = eps1, delta1 = delta1,
    eps2 = eps2, delta2 = delta2,
    T = T, eta = eta, R0 = 1.5,
    CbetaX = CbetaX, CbetaZ = CbetaZ
  )
  fit_asym1 <- dp_regression_asym_server1_first(
    Y, X, Z, eps1 = eps1, delta1 = delta1,
    eps2 = eps2, delta2 = delta2,
    T = T, eta = eta, R0 = 1.2, Rz_x = 1.5,
    CbetaX = CbetaX, CbetaZ = CbetaZ
  )
  fit_asym2 <- dp_regression_asym_server2_first(
    Y, X, Z, eps1 = eps1, delta1 = delta1,
    eps2 = eps2, delta2 = delta2,
    T = T, eta = eta, R0 = 1.2, Rx_y_z_cross = 1.5,
    CbetaX = CbetaX, CbetaZ = CbetaZ
  )

  sq_error <- function(fit) {
    sum((fit$betaX_hat - betaX_true)^2) +
      sum((fit$betaZ_hat - betaZ_true)^2)
  }
  c(#ni = sq_error(fit_ni),
    int = sq_error(fit_int),
    asym1 = sq_error(fit_asym1),
    asym2 = sq_error(fit_asym2))
}

run_grid <- function(grid, nrep = 50L, seed = 1L, verbose = TRUE) {
  set.seed(seed)
  out <- vector("list", nrow(grid) * nrep)
  row_i <- 1L
  for (k in seq_len(nrow(grid))) {
    g <- grid[k, ]
    # As in the previously supplied run_grid(), coefficients are fixed
    # across replications within a tuning cell, not across tuning cells.
    betaX_true <- make_beta(g$dX)
    betaZ_true <- make_beta(g$dZ)
    if (verbose) {
      cat(sprintf("cell %d/%d: eta=%.2f, T=%d\n",
                  k, nrow(grid), g$eta, g$T))
    }
    for (r in seq_len(nrep)) {
      set.seed(seed + 1000L * k + r)
      errors <- run_once(
        n = g$n, dX = g$dX, dZ = g$dZ,
        betaX_true = betaX_true, betaZ_true = betaZ_true,
        eps1 = g$eps1, eps2 = g$eps2,
        eta = g$eta, T = g$T
      )
      out[[row_i]] <- data.frame(
        n = g$n, dX = g$dX, dZ = g$dZ,
        eps1 = g$eps1, eps2 = g$eps2,
        eta = g$eta, T = g$T, rep = r,
        #ni_error = unname(errors["ni"]),
        int_error = unname(errors["int"]),
        asym1_error = unname(errors["asym1"]),
        asym2_error = unname(errors["asym2"])
      )
      row_i <- row_i + 1L
    }
  }
  bind_rows(out)
}

if (run_simulation) {
  source("non-int-gd-split.R")
  source("interact-symm-split.R")
  source("interact-asymm-server1-first.R")
  source("interact-asymm-server2-first.R")

  grid <- cbind(
    n = n_choice, dX = dX_choice, dZ = dZ_choice,
    eps1 = eps1_choice, eps2 = eps2_choice,
    expand.grid(eta = eta_vec, T = T_vec)
  )
  results_all <- run_grid(grid, nrep = nrep, seed = seed)
  saveRDS(results_all, file.path(out_dir, "all_replications.rds"))
} else {
  if (!file.exists(input_file)) stop("Cannot find input_file: ", input_file)
  results_all <- if (grepl("[.]rds$", input_file, ignore.case = TRUE)) {
    readRDS(input_file)
  } else {
    read.csv(input_file)
  }
}

# ---------------------- FILTER + SUMMARIZE -------------------------------
required <- c("n", "dX", "dZ", "eps1", "eps2", "eta", "T")
if (!all(required %in% names(results_all))) {
  stop("Input must contain: ", paste(required, collapse = ", "))
}

selected <- results_all %>%
  filter(n == n_choice, dX == dX_choice, dZ == dZ_choice,
         abs(eps1 - eps1_choice) < 1e-10,
         abs(eps2 - eps2_choice) < 1e-10)
if (!nrow(selected)) {
  stop("No rows for selected (n,dX,dZ,eps1,eps2). Check your input grid.")
}

# Map algorithm output column names to plot labels. The old cluster grid
# has ni_error and no asym2_error; the latest three-method grid has asym2_error.
method_map <- c(int_error = "int-alt", asym1_error = "asym1",
                asym2_error = "asym2"#, ni_error = "ni"
                )
error_cols <- intersect(names(method_map), names(selected))
if (!length(error_cols)) {
  stop("No recognized method error columns found. Expected one of: ",
       paste(names(method_map), collapse = ", "))
}

summary_df <- selected %>%
  pivot_longer(cols = all_of(error_cols),
               names_to = "method", values_to = "sq_error") %>%
  mutate(method = unname(method_map[method]),
         scaled_error = sq_error / 2) %>%
  group_by(n, dX, dZ, eps1, eps2, eta, T, method) %>%
  summarise(
    n_rep = n(),
    n_valid = sum(is.finite(scaled_error)),
    MSE = mean(scaled_error[is.finite(scaled_error)]),
    SE = if (n_valid >= 2) {
      sd(scaled_error[is.finite(scaled_error)]) / sqrt(n_valid)
    } else NA_real_,
    .groups = "drop"
  ) %>%
  mutate(method = factor(method, levels =
                           intersect(c("int-alt", "asym1", "asym2", "ni"),
                                     unique(method))),
         label = sprintf("%.3f\n(%.3f)", MSE, SE))

if (any(summary_df$n_rep != nrep) && run_simulation) {
  warning("Unexpected replication count in simulated data.")
}
if (any(summary_df$n_valid < 2)) {
  warning("Some cells have fewer than 2 finite replications: SE unavailable.")
}
if (any(summary_df$MSE < common_min | summary_df$MSE > common_max,
        na.rm = TRUE)) {
  warning("Some MSEs lie outside [common_min, common_max] and will be squished. ",
          "Adjust common_max to show the full range.")
}

write.csv(summary_df, file.path(out_dir, "eta_T_mean_SE_scaled_MSE.csv"),
          row.names = FALSE)

best_df <- summary_df %>%
  group_by(method) %>%
  slice_min(MSE, with_ties = TRUE) %>%
  ungroup()
write.csv(best_df, file.path(out_dir, "eta_T_best_per_method.csv"),
          row.names = FALSE)

# --------------------------- HEATMAPS ------------------------------------
plot_eta_T <- function(dat, title = NULL) {
  ggplot(dat, aes(x = factor(eta, levels = eta_vec),
                  y = factor(T, levels = T_vec), fill = MSE)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(data = function(x) dplyr::filter(x, MSE < text_cutoff),
              aes(label = label), color = "white", fontface = "bold",
              size = 3.2, lineheight = 0.85) +
    geom_text(data = function(x) dplyr::filter(x, MSE >= text_cutoff),
              aes(label = label), color = "black", fontface = "plain",
              size = 3.2, lineheight = 0.85) +
    scale_fill_viridis_c(
      limits = c(common_min, common_max),
      oob = scales::squish,
      name = "Scaled\nMSE"
    ) +
    labs(x = expression(eta), y = "T", title = title) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(),
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 15),
          plot.title = element_text(face = "bold"))
}

available_methods <- levels(droplevels(summary_df$method))
method_plots <- setNames(lapply(available_methods, function(m) {
  plot_eta_T(filter(summary_df, method == m), title = m)
}), available_methods)

for (m in available_methods) {
  ggsave(file.path(out_dir, paste0("eta_T_", m, ".pdf")),
         plot = method_plots[[m]], width = 8, height = 7)
}

# Optional three/four-panel view with one shared colorbar and simple
# mathematical method labels. Individual PDFs above are always generated.
p_all <- plot_eta_T(summary_df) +
  facet_wrap(~ method, nrow = 1) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 14))

ggsave(file.path(out_dir, "eta_T_all_methods.pdf"), plot = p_all,
       width = 7 * length(available_methods), height = 7)

print(best_df %>% select(method, eta, T, MSE, SE, n_valid))
for (m in available_methods) print(method_plots[[m]])
print(p_all)
