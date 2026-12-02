# ============================================================================
# Simulation + MSE/2 summaries + heatmaps for three DP regression methods
# Dimensions: (30,30), (58,2), (2,58)
# Each privacy-budget pair is evaluated with 50 replications.
#
# Algorithms and ALL tuning values are unchanged from heatmap-asym.R:
#   int-alt: T=10, eta=0.7, R0=1.5
#   asym1, asym2: T=5, eta=0.5, R0=1.2
#   asym1: Rz_x=1.5; asym2: Rx_y_z_cross=1.5
#   delta1=delta2=1e-5, n=20000, rho=0.25, sigma=1
# ============================================================================

library(tidyverse)

# Set FALSE to recreate summaries and figures from an existing results RDS.
run_simulation <- TRUE
out_dir <- "heatmap_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Fixed values from the uploaded code.
n_fixed <- 20000L
nrep <- 50L
eps1_vec <- 2^seq(-1, 3, 1) / 2
eps2_vec <- 2^seq(-1, 3, 1) / 2
rho <- 0.25
common_min <- 0
common_max <- 2
text_cutoff <- (common_min + common_max) / 2  # 1: white bold below, black plain above

settings <- tibble(
  dX = c(30L, 58L, 2L),
  dZ = c(30L, 2L, 58L),
  setting = c("(30, 30)", "(58, 2)", "(2, 58)")
)
setting_levels <- settings$setting
method_levels <- c("int-alt", "asym1", "asym2")

# Preserve the order of settings rather than sorting by dX.
privacy_grid <- expand.grid(eps1 = eps1_vec, eps2 = eps2_vec)
full_grid <- bind_rows(lapply(seq_len(nrow(settings)), function(j) {
  data.frame(
    n = n_fixed, dX = settings$dX[j], dZ = settings$dZ[j],
    eps1 = privacy_grid$eps1, eps2 = privacy_grid$eps2
  )
}))

make_beta <- function(d, target_norm = 1) {
  v <- rnorm(d)
  v / sqrt(sum(v^2)) * target_norm
}

# Calculation remains identical to the source script: just one correlated
# coordinate pair (at index min(dX,dZ)), NOT every matching pair.
run_once <- function(n, dX, dZ, betaX_true, betaZ_true,
                     eps1, eps2, delta1 = 1e-5, delta2 = 1e-5,
                     sigma = 1, rho = 0.25) {
  Sigma0 <- diag(dX + dZ)
  
  kdim <- min(dX, dZ)
  
  for(i in 1:kdim){
    Sigma0[i, dX+ i] <- rho
    Sigma0[dX + i, i] <- rho
  }

  L <- chol(Sigma0)
  W <- matrix(rnorm(n * (dX + dZ)), n, dX + dZ) %*% L
  X <- W[, seq_len(dX), drop = FALSE]
  Z <- W[, dX + seq_len(dZ), drop = FALSE]
  Y <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma))

  CbetaX <- sqrt(sum(betaX_true^2))
  CbetaZ <- sqrt(sum(betaZ_true^2))

  Tint <- ifelse(eps1>=2 & eps2>=4,10,8)
  eta_int <- 0.75
  
  # Tuning arguments below are copied without changing their values.
  fit_int <- algorithm3_dp_regression_split(
    Y, X, Z, eps1 = eps1, delta1 = delta1,
    eps2 = eps2, delta2 = delta2,
    T = Tint, eta = eta_int, R0 = 1.3,
    CbetaX = CbetaX, CbetaZ = CbetaZ
  )
  
  
  fit_asym1 <- dp_regression_asym_server1_first(
    Y, X, Z, eps1 = eps1, delta1 = delta1,
    eps2 = eps2, delta2 = delta2,
    T = 5, eta = 0.75, R0 = 1.3, Rz_x = 2,
    CbetaX = CbetaX, CbetaZ = CbetaZ
  )
  fit_asym2 <- dp_regression_asym_server2_first(
    Y, X, Z, eps1 = eps1, delta1 = delta1,
    eps2 = eps2, delta2 = delta2,
    T = 3, eta = 0.75, R0 = 1.3, Rx_y_z_cross = 30,
    CbetaX = CbetaX, CbetaZ = CbetaZ
  )

  squared_error <- function(fit) {
    sum((fit$betaX_hat - betaX_true)^2) +
      sum((fit$betaZ_hat - betaZ_true)^2)
  }
  c(int = squared_error(fit_int),
    asym1 = squared_error(fit_asym1),
    asym2 = squared_error(fit_asym2))
}

run_grid <- function(grid, nrep = 50, seed = 1L, verbose = TRUE) {
  set.seed(seed)  # additionally makes the first beta generation reproducible
  out <- vector("list", nrow(grid) * nrep)
  row_i <- 1L
  for (k in seq_len(nrow(grid))) {
    g <- grid[k, ]
    # As in the source code, the true betas are fixed for all 50 replications
    # of a privacy-parameter/dimension combination.
    betaX_true <- make_beta(g$dX)
    betaZ_true <- make_beta(g$dZ)
    if (verbose) {
      cat(sprintf("cell %d/%d: n=%d dX=%d dZ=%d eps1=%.3g eps2=%.3g\n",
                  k, nrow(grid), g$n, g$dX, g$dZ, g$eps1, g$eps2))
    }
    for (r in seq_len(nrep)) {
      set.seed(seed + 1000L * k + r)  # replicate seeds from original code
      errors <- run_once(g$n, g$dX, g$dZ, betaX_true, betaZ_true,
                         eps1 = g$eps1, eps2 = g$eps2)
      out[[row_i]] <- data.frame(
        n = g$n, dX = g$dX, dZ = g$dZ,
        eps1 = g$eps1, eps2 = g$eps2, rep = r,
        int_error = unname(errors[["int"]]),
        asym1_error = unname(errors[["asym1"]]),
        asym2_error = unname(errors[["asym2"]])
      )
      row_i <- row_i + 1L
    }
  }
  bind_rows(out)
}

results_file <- file.path(out_dir, "all_replications.rds")
if (run_simulation) {
  # Preserve the same source files as the attached script, including non-int.
  source("interact-symm-split.R")
  #source("non-int-gd-split.R")
  source("interact-asymm-server1-first.R")
  source("interact-asymm-server2-first.R")

  results_all <- run_grid(full_grid, nrep = nrep)
  saveRDS(results_all, results_file)
} else {
  results_all <- readRDS(results_file)
}

# ---------------------------------------------------------------------------
# Summaries: mean and Monte Carlo SE of the scaled squared estimation error.
# Every simulation replication contributes sq_error / 2.
# ---------------------------------------------------------------------------
summary_df <- results_all %>%
  pivot_longer(c(int_error, asym1_error, asym2_error),
               names_to = "method", values_to = "sq_error") %>%
  mutate(
    method = recode(method,
                    int_error = "int-alt",
                    asym1_error = "asym1",
                    asym2_error = "asym2"),
    scaled_error = sq_error / 2
  ) %>%
  group_by(n, dX, dZ, eps1, eps2, method) %>%
  summarise(
    n_rep = n(),
    n_valid = sum(!is.na(scaled_error)),
    MSE = mean(scaled_error, na.rm = TRUE),
    SE = sd(scaled_error, na.rm = TRUE) / sqrt(n_valid),
    .groups = "drop"
  ) %>%
  left_join(settings, by = c("dX", "dZ")) %>%
  mutate(
    setting = factor(setting, levels = setting_levels),
    method = factor(method, levels = method_levels),
    label = sprintf("%.3f\n(%.3f)", MSE, SE)
  )

stopifnot(
  nrow(summary_df) == 3L * 25L * 3L,
  all(summary_df$n_rep == nrep),
  all(summary_df$n_valid == nrep),
  all(is.finite(summary_df$MSE)), all(is.finite(summary_df$SE)),
  !anyNA(summary_df$setting)
)

write.csv(summary_df, file.path(out_dir, "mean_se_MSE_over_2.csv"), row.names = FALSE)
saveRDS(summary_df, file.path(out_dir, "mean_se_MSE_over_2.rds"))

# ---------------------------------------------------------------------------
# Plot functions: every plot has the SAME fill legend [0,2] and the SAME
# text rule: MSE < 1 -> white bold; MSE >= 1 -> black plain.
# ---------------------------------------------------------------------------
base_heatmap <- function(dat, panel_by_method = FALSE, title = NULL) {
  p <- ggplot(dat, aes(x = factor(eps1, levels = eps1_vec),
                       y = factor(eps2, levels = eps2_vec), fill = MSE)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(data = function(d) filter(d, MSE < text_cutoff),
              aes(label = label), color = "white", fontface = "bold",
              size = 3.5, lineheight = 0.9) +
    geom_text(data = function(d) filter(d, MSE >= text_cutoff),
              aes(label = label), color = "black", fontface = "plain",
              size = 3.5, lineheight = 0.9) +
    scale_fill_viridis_c(
      limits = c(common_min, common_max),
      oob = scales::squish, name = "MSE / 2"
    ) +
    labs(x = expression(epsilon[1]), y = expression(epsilon[2]), title = title) +
    theme_bw(base_size = 13) +
    theme(strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 15),
          panel.grid = element_blank())

  if (panel_by_method) {
    p + facet_grid(rows = vars(method), cols = vars(setting))
  } else {
    p + facet_wrap(~ setting, nrow = 1)
  }
}

for (m in method_levels) {
  p <- base_heatmap(filter(summary_df, method == m), title = m)
  # Named plot objects remain available when this script has been sourced.
  assign(paste0("p_", gsub("-", "_", m)), p)
  ggsave(file.path(out_dir, paste0("heatmap_", m, ".pdf")),
         p, width = 15, height = 5.4)
}

# Optional overview: three methods (rows) x three dimensions (columns),
# with ONE actual shared colorbar.
p_all_methods <- base_heatmap(summary_df, panel_by_method = TRUE)
ggsave(file.path(out_dir, "heatmap_all_methods_common_legend.pdf"),
       p_all_methods, width = 15, height = 13)

# ---------------------------------------------------------------------------
# At each (dX,dZ,eps1,eps2), select the method with the smallest mean MSE/2.
# A tie is resolved in the order int-alt > asym1 > asym2 for determinism.
# The selected method's SE is kept in the winner table and tile label.
# ---------------------------------------------------------------------------
best_df <- summary_df %>%
  group_by(n, dX, dZ, setting, eps1, eps2) %>%
  arrange(MSE, method, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

write.csv(best_df, file.path(out_dir, "best_method_mean_MSE_over_2.csv"),
          row.names = FALSE)

# Ordinary tiles: int-alt wins. Colored borders (no added text) distinguish:
# asym1 -> cyan solid border; asym2 -> coral dashed border.
eps_levels <- sort(unique(results_all$eps1))
math_dimension_labels <- c(
  "(30, 30)" = "d[X] == 30 * ',' ~~ d[Z] == 30",
  "(58, 2)"  = "d[X] == 58 * ',' ~~ d[Z] == 2",
  "(2, 58)"  = "d[X] == 2 * ',' ~~ d[Z] == 58"
)

method_colors <- c(
  "int-alt" = "#FFFFFF",  # white solid
  "asym1" = "#FF3B9D",    # magenta long-dashed
  "asym2" = "#FF941E"     # orange dotted
)
method_lines <- c("int-alt" = "solid", "asym1" = "longdash", "asym2" = "dotted")

p_best <- ggplot(
  best_df,
  aes(x = factor(eps1, levels = eps_levels),
      y = factor(eps2, levels = eps_levels), fill = MSE)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(
    data = function(d) dplyr::filter(d, MSE < text_cutoff),
    aes(label = label), color = "white", fontface = "bold",
    size = 3.3, lineheight = 0.9
  ) +
  geom_text(
    data = function(d) dplyr::filter(d, MSE >= text_cutoff),
    aes(label = label), color = "black", fontface = "plain",
    size = 3.3, lineheight = 0.9
  ) +
  # Dark outer stroke ensures border visibility on dark and light Viridis tiles.
  geom_tile(aes(linetype = method), fill = NA,
            width = 0.94, height = 0.94,
            color = "#161616", linewidth = 2.6, show.legend = FALSE) +
  geom_tile(aes(color = method, linetype = method), fill = NA,
            width = 0.94, height = 0.94, linewidth = 1.65) +
  facet_wrap(
    ~ setting, nrow = 1#,
#    labeller = as_labeller(math_dimension_labels, default = label_parsed)
  ) +
  scale_fill_viridis_c(
    limits = c(common_min, common_max), oob = scales::squish,
    name = "scaled\nMSE"
  ) +
  scale_color_manual(
    name = "Best\nmethod", values = method_colors,
    breaks = method_levels, drop = FALSE
  ) +
  scale_linetype_manual(
    values = method_lines, breaks = method_levels,
    drop = FALSE, guide = "none"
  ) +
  guides(
    fill = guide_colorbar(order = 1),
    color = guide_legend(
      order = 2,
      override.aes = list(fill = "#303030", linewidth = 2.2,
                          linetype = unname(method_lines))
    )
  ) +
  labs(x = expression(epsilon[1]), y = expression(epsilon[2]),
       title = "Minimum scaled MSE", caption = NULL) +
  theme_bw(base_size = 13) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "plain", size = 15,
                              margin = margin(b = 7)),
    plot.title = element_text(face = "bold"),
    plot.caption = element_blank(),
    panel.grid = element_blank(),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 15),
    legend.box = "vertical"
  )

ggsave(file.path(out_dir, "heatmap_best_method.pdf"),
       p_best, width = 15, height = 5.4)

print(best_df %>% count(setting, method, name = "number_of_wins"))
print(p_all_methods)
print(p_best)
