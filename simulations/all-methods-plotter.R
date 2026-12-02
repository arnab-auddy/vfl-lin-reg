source("non-int-gd-split.R")
source("interact-symm-split.R")
#source("local-pvt-reg.R")
source("cent-pvt-reg.R")

## ---- one (n, eps) cell: nrep replications -----------------------------

simulate_once <- function(n, dX, dZ, betaX_true, betaZ_true, Sigma, sigma_noise,
                          eps1, delta1, eps2, delta2, T, eta, n_test, method) {
  L <- chol(Sigma)
  
  ## training data
  W  <- matrix(rnorm(n * (dX + dZ)), n, dX + dZ) %*% L
  X  <- W[, 1:dX, drop = FALSE]
  Z  <- W[, (dX + 1):(dX + dZ), drop = FALSE]
  Y  <- as.numeric(X %*% betaX_true + Z %*% betaZ_true + rnorm(n, sd = sigma_noise))
  
  if(method == "non-int"){
    fit <- algorithm2_dp_regression_split(Y, X, Z, eps1 = eps1, delta1 = delta1,
                                          eps2 = eps2, delta2 = delta2, 
                                          T = T/2, eta = eta,
                                          R0 = 1.3, R1 = 1.3,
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
  
  estimation_error <- sum((fit$betaX_hat - betaX_true)^2) +
    sum((fit$betaZ_hat - betaZ_true)^2)
  
  ## fresh test data, same generative model
  Wt <- matrix(rnorm(n_test * (dX + dZ)), n_test, dX + dZ) %*% L
  Xt <- Wt[, 1:dX, drop = FALSE]
  Zt <- Wt[, (dX + 1):(dX + dZ), drop = FALSE]
  true_signal <- as.numeric(Xt %*% betaX_true + Zt %*% betaZ_true)
  fit_signal  <- as.numeric(Xt %*% fit$betaX_hat + Zt %*% fit$betaZ_hat)
  # excess prediction risk (signal vs signal). If you want MSE against noisy
  # test Y instead, add rnorm(n_test, sd = sigma_noise) to true_signal below
  # before differencing, or just add sigma_noise^2 to this number.
  prediction_error <- mean((fit_signal - true_signal)^2)
  
  #print(c(estimation_error, prediction_error))
  
  c(estimation_error = estimation_error, prediction_error = prediction_error)
}

## ---- full grid: n_grid x eps1_grid x eps2_grid, nrep reps each --------
#
# betaX_true, betaZ_true : true coefficient vectors (fix dX, dZ)
# n_grid                 : vector of sample sizes to try
# eps1_grid, eps2_grid   : vectors of privacy budgets for Server 1 / Server 2
#                          (recycled against each other -- pass equal-length
#                          vectors, or a single value to hold one server's
#                          budget fixed while sweeping the other)
# Sigma                  : (dX+dZ) x (dX+dZ) covariance of (X,Z); defaults
#                          to identity (independent covariates)
# sigma_noise            : sd of the regression noise xi_i
# nrep                   : replications per (n, eps1, eps2) cell
# T, eta                 : passed through to algorithm3_dp_regression
#                          (T = NULL lets it default to ceiling(log n) at
#                          each n; fixing T yourself means it stays constant
#                          across the whole n_grid, which is *not* what the
#                          theory recommends but may be useful for isolating
#                          the effect of n alone)
# n_test                 : held-out sample size used to estimate prediction
#                          error
# seed                   : base seed; replication r at grid cell k uses
#                          seed + 1000*k + r for reproducibility
#
run_dp_simulation <- function(n_grid, eps1_grid, eps2_grid = eps1_grid,
                              dX, dZ, betaX_true, betaZ_true,
                              delta1 = 1e-5, delta2 = 1e-5,
                              Sigma = diag(dX + dZ), sigma_noise = 1,
                              method,
                              nrep = 50, T = NULL, eta = NULL,
                              n_test = 2000, seed = 1, verbose = TRUE) {
  
  stopifnot(length(betaX_true) == dX, length(betaZ_true) == dZ,
            nrow(Sigma) == dX + dZ, ncol(Sigma) == dX + dZ)
  
  grid <- expand.grid(n = n_grid, eps1 = eps1_grid, eps2 = eps2_grid,
                      KEEP.OUT.ATTRS = FALSE)
  # if eps2_grid == eps1_grid was left at its default, only keep eps1==eps2
  # rows so a simple "eps" sweep doesn't silently explode into a cross
  # product of mismatched budgets
  if (identical(eps2_grid, eps1_grid)) grid <- subset(grid, eps1 == eps2)
  
  out <- vector("list", nrow(grid) * nrep)
  row_i <- 1
  for (k in seq_len(nrow(grid))) {
    n_k    <- grid$n[k]
    eps1_k <- grid$eps1[k]
    eps2_k <- grid$eps2[k]
    if (verbose) cat(sprintf("n = %d, eps1 = %.3g, eps2 = %.3g  (cell %d/%d)\n",
                             n_k, eps1_k, eps2_k, k, nrow(grid)))
    for (r in seq_len(nrep)) {
      set.seed(seed + 1000 * k + r)
      res <- simulate_once(n_k, dX, dZ, betaX_true, betaZ_true, Sigma, sigma_noise,
                           eps1 = eps1_k, delta1 = delta1,
                           eps2 = eps2_k, delta2 = delta2,
                           T = T, eta = eta, n_test = n_test, method = method)
      out[[row_i]] <- data.frame(n = n_k, eps1 = eps1_k, eps2 = eps2_k, rep = r,
                                 dX = dX, dZ = dZ,
                                 estimation_error = res["estimation_error"],
                                 prediction_error = res["prediction_error"])
      row_i <- row_i + 1
    }
  }
  results <- do.call(rbind, out)
  rownames(results) <- NULL
  results
}

## ---- convenience wrapper: symmetric eps1 = eps2 = eps sweep ------------

run_dp_simulation_symmetric <- function(n_grid, eps_grid, rho, ...) {
  
  Sigma0 <- diag(dX + dZ)
  
  kdim <- min(dX, dZ)
  
  for(i in 1:kdim){
    Sigma0[i, dX+ i] <- rho
    Sigma0[dX + i, i] <- rho
  }
  
  run_dp_simulation(n_grid = n_grid, eps1_grid = eps_grid, eps2_grid = eps_grid, Sigma = Sigma0, ...)
}


## ---- plotting (ggplot2) --------------------------------------------------
#
# plot_vs(results, x = "n", metric = "estimation_error", ...)
#   x in {"n", "eps"} -- eps means eps1 (only sensible when eps1 == eps2
#   throughout the results, i.e. results from run_dp_simulation_symmetric()).
#   Returns a ggplot object showing mean +/- 1 SE across replications at
#   each grid point on the x axis, with one colored line per distinct value
#   of the *other* swept variable (print it, save it with ggsave(), or hand
#   it to make_dp_simulation_plots() below).

library(ggplot2)


plot_vs <- function(results, x = c("n", "eps"),
                    metric = c("estimation_error", "prediction_error"),
                    log_x = TRUE, log_y = TRUE, main = NULL) {
  x      <- match.arg(x)
  metric <- match.arg(metric)
  
  has_split <- "method_col" %in% names(results)
  split_col <- if (has_split) results$method_col else rep("single", nrow(results))
  
  if (x == "eps") {
    if (!all(results$eps1 == results$eps2)) {
      stop("plot_vs(x = 'eps') requires eps1 == eps2 throughout `results` ",
           "(use run_dp_simulation_symmetric() to generate such a grid).")
    }
    results$eps <- results$eps1
    series_val   <- results$n
    legend_title <- "n"
  } else {
    if (all(results$eps1 == results$eps2)) {
      series_val <- results$eps1
    } else {
      series_val <- paste0(results$eps1, "/", results$eps2)
    }
    legend_title <- expression(epsilon ~ "(" * epsilon[1] == epsilon[2] * ")")
  }
  
  agg_mean <- aggregate(results[[metric]],
                        by = list(x = results[[x]], series = series_val,
                                  method_col = split_col),
                        FUN = mean)
  names(agg_mean) <- c("x", "series", "method_col", "mean")
  
  agg_se <- aggregate(results[[metric]],
                      by = list(x = results[[x]], series = series_val,
                                method_col = split_col),
                      FUN = function(v) sd(v) / sqrt(length(v)))
  names(agg_se) <- c("x", "series", "method_col", "se")
  
  agg <- merge(agg_mean, agg_se, by = c("x", "series", "method_col"))
  agg$series        <- factor(agg$series)
  agg$method_col <- factor(agg$method_col)
  
  ylab <- if (metric == "estimation_error") "Scaled MSE"
  else "Prediction error  E[(fit - true signal)^2]"
  xlab <- if (x == "n") "Sample size n" else expression("Privacy budget " * epsilon ~ "(" * epsilon[1] == epsilon[2] * ")")
  if (is.null(main)) {
    main <- paste0(ifelse(metric == "estimation_error", "Estimation", "Prediction"),
                   " error vs ", ifelse(x == "n", "n", "privacy budget"))
  }
  dX_vals <- unique(results$dX)
  dZ_vals <- unique(results$dZ)
  if (length(dX_vals) == 1 && length(dZ_vals) == 1) {
    #main <- paste0(main, sprintf("  (dX = %d, dZ = %d)", dX_vals, dZ_vals))
    
    main <- bquote(
      .(main) ~ "(" ~ d[X] == .(dX_vals) ~ "," ~ d[Z] == .(dZ_vals) ~ ")"
    )
  } else {
    warning("dX and/or dZ vary within `results`; omitting dimensions from the title ",
            "since a single value can't summarize them. Filter `results` to one ",
            "(dX, dZ) pair per plot if you want them shown.")
  }
  
  p <- ggplot(agg, aes(x = x, y = mean, color = series, shape = method_col, linetype = method_col,
                       group = interaction(series, method_col))) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_color_manual(
      values = c(
        "20000" = "#7B2CBF",
        "40000" = "#2A9D8F"
      )
    ) +
    #geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.05) +
    labs(x = xlab, y = ylab, title = main, color = legend_title,
         shape = "method",
         linetype = if (has_split) "method" else NULL) +
    theme_bw(base_size = 13) +
    theme(
      axis.title = element_text(size = 16)
    ) +
    #theme_classic() +  
    theme(plot.title = element_text(face = "bold")) +
    scale_shape_manual(
      values = c(
        "central" = 16,
        "interactive"   = 17,
        "local"   = 15,
        "non-interactive" = 3
      )
    ) +
    scale_linetype_manual(
      values = c(
        "interactive"   = "solid",
        "local"   = "dashed",
        "non-interactive" = "dotdash",
        "central" = "dotted"
      ))
  
  if (!has_split) p <- p + guides(linetype = "none")
  
  if (log_x) p <- p + scale_x_log10()
  if (log_y && all(agg$mean > 0)) {
    p <- p + scale_y_continuous(
      trans = scales::log_trans(base = 2),
      labels = scales::label_number(accuracy = 0.001)
    )
    p+geom_hline(
      yintercept = 1,
      linetype = "dashed",
      color = "blue",
      linewidth = 0.8
    )}
}

## ---- one-call convenience: generate + save the four standard plots -----
#
# Produces up to four PNGs (only the ones that make sense given which axes
# actually vary in `results`):
#   <prefix>_estimation_error_vs_n.png / _prediction_error_vs_n.png    (if length(n_grid) > 1)
#   <prefix>_estimation_error_vs_eps.png / _prediction_error_vs_eps.png (if eps varies and eps1==eps2)

make_dp_simulation_plots <- function(results, prefix = "dp_sim", width = 7, height = 5, dpi = 3000) {
  files <- character(0)
  n_varies   <- length(unique(results$n)) > 1
  eps_sym    <- all(results$eps1 == results$eps2)
  eps_varies <- length(unique(results$eps1)) > 1
  
  if (n_varies) {
    for (metric in c("estimation_error", "prediction_error")) {
      f <- sprintf("%s_%s_vs_n.png", prefix, metric)
      ggsave(f, plot = plot_vs(results, x = "n", metric = metric),
             width = width, height = height, dpi = dpi)
      files <- c(files, f)
    }
  }
  if (eps_sym && eps_varies) {
    for (metric in c("estimation_error", "prediction_error")) {
      f <- sprintf("%s_%s_vs_eps.png", prefix, metric)
      ggsave(f, plot = plot_vs(results, x = "eps", metric = metric),
             width = width, height = height, dpi = dpi)
      files <- c(files, f)
    }
  }
  if (length(files) == 0) {
    warning("Neither n nor eps (symmetric) varies in `results`; no plots produced. ",
            "Pass a results object with more than one value of n_grid or eps_grid.")
  }
  files
}

## ---- MSE vs epsilon, multiple n curves overlaid in a single plot -------
#
# This is deliberately just a thin, clearly-named wrapper around
# plot_vs(x = "eps", ...): when `results` contains more than one value of n,
# plot_vs already draws one colored line per n on a SINGLE ggplot object --
# it does not facet into separate panels or write separate images. This
# wrapper exists only so the intent ("all n's on one plot") is explicit at
# the call site.
#
# metric = "estimation_error" is ||beta_hat - beta||^2 (a squared-error risk,
# summed across the X- and Z-blocks -- not divided by dimension).
# metric = "prediction_error" is a true out-of-sample mean squared error
# (averaged over n_test held-out points). If by "MSE" you specifically mean
# the latter, pass metric = "prediction_error"; the two are NOT the same
# quantity and can behave differently across n.
plot_mse_vs_eps_multi_n <- function(results, metric = c("estimation_error", "prediction_error"), ...) {
  metric <- match.arg(metric)
  if (length(unique(results$n)) < 2) {
    warning("`results` contains only one value of n -- plot_mse_vs_eps_multi_n() ",
            "will still work but there will be only one line on the plot.")
  }
  plot_vs(results, x = "eps", metric = metric, ...)
}

plot_mse_vs_n_multi_eps <- function(results, metric = c("estimation_error", "prediction_error"), ...) {
  metric <- match.arg(metric)
  if (length(unique(results$eps1)) < 2) {
    warning("`results` contains only one value of eps -- plot_mse_vs_eps_multi_n() ",
            "will still work but there will be only one line on the plot.")
  }
  plot_vs(results, x = "n", metric = metric, ...)
}


dX <- 20
dZ <- 20

rho_v <- 0.25

betaX_true <- rnorm(dX)#rep(c(1,-1,1,-1), dX/4)
betaZ_true <- rnorm(dZ)#rep(c(1,1, -1,-1), dZ/4)

betaX_true <- 1*betaX_true/sqrt(sum(betaX_true^2))
betaZ_true <- 1*betaZ_true/sqrt(sum(betaZ_true^2))

#n_grid_fixed    = c(2000, 5000, 10000, 20000)
#n_grid_fixed <- as.integer(2 * 10000 * (2^seq(0,2,.5)))

n_grid_fixed <- c(20000,40000)


#eps_grid_fixed <- c(1, 4)
eps_grid_fixed <- c(0.5, 1, 2, 4, 8)

## Example C: fix dX, dZ; sweep eps AND multiple n values; put all n's on
## ONE plot (one image, multiple overlaid lines) rather than one plot per n



results_multi_n_nonint <- run_dp_simulation_symmetric(
  n_grid    = n_grid_fixed ,
  eps_grid  = eps_grid_fixed,
  rho = rho_v,
  dX = dX, dZ = dZ, betaX_true = betaX_true, betaZ_true = betaZ_true,
  nrep = 50, T = 10, eta = 0.75,
  method = "non-int"
)

results_multi_n_nonint$method_col <- rep("non-interactive", nrow(results_multi_n_nonint))


results_multi_n_int <- run_dp_simulation_symmetric(
  n_grid    = n_grid_fixed ,
  eps_grid  = eps_grid_fixed,
  rho = rho_v,
  dX = dX, dZ = dZ, betaX_true = betaX_true, betaZ_true = betaZ_true,
  nrep = 50, T = 10, eta = 0.75,
  method = "interactive"
)

results_multi_n_int$method_col <- rep("interactive", nrow(results_multi_n_int))

#results_multi_n_local <- run_dp_simulation_symmetric(
#  n_grid    = n_grid_fixed ,
#  eps_grid  = eps_grid_fixed,
#  dX = dX, dZ = dZ, betaX_true = betaX_true, betaZ_true = betaZ_true,
#  nrep = 50, #T = 10,
#  method = "local"
#)

#results_multi_n_local$method_col <- rep("local", nrow(results_multi_n_int))


results_multi_n_central <- run_dp_simulation_symmetric(
  n_grid    = n_grid_fixed ,
  eps_grid  = eps_grid_fixed,
  rho = rho_v,
  dX = dX, dZ = dZ, betaX_true = betaX_true, betaZ_true = betaZ_true,
  nrep = 50, T = 10, eta = 0.75,
  method = "central"
)

results_multi_n_central$method_col <- rep("central", nrow(results_multi_n_int))


results_multi_n3 <- rbind(results_multi_n_int, results_multi_n_nonint, #results_multi_n_local, 
                         results_multi_n_central)

results_multi_n3$estimation_error <- results_multi_n3$estimation_error/2
results_multi_n3$prediction_error <- results_multi_n3$prediction_error/2

results_multi_eps <- results_multi_n3

p_est  <- plot_mse_vs_eps_multi_n(results_multi_n3, metric = "estimation_error")
#p_pred <- plot_mse_vs_eps_multi_n(results_multi_n, metric = "prediction_error")
#ggsave("mse_vs_eps_multi_n_comp-mse.png", p_est,  width = 7, height = 5, dpi = 300)
#ggsave("mse_vs_eps_multi_n_prediction_error.png", p_pred, width = 7, height = 5, dpi = 150)

#p_est  <- plot_mse_vs_n_multi_eps(results_multi_eps, metric = "estimation_error")
#p_pred <- plot_mse_vs_n_multi_eps(results_multi_eps, metric = "prediction_error")

p_est

#ggsave("mse_vs_n_multi_eps_estimation_error_dXdZ20.png", p_est,  width = 7, height = 5, dpi = 300)
#ggsave("mse_vs_n_multi_eps_prediction_error.png", p_pred, width = 7, height = 5, dpi = 150)

cat("\nSaved plots:\n")
print(list.files(pattern = "^(sim_vs_|mse_vs_eps_multi_n_).*\\.png$"))