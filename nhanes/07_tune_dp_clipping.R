#!/usr/bin/env Rscript

# Staged validation tuning of the participant-gradient clipping radii.
#
# For each method, data mode, and privacy budget, this script imports the
# validation-selected (T, eta) pair from an existing DP MVP run. It then tunes
# multiplicative factors applied to the fixed validation-pilot gradient radii.
# Interactive X and Z multipliers are varied independently. Selection uses mean
# validation R-squared across privacy-noise repetitions; test outcomes are
# attached only after each candidate has been fit.
#
# Usage from real-data-analysis/:
#   Rscript scripts/07_tune_dp_clipping.R
#   Rscript scripts/07_tune_dp_clipping.R medium_rdp_expanded

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else
  "scripts/07_tune_dp_clipping.R"
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
root_dir <- dirname(script_dir)
source(file.path(script_dir, "04_dp_mvp_algorithms.R"))

args <- commandArgs(trailingOnly = TRUE)
source_label <- if (length(args)) args[[1]] else "medium_rdp_expanded"
result_dir <- file.path(root_dir, "results", "dp_mvp")
processed_dir <- file.path(root_dir, "data", "processed")

configuration_path <- file.path(
  result_dir, paste0("configuration_", source_label, ".json")
)
best_path <- file.path(
  result_dir, paste0("best_by_validation_", source_label, ".csv")
)
if (!file.exists(configuration_path) || !file.exists(best_path)) {
  stop("Missing source configuration or best-by-validation file for: ",
       source_label)
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package 'jsonlite' is required.")
}

configuration <- jsonlite::fromJSON(configuration_path)
best_settings <- read.csv(best_path, check.names = FALSE)
clip_multipliers <- c(0.125, 0.25, 0.5, 1, 2, 4)
interactive_clip_grid <- expand.grid(
  gradient_clip_multiplier_x = clip_multipliers,
  gradient_clip_multiplier_z = clip_multipliers,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

read_split <- function(name) {
  read.csv(
    file.path(processed_dir, paste0(name, "_imputed.csv")),
    check.names = FALSE
  )
}

train <- read_split("train")
validation <- read_split("val")
test <- read_split("test")
outcome <- configuration$outcome
x_names <- unlist(configuration$x_features, use.names = FALSE)
z_names <- unlist(configuration$z_features, use.names = FALSE)
all_features <- c(x_names, z_names)

# Reproduce the preparation used by 05_run_dp_mvp.R. All scaling statistics
# come from training; the already-frozen clipping constants come from the
# source run's validation pilot.
feature_means <- colMeans(train[, all_features, drop = FALSE])
feature_sds <- vapply(
  train[, all_features, drop = FALSE], sd, numeric(1)
)
feature_sds[!is.finite(feature_sds) | feature_sds < 1e-8] <- 1
y_mean <- mean(train[[outcome]])

transform_features <- function(data) {
  centered <- sweep(
    as.matrix(data[, all_features, drop = FALSE]),
    2, feature_means, "-"
  )
  sweep(centered, 2, feature_sds, "/")
}

train_matrix <- transform_features(train)
validation_matrix <- transform_features(validation)
test_matrix <- transform_features(test)

x_train <- clip_l2_rows(
  train_matrix[, x_names, drop = FALSE], configuration$clipping$x_row
)
z_train <- clip_l2_rows(
  train_matrix[, z_names, drop = FALSE], configuration$clipping$z_row
)
x_validation <- clip_l2_rows(
  validation_matrix[, x_names, drop = FALSE], configuration$clipping$x_row
)
z_validation <- clip_l2_rows(
  validation_matrix[, z_names, drop = FALSE], configuration$clipping$z_row
)
x_test <- clip_l2_rows(
  test_matrix[, x_names, drop = FALSE], configuration$clipping$x_row
)
z_test <- clip_l2_rows(
  test_matrix[, z_names, drop = FALSE], configuration$clipping$z_row
)
y_train_private <- clip_scalar(
  train[[outcome]] - y_mean, configuration$clipping$y
)
y_test <- test[[outcome]]

r_squared <- function(observed, predicted) {
  1 - sum((observed - predicted)^2) /
    sum((observed - mean(observed))^2)
}

rmse <- function(observed, predicted) {
  sqrt(mean((observed - predicted)^2))
}

reuse_accountant <- if (grepl("rdp", source_label, fixed = TRUE)) {
  "rdp"
} else {
  "basic"
}
repetitions <- as.integer(configuration$repetitions)
delta_1 <- configuration$delta_1
delta_2 <- configuration$delta_2

runs <- list()
run_id <- 1L
group_id <- 0L

for (setting_id in seq_len(nrow(best_settings))) {
  setting <- best_settings[setting_id, , drop = FALSE]
  group_id <- group_id + 1L
  private_rounds <- as.integer(setting$rounds)
  eta <- setting$eta
  epsilon_1 <- setting$epsilon_1
  epsilon_2 <- setting$epsilon_2
  data_mode <- setting$data_mode

  if (setting$method == "dp_x_only") {
    for (rep_id in seq_len(repetitions)) {
      # Common random numbers across clipping candidates within this group.
      seed <- 700000L + group_id * 10000L + rep_id
      for (clip_multiplier_x in clip_multipliers) {
        gradient_clip_x <- configuration$clipping$gradient_x_only *
          clip_multiplier_x
        fit <- fit_dp_x_only(
          y = y_train_private, x = x_train,
          epsilon = epsilon_1, delta = delta_1,
          rounds = private_rounds, eta = eta,
          beta_radius = configuration$clipping$beta_x_only,
          gradient_clip = gradient_clip_x,
          data_mode = data_mode, seed = seed,
          privacy_accountant = reuse_accountant
        )
        validation_prediction <- y_mean +
          as.numeric(x_validation %*% fit$beta_x)
        test_prediction <- y_mean + as.numeric(x_test %*% fit$beta_x)
        runs[[run_id]] <- data.frame(
          method = setting$method,
          data_mode = data_mode,
          budget_pattern = setting$budget_pattern,
          privacy_accountant = fit$privacy_accountant,
          rounds = private_rounds,
          eta_multiplier = setting$eta_multiplier,
          eta = eta,
          epsilon_1 = epsilon_1,
          epsilon_2 = NA_real_,
          repetition = rep_id,
          seed = seed,
          gradient_clip_multiplier_x = clip_multiplier_x,
          gradient_clip_multiplier_z = NA_real_,
          gradient_clip_x = gradient_clip_x,
          gradient_clip_z = NA_real_,
          validation_r2 = r_squared(
            validation[[outcome]], validation_prediction
          ),
          validation_rmse = rmse(
            validation[[outcome]], validation_prediction
          ),
          r2 = r_squared(y_test, test_prediction),
          rmse = rmse(y_test, test_prediction),
          mean_gradient_x_clip_fraction =
            mean(fit$diagnostics$gradient_clip_fraction),
          mean_gradient_z_clip_fraction = NA_real_,
          mean_gradient_x_noise_sd =
            mean(fit$diagnostics$gradient_noise_sd),
          mean_gradient_z_noise_sd = NA_real_,
          any_beta_projection = any(fit$diagnostics$beta_projection)
        )
        run_id <- run_id + 1L
      }
    }
  } else if (setting$method == "interactive_dp_x_plus_z") {
    for (rep_id in seq_len(repetitions)) {
      seed <- 800000L + group_id * 10000L + rep_id
      for (clip_id in seq_len(nrow(interactive_clip_grid))) {
        clip_pair <- interactive_clip_grid[clip_id, , drop = FALSE]
        gradient_clip_x <- configuration$clipping$gradient_x *
          clip_pair$gradient_clip_multiplier_x
        gradient_clip_z <- configuration$clipping$gradient_z *
          clip_pair$gradient_clip_multiplier_z
        fit <- fit_interactive_dp(
          y = y_train_private, x = x_train, z = z_train,
          epsilon_1 = epsilon_1, delta_1 = delta_1,
          epsilon_2 = epsilon_2, delta_2 = delta_2,
          rounds = private_rounds, eta = eta,
          beta_radius_x = configuration$clipping$beta_x,
          beta_radius_z = configuration$clipping$beta_z,
          gradient_clip_x = gradient_clip_x,
          gradient_clip_z = gradient_clip_z,
          message_clip_xy = configuration$clipping$message_xy,
          message_clip_z = configuration$clipping$message_z,
          data_mode = data_mode, seed = seed,
          privacy_accountant = reuse_accountant
        )
        validation_prediction <- y_mean +
          as.numeric(x_validation %*% fit$beta_x) +
          as.numeric(z_validation %*% fit$beta_z)
        test_prediction <- y_mean +
          as.numeric(x_test %*% fit$beta_x) +
          as.numeric(z_test %*% fit$beta_z)
        runs[[run_id]] <- data.frame(
          method = setting$method,
          data_mode = data_mode,
          budget_pattern = setting$budget_pattern,
          privacy_accountant = fit$privacy_accountant,
          rounds = private_rounds,
          eta_multiplier = setting$eta_multiplier,
          eta = eta,
          epsilon_1 = epsilon_1,
          epsilon_2 = epsilon_2,
          repetition = rep_id,
          seed = seed,
          gradient_clip_multiplier_x =
            clip_pair$gradient_clip_multiplier_x,
          gradient_clip_multiplier_z =
            clip_pair$gradient_clip_multiplier_z,
          gradient_clip_x = gradient_clip_x,
          gradient_clip_z = gradient_clip_z,
          validation_r2 = r_squared(
            validation[[outcome]], validation_prediction
          ),
          validation_rmse = rmse(
            validation[[outcome]], validation_prediction
          ),
          r2 = r_squared(y_test, test_prediction),
          rmse = rmse(y_test, test_prediction),
          mean_gradient_x_clip_fraction =
            mean(fit$diagnostics$gradient_x_clip_fraction),
          mean_gradient_z_clip_fraction =
            mean(fit$diagnostics$gradient_z_clip_fraction),
          mean_gradient_x_noise_sd =
            mean(fit$diagnostics$gradient_x_noise_sd),
          mean_gradient_z_noise_sd =
            mean(fit$diagnostics$gradient_z_noise_sd),
          any_beta_projection = any(c(
            fit$diagnostics$beta_x_projection,
            fit$diagnostics$beta_z_projection
          ))
        )
        run_id <- run_id + 1L
      }
    }
  }
  message(sprintf(
    "Completed clipping group %d/%d: %s, %s, epsilon_1=%g",
    setting_id, nrow(best_settings), setting$method, data_mode, epsilon_1
  ))
}

runs <- do.call(rbind, runs)
runs_path <- file.path(
  result_dir, paste0("clipping_tuning_runs_", source_label, ".csv")
)
write.csv(runs, runs_path, row.names = FALSE)

summarize_candidate <- function(group) {
  data.frame(
    n_repetitions = nrow(group),
    mean_validation_r2 = mean(group$validation_r2),
    sd_validation_r2 = sd(group$validation_r2),
    mean_r2 = mean(group$r2),
    sd_r2 = sd(group$r2),
    mean_validation_rmse = mean(group$validation_rmse),
    mean_rmse = mean(group$rmse),
    mean_gradient_x_clip_fraction =
      mean(group$mean_gradient_x_clip_fraction),
    mean_gradient_z_clip_fraction = if (
      all(is.na(group$mean_gradient_z_clip_fraction))
    ) NA_real_ else mean(group$mean_gradient_z_clip_fraction, na.rm = TRUE),
    mean_gradient_x_noise_sd = mean(group$mean_gradient_x_noise_sd),
    mean_gradient_z_noise_sd = if (
      all(is.na(group$mean_gradient_z_noise_sd))
    ) NA_real_ else mean(group$mean_gradient_z_noise_sd, na.rm = TRUE),
    beta_projection_rate = mean(group$any_beta_projection)
  )
}

candidate_keys <- interaction(
  runs$method, runs$data_mode, runs$budget_pattern,
  runs$privacy_accountant, runs$rounds, runs$eta,
  runs$epsilon_1,
  ifelse(is.na(runs$epsilon_2), "NA", runs$epsilon_2),
  runs$gradient_clip_multiplier_x,
  ifelse(
    is.na(runs$gradient_clip_multiplier_z),
    "NA", runs$gradient_clip_multiplier_z
  ),
  drop = TRUE
)
summary_rows <- lapply(split(runs, candidate_keys), function(group) {
  cbind(
    group[1, c(
      "method", "data_mode", "budget_pattern", "privacy_accountant",
      "rounds", "eta_multiplier", "eta", "epsilon_1", "epsilon_2",
      "gradient_clip_multiplier_x", "gradient_clip_multiplier_z",
      "gradient_clip_x", "gradient_clip_z"
    )],
    summarize_candidate(group)
  )
})
summary_results <- do.call(rbind, summary_rows)
row.names(summary_results) <- NULL
summary_path <- file.path(
  result_dir, paste0("clipping_tuning_summary_", source_label, ".csv")
)
write.csv(summary_results, summary_path, row.names = FALSE)

selection_keys <- interaction(
  summary_results$method, summary_results$data_mode,
  summary_results$budget_pattern, summary_results$epsilon_1,
  ifelse(is.na(summary_results$epsilon_2), "NA", summary_results$epsilon_2),
  drop = TRUE
)
best_results <- do.call(rbind, lapply(
  split(summary_results, selection_keys),
  function(group) group[which.max(group$mean_validation_r2), , drop = FALSE]
))
row.names(best_results) <- NULL
best_output_path <- file.path(
  result_dir, paste0("clipping_tuning_best_", source_label, ".csv")
)
write.csv(best_results, best_output_path, row.names = FALSE)

baseline_results <- summary_results[
  summary_results$gradient_clip_multiplier_x == 1 &
    (is.na(summary_results$gradient_clip_multiplier_z) |
       summary_results$gradient_clip_multiplier_z == 1),
  ,
  drop = FALSE
]
comparison <- merge(
  baseline_results,
  best_results,
  by = c(
    "method", "data_mode", "budget_pattern", "privacy_accountant",
    "rounds", "eta_multiplier", "eta", "epsilon_1", "epsilon_2"
  ),
  suffixes = c("_baseline", "_tuned"),
  all = FALSE
)
comparison$validation_r2_gain <-
  comparison$mean_validation_r2_tuned -
  comparison$mean_validation_r2_baseline
comparison$test_r2_gain <-
  comparison$mean_r2_tuned - comparison$mean_r2_baseline
comparison_path <- file.path(
  result_dir, paste0("clipping_tuning_comparison_", source_label, ".csv")
)
write.csv(comparison, comparison_path, row.names = FALSE)

cat("Wrote:\n")
cat("  ", runs_path, "\n", sep = "")
cat("  ", summary_path, "\n", sep = "")
cat("  ", best_output_path, "\n", sep = "")
cat("  ", comparison_path, "\n", sep = "")
