#!/usr/bin/env Rscript

# NHANES MVP experiment:
#   1. DP regression using only (Y, X) at the MEC server.
#   2. Interactive DP regression using (Y, X | Z).
# Each is run with disjoint roundwise sample splitting and with repeated reuse
# of the training sample under equal total privacy accounting.
#
# Usage:
#   Rscript scripts/05_run_dp_mvp.R --smoke
#   Rscript scripts/05_run_dp_mvp.R --medium
#   Rscript scripts/05_run_dp_mvp.R --medium --rdp
#   Rscript scripts/05_run_dp_mvp.R --medium --rdp --expanded
#   Rscript scripts/05_run_dp_mvp.R --full

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else
  "scripts/05_run_dp_mvp.R"
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
root_dir <- dirname(script_dir)
source(file.path(script_dir, "04_dp_mvp_algorithms.R"))

args <- commandArgs(trailingOnly = TRUE)
run_size <- if ("--full" %in% args) {
  "full"
} else if ("--medium" %in% args) {
  "medium"
} else {
  "smoke"
}
reuse_accountant <- if ("--rdp" %in% args) "rdp" else "basic"
expanded_grid <- "--expanded" %in% args
output_label <- paste(
  c(
    run_size,
    if (reuse_accountant == "rdp") "rdp",
    if (expanded_grid) "expanded"
  ),
  collapse = "_"
)
reuse_accountant_label <- if (reuse_accountant == "rdp") {
  "reuse (RDP)"
} else {
  "reuse (basic)"
}

processed_dir <- file.path(root_dir, "data", "processed")
result_dir <- file.path(root_dir, "results", "dp_mvp")
figure_dir <- file.path(root_dir, "figures")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

outcome <- "SBP_avg"
x_names <- c(
  "bmi", "waist", "pulse", "total_chol", "hdl_chol",
  "triglycerides", "hba1c", "creatinine"
)
z_prefixes <- c(
  "age", "income_poverty_ratio", "physically_active", "bp_med_use",
  "sex_", "race_eth_", "education_", "smoking_status_", "alcohol_use_"
)

read_split <- function(name) {
  read.csv(file.path(processed_dir, paste0(name, "_imputed.csv")),
           check.names = FALSE)
}

train <- read_split("train")
validation <- read_split("val")
test <- read_split("test")

all_features <- setdiff(names(train), c("SEQN", outcome))
z_names <- all_features[
  vapply(all_features, function(nm) {
    any(nm == z_prefixes | startsWith(nm, z_prefixes))
  }, logical(1))
]
stopifnot(all(x_names %in% all_features), length(z_names) > 0)
stopifnot(length(intersect(x_names, z_names)) == 0)
stopifnot(setequal(c(x_names, z_names), all_features))

# The existing files already use training-only preprocessing for continuous
# variables. We additionally center and scale every encoded feature so the
# no-intercept algorithms operate on comparable coordinates. This fixed
# preparation is outside the MVP's formal DP mechanism.
feature_means <- colMeans(train[, all_features, drop = FALSE])
feature_sds <- vapply(
  train[, all_features, drop = FALSE], sd, numeric(1)
)
feature_sds[!is.finite(feature_sds) | feature_sds < 1e-8] <- 1
y_mean <- mean(train[[outcome]])

transform_features <- function(data) {
  m <- sweep(as.matrix(data[, all_features, drop = FALSE]), 2, feature_means, "-")
  sweep(m, 2, feature_sds, "/")
}

train_matrix <- transform_features(train)
validation_matrix <- transform_features(validation)
test_matrix <- transform_features(test)

x_train_raw <- train_matrix[, x_names, drop = FALSE]
z_train_raw <- train_matrix[, z_names, drop = FALSE]
x_validation_raw <- validation_matrix[, x_names, drop = FALSE]
z_validation_raw <- validation_matrix[, z_names, drop = FALSE]
x_test_raw <- test_matrix[, x_names, drop = FALSE]
z_test_raw <- test_matrix[, z_names, drop = FALSE]

y_train_centered <- train[[outcome]] - y_mean
y_validation_centered <- validation[[outcome]] - y_mean
y_test <- test[[outcome]]

q_value <- function(x, probability = 0.99, floor_value = 1e-6) {
  max(floor_value, as.numeric(quantile(
    x, probability, names = FALSE, type = 8, na.rm = TRUE
  )))
}

ols_coefficients <- function(x, y, intercept = FALSE) {
  design <- as.matrix(x)
  if (intercept) {
    design <- cbind("(Intercept)" = 1, design)
  }
  fit <- lm.fit(design, y)
  if (fit$rank != ncol(design) || any(!is.finite(fit$coefficients))) {
    stop("OLS design is rank deficient.")
  }
  as.numeric(fit$coefficients)
}

r_squared <- function(observed, predicted) {
  1 - sum((observed - predicted)^2) /
    sum((observed - mean(observed))^2)
}

rmse <- function(observed, predicted) sqrt(mean((observed - predicted)^2))

row_norms <- function(x) sqrt(rowSums(as.matrix(x)^2))

# Fixed clipping constants are selected once from the development/validation
# split and then frozen for every private training run.
x_row_clip <- q_value(row_norms(x_validation_raw))
z_row_clip <- q_value(row_norms(z_validation_raw))
y_clip <- q_value(abs(y_validation_centered))

x_train <- clip_l2_rows(x_train_raw, x_row_clip)
z_train <- clip_l2_rows(z_train_raw, z_row_clip)
x_validation <- clip_l2_rows(x_validation_raw, x_row_clip)
z_validation <- clip_l2_rows(z_validation_raw, z_row_clip)
x_test <- clip_l2_rows(x_test_raw, x_row_clip)
z_test <- clip_l2_rows(z_test_raw, z_row_clip)
y_train_private <- clip_scalar(y_train_centered, y_clip)

# Validation-only pilot values determine projection radii, gradient clipping,
# residual-message clipping, and a stable fixed step size.
beta_x_pilot <- ols_coefficients(x_validation, y_validation_centered)
joint_validation <- cbind(x_validation, z_validation)
beta_joint_pilot <- ols_coefficients(
  joint_validation, y_validation_centered
)
d_x <- ncol(x_train)
beta_x_joint_pilot <- beta_joint_pilot[seq_len(d_x)]
beta_z_joint_pilot <- beta_joint_pilot[-seq_len(d_x)]

beta_radius_x_only <- max(1, 1.25 * sqrt(sum(beta_x_pilot^2)))
beta_radius_x <- max(1, 1.25 * sqrt(sum(beta_x_joint_pilot^2)))
beta_radius_z <- max(1, 1.25 * sqrt(sum(beta_z_joint_pilot^2)))

validation_y_clipped <- clip_scalar(y_validation_centered, y_clip)
gradient_x_zero <- x_validation * (-validation_y_clipped)
gradient_x_pilot <- x_validation * as.numeric(
  x_validation %*% beta_x_pilot - validation_y_clipped
)
gradient_clip_x_only <- max(
  q_value(row_norms(gradient_x_zero)),
  q_value(row_norms(gradient_x_pilot))
)

joint_residual_pilot <- as.numeric(
  x_validation %*% beta_x_joint_pilot +
    z_validation %*% beta_z_joint_pilot -
    validation_y_clipped
)
gradient_clip_x <- max(
  q_value(row_norms(gradient_x_zero)),
  q_value(row_norms(x_validation * joint_residual_pilot))
)
gradient_clip_z <- max(
  q_value(row_norms(z_validation * (-validation_y_clipped))),
  q_value(row_norms(z_validation * joint_residual_pilot))
)
message_clip_xy <- q_value(abs(
  as.numeric(x_validation %*% beta_x_joint_pilot) -
    validation_y_clipped
))
message_clip_z <- q_value(abs(
  as.numeric(z_validation %*% beta_z_joint_pilot)
))

largest_eigenvalue <- function(x) {
  max(eigen(crossprod(x) / nrow(x), symmetric = TRUE,
            only.values = TRUE)$values)
}
eta_x_only <- 0.45 / max(1e-6, largest_eigenvalue(x_validation))
eta_interactive <- 0.45 / max(
  1e-6, largest_eigenvalue(joint_validation)
)

# The non-private references are ordinary least-squares fits with an intercept,
# using the un-clipped predictors and outcome. They have no ridge penalty and
# are intended as conventional predictive baselines, not mechanism controls.
beta_x_reference <- ols_coefficients(
  x_train_raw, train[[outcome]], intercept = TRUE
)
beta_joint_reference <- ols_coefficients(
  cbind(x_train_raw, z_train_raw), train[[outcome]], intercept = TRUE
)

ols_predict <- function(beta, x) {
  as.numeric(cbind(1, as.matrix(x)) %*% beta)
}

prediction_x_reference <- ols_predict(beta_x_reference, x_test_raw)
prediction_joint_reference <- ols_predict(
  beta_joint_reference, cbind(x_test_raw, z_test_raw)
)
prediction_x_reference_validation <- ols_predict(
  beta_x_reference, x_validation_raw
)
prediction_joint_reference_validation <- ols_predict(
  beta_joint_reference, cbind(x_validation_raw, z_validation_raw)
)

reference_results <- data.frame(
  method = c("nonprivate_x_only", "nonprivate_x_plus_z"),
  estimator = "ordinary_least_squares",
  validation_r2 = c(
    r_squared(validation[[outcome]], prediction_x_reference_validation),
    r_squared(validation[[outcome]], prediction_joint_reference_validation)
  ),
  validation_rmse = c(
    rmse(validation[[outcome]], prediction_x_reference_validation),
    rmse(validation[[outcome]], prediction_joint_reference_validation)
  ),
  r2 = c(
    r_squared(y_test, prediction_x_reference),
    r_squared(y_test, prediction_joint_reference)
  ),
  rmse = c(
    rmse(y_test, prediction_x_reference),
    rmse(y_test, prediction_joint_reference)
  )
)
write.csv(reference_results,
          file.path(result_dir, "nonprivate_references.csv"),
          row.names = FALSE)

if (run_size == "smoke") {
  control_rounds <- 2L
  private_round_grid <- 2L
  private_eta_multipliers <- 1
  repetitions <- 2L
  budget_grid <- data.frame(
    epsilon_1 = c(2, 4),
    epsilon_2 = c(2, 4),
    budget_pattern = "symmetric"
  )
} else if (run_size == "medium") {
  control_rounds <- 2L
  private_round_grid <- if (expanded_grid) {
    c(2L, 5L, 10L, 15L, 25L, 40L)
  } else {
    c(2L, 5L, 10L, 15L)
  }
  private_eta_multipliers <- if (expanded_grid) {
    c(0.5, 1, 1.5, 2, 3, 4, 5, 6)
  } else {
    1
  }
  repetitions <- 20L
  eps <- c(0.5, 1, 2, 4, 8)
  budget_grid <- data.frame(
    epsilon_1 = eps, epsilon_2 = eps,
    budget_pattern = "symmetric"
  )
} else {
  control_rounds <- 5L
  private_round_grid <- 5L
  private_eta_multipliers <- 1
  repetitions <- 50L
  eps <- c(0.5, 1, 2, 4, 8)
  budget_grid <- rbind(
    data.frame(epsilon_1 = eps, epsilon_2 = eps,
               budget_pattern = "symmetric"),
    data.frame(epsilon_1 = eps[-length(eps)],
               epsilon_2 = eps[-1],
               budget_pattern = "mec_more_private"),
    data.frame(epsilon_1 = eps[-1],
               epsilon_2 = eps[-length(eps)],
               budget_pattern = "interview_more_private")
  )
}
rounds <- control_rounds
delta_1 <- 1e-5
delta_2 <- 1e-5
data_modes <- c("split", "reuse")

# Noise-free optimization controls retain feature/outcome clipping, gradient
# clipping, message clipping, coefficient projection, and the same block
# schedules. Only Gaussian noise is disabled.
optimization_controls <- list()
optimization_paths <- list()
diagnostics_x <- list()
diagnostics_joint <- list()
control_id <- 1L
control_path_id <- 1L
diagnostic_x_id <- 1L
diagnostic_joint_id <- 1L

for (data_mode in data_modes) {
  control_seed_x <- 310000L + match(data_mode, data_modes)
  control_x <- fit_dp_x_only(
    y = y_train_private, x = x_train,
    epsilon = 1, delta = delta_1,
    rounds = rounds, eta = eta_x_only,
    beta_radius = beta_radius_x_only,
    gradient_clip = gradient_clip_x_only,
    data_mode = data_mode, seed = control_seed_x, private = FALSE
  )
  prediction_x_validation <- y_mean +
    as.numeric(x_validation %*% control_x$beta_x)
  prediction_x_test <- y_mean + as.numeric(x_test %*% control_x$beta_x)
  optimization_controls[[control_id]] <- data.frame(
    method = "x_only", data_mode = data_mode,
    rounds = rounds, eta = eta_x_only,
    validation_r2 = r_squared(validation[[outcome]], prediction_x_validation),
    test_r2 = r_squared(y_test, prediction_x_test),
    test_rmse = rmse(y_test, prediction_x_test)
  )
  control_id <- control_id + 1L
  control_path_predictions <- vapply(seq_len(rounds), function(k) {
    y_mean + as.numeric(x_test %*% control_x$beta_x_path[k, ])
  }, numeric(nrow(x_test)))
  optimization_paths[[control_path_id]] <- data.frame(
    method = "x_only", data_mode = data_mode,
    round = seq_len(rounds),
    test_r2 = apply(
      control_path_predictions, 2, function(p) r_squared(y_test, p)
    )
  )
  control_path_id <- control_path_id + 1L
  diagnostics_x[[diagnostic_x_id]] <- cbind(
    data.frame(
      method = "x_only", data_mode = data_mode, private = FALSE,
      rounds = control_rounds, privacy_accountant = "none",
      eta_multiplier = 1, eta = eta_x_only,
      epsilon_1 = NA_real_, repetition = 0L
    ),
    control_x$diagnostics
  )
  diagnostic_x_id <- diagnostic_x_id + 1L

  control_seed_joint <- 320000L + match(data_mode, data_modes)
  control_joint <- fit_interactive_dp(
    y = y_train_private, x = x_train, z = z_train,
    epsilon_1 = 1, delta_1 = delta_1,
    epsilon_2 = 1, delta_2 = delta_2,
    rounds = rounds, eta = eta_interactive,
    beta_radius_x = beta_radius_x,
    beta_radius_z = beta_radius_z,
    gradient_clip_x = gradient_clip_x,
    gradient_clip_z = gradient_clip_z,
    message_clip_xy = message_clip_xy,
    message_clip_z = message_clip_z,
    data_mode = data_mode, seed = control_seed_joint, private = FALSE
  )
  prediction_joint_validation <- y_mean +
    as.numeric(x_validation %*% control_joint$beta_x) +
    as.numeric(z_validation %*% control_joint$beta_z)
  prediction_joint_test <- y_mean +
    as.numeric(x_test %*% control_joint$beta_x) +
    as.numeric(z_test %*% control_joint$beta_z)
  optimization_controls[[control_id]] <- data.frame(
    method = "interactive_x_plus_z", data_mode = data_mode,
    rounds = rounds, eta = eta_interactive,
    validation_r2 = r_squared(
      validation[[outcome]], prediction_joint_validation
    ),
    test_r2 = r_squared(y_test, prediction_joint_test),
    test_rmse = rmse(y_test, prediction_joint_test)
  )
  control_id <- control_id + 1L
  control_path_predictions <- vapply(seq_len(rounds), function(k) {
    y_mean +
      as.numeric(x_test %*% control_joint$beta_x_path[k, ]) +
      as.numeric(z_test %*% control_joint$beta_z_path[k, ])
  }, numeric(nrow(x_test)))
  optimization_paths[[control_path_id]] <- data.frame(
    method = "interactive_x_plus_z", data_mode = data_mode,
    round = seq_len(rounds),
    test_r2 = apply(
      control_path_predictions, 2, function(p) r_squared(y_test, p)
    )
  )
  control_path_id <- control_path_id + 1L
  diagnostics_joint[[diagnostic_joint_id]] <- cbind(
    data.frame(
      method = "interactive_x_plus_z", data_mode = data_mode,
      private = FALSE, rounds = control_rounds,
      privacy_accountant = "none",
      eta_multiplier = 1, eta = eta_interactive,
      epsilon_1 = NA_real_, epsilon_2 = NA_real_,
      budget_pattern = "noise_free", repetition = 0L
    ),
    control_joint$diagnostics
  )
  diagnostic_joint_id <- diagnostic_joint_id + 1L
}

optimization_controls <- do.call(rbind, optimization_controls)
optimization_paths <- do.call(rbind, optimization_paths)
write.csv(
  optimization_controls,
  file.path(result_dir, paste0("optimization_controls_", output_label, ".csv")),
  row.names = FALSE
)
write.csv(
  optimization_paths,
  file.path(result_dir, paste0("optimization_paths_", output_label, ".csv")),
  row.names = FALSE
)

# Validation-only optimization grid. This diagnoses under-training without
# selecting anything from the held-out test outcomes. It is deliberately
# noise-free: the goal is to find whether the update equations can reach their
# clipped non-private targets before privacy noise is introduced.
tuning_round_grid <- if (expanded_grid) {
  c(1L, 2L, 3L, 5L, 8L, 10L, 15L, 25L, 40L)
} else {
  c(1L, 2L, 3L, 5L, 8L, 10L, 15L)
}
tuning_eta_multipliers <- if (expanded_grid) {
  c(0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6)
} else {
  c(0.5, 1, 1.5)
}
tuning_results <- list()
tuning_id <- 1L

for (data_mode in data_modes) {
  for (tuning_rounds in tuning_round_grid) {
    for (eta_multiplier in tuning_eta_multipliers) {
      fit_tuning_x <- fit_dp_x_only(
        y = y_train_private, x = x_train,
        epsilon = 1, delta = delta_1,
        rounds = tuning_rounds,
        eta = eta_x_only * eta_multiplier,
        beta_radius = beta_radius_x_only,
        gradient_clip = gradient_clip_x_only,
        data_mode = data_mode,
        seed = 410000L + tuning_rounds * 100L +
          round(eta_multiplier * 10) + match(data_mode, data_modes),
        private = FALSE
      )
      validation_prediction <- y_mean +
        as.numeric(x_validation %*% fit_tuning_x$beta_x)
      tuning_results[[tuning_id]] <- data.frame(
        method = "x_only", data_mode = data_mode,
        rounds = tuning_rounds, eta_multiplier = eta_multiplier,
        eta = eta_x_only * eta_multiplier,
        validation_r2 = r_squared(
          validation[[outcome]], validation_prediction
        ),
        mean_gradient_clip_fraction = mean(
          fit_tuning_x$diagnostics$gradient_clip_fraction
        ),
        any_beta_projection = any(
          fit_tuning_x$diagnostics$beta_projection
        )
      )
      tuning_id <- tuning_id + 1L

      fit_tuning_joint <- fit_interactive_dp(
        y = y_train_private, x = x_train, z = z_train,
        epsilon_1 = 1, delta_1 = delta_1,
        epsilon_2 = 1, delta_2 = delta_2,
        rounds = tuning_rounds,
        eta = eta_interactive * eta_multiplier,
        beta_radius_x = beta_radius_x,
        beta_radius_z = beta_radius_z,
        gradient_clip_x = gradient_clip_x,
        gradient_clip_z = gradient_clip_z,
        message_clip_xy = message_clip_xy,
        message_clip_z = message_clip_z,
        data_mode = data_mode,
        seed = 420000L + tuning_rounds * 100L +
          round(eta_multiplier * 10) + match(data_mode, data_modes),
        private = FALSE
      )
      validation_prediction <- y_mean +
        as.numeric(x_validation %*% fit_tuning_joint$beta_x) +
        as.numeric(z_validation %*% fit_tuning_joint$beta_z)
      tuning_results[[tuning_id]] <- data.frame(
        method = "interactive_x_plus_z", data_mode = data_mode,
        rounds = tuning_rounds, eta_multiplier = eta_multiplier,
        eta = eta_interactive * eta_multiplier,
        validation_r2 = r_squared(
          validation[[outcome]], validation_prediction
        ),
        mean_gradient_clip_fraction = mean(c(
          fit_tuning_joint$diagnostics$gradient_x_clip_fraction,
          fit_tuning_joint$diagnostics$gradient_z_clip_fraction
        )),
        any_beta_projection = any(c(
          fit_tuning_joint$diagnostics$beta_x_projection,
          fit_tuning_joint$diagnostics$beta_z_projection
        ))
      )
      tuning_id <- tuning_id + 1L
    }
  }
}

tuning_results <- do.call(rbind, tuning_results)
write.csv(
  tuning_results,
  file.path(
    result_dir, paste0("optimization_tuning_grid_", output_label, ".csv")
  ),
  row.names = FALSE
)

best_tuning_rows <- do.call(rbind, lapply(
  split(tuning_results, interaction(
    tuning_results$method, tuning_results$data_mode, drop = TRUE
  )),
  function(group) group[which.max(group$validation_r2), , drop = FALSE]
))
row.names(best_tuning_rows) <- NULL
write.csv(
  best_tuning_rows,
  file.path(
    result_dir, paste0("optimization_tuning_best_", output_label, ".csv")
  ),
  row.names = FALSE
)

results <- list()
paths <- list()
result_id <- 1L
path_id <- 1L
total_runs <- repetitions * length(data_modes) *
  length(private_round_grid) *
  length(private_eta_multipliers) *
  (length(unique(budget_grid$epsilon_1)) + nrow(budget_grid))
completed_runs <- 0L

for (rep_id in seq_len(repetitions)) {
  for (data_mode in data_modes) {
    for (private_rounds in private_round_grid) {
      for (eta_multiplier in private_eta_multipliers) {
        eta_id <- match(eta_multiplier, private_eta_multipliers)
      # X-only depends only on Server 1's privacy budget.
      for (epsilon_1 in sort(unique(budget_grid$epsilon_1))) {
        seed <- 100000L + rep_id * 1000000L +
          match(data_mode, data_modes) * 100000L +
          private_rounds * 100L + eta_id * 10L +
          match(epsilon_1, sort(unique(budget_grid$epsilon_1)))
        fit_x <- fit_dp_x_only(
          y = y_train_private, x = x_train,
          epsilon = epsilon_1, delta = delta_1,
          rounds = private_rounds,
          eta = eta_x_only * eta_multiplier,
          beta_radius = beta_radius_x_only,
          gradient_clip = gradient_clip_x_only,
          data_mode = data_mode, seed = seed,
          privacy_accountant = reuse_accountant
        )
        prediction_validation <- y_mean +
          as.numeric(x_validation %*% fit_x$beta_x)
        prediction <- y_mean + as.numeric(x_test %*% fit_x$beta_x)
        results[[result_id]] <- data.frame(
          method = "dp_x_only",
          data_mode = data_mode,
          budget_pattern = "server1_only",
          rounds = private_rounds,
          eta_multiplier = eta_multiplier,
          eta = eta_x_only * eta_multiplier,
          epsilon_1 = epsilon_1,
          epsilon_2 = NA_real_,
          delta_1 = delta_1,
          delta_2 = NA_real_,
          repetition = rep_id,
          seed = seed,
          privacy_accountant = fit_x$privacy_accountant,
          validation_r2 = r_squared(
            validation[[outcome]], prediction_validation
          ),
          validation_rmse = rmse(
            validation[[outcome]], prediction_validation
          ),
          r2 = r_squared(y_test, prediction),
          rmse = rmse(y_test, prediction),
          epsilon_1_event = fit_x$epsilon_event,
          epsilon_2_event = NA_real_,
          releases_per_participant_1 = fit_x$releases_per_participant,
          releases_per_participant_2 = NA_integer_
        )
        result_id <- result_id + 1L
        diagnostics_x[[diagnostic_x_id]] <- cbind(
          data.frame(
            method = "dp_x_only", data_mode = data_mode, private = TRUE,
            rounds = private_rounds,
            eta_multiplier = eta_multiplier,
            eta = eta_x_only * eta_multiplier,
            privacy_accountant = fit_x$privacy_accountant,
            epsilon_1 = epsilon_1, repetition = rep_id
          ),
          fit_x$diagnostics
        )
        diagnostic_x_id <- diagnostic_x_id + 1L

        if (rep_id == 1L && epsilon_1 == 2 && eta_multiplier == 1) {
          path_predictions <- vapply(seq_len(private_rounds), function(k) {
            y_mean + as.numeric(x_test %*% fit_x$beta_x_path[k, ])
          }, numeric(nrow(x_test)))
          paths[[path_id]] <- data.frame(
            method = "dp_x_only", data_mode = data_mode,
            rounds_total = private_rounds,
            eta_multiplier = eta_multiplier,
            epsilon_1 = epsilon_1, epsilon_2 = NA_real_,
            round = seq_len(private_rounds),
            r2 = apply(
              path_predictions, 2, function(p) r_squared(y_test, p)
            )
          )
          path_id <- path_id + 1L
        }
        completed_runs <- completed_runs + 1L
      }

      for (budget_id in seq_len(nrow(budget_grid))) {
        epsilon_1 <- budget_grid$epsilon_1[budget_id]
        epsilon_2 <- budget_grid$epsilon_2[budget_id]
        seed <- 200000L + rep_id * 1000000L +
          match(data_mode, data_modes) * 100000L +
          private_rounds * 100L + eta_id * 10L + budget_id
        fit_joint <- fit_interactive_dp(
          y = y_train_private, x = x_train, z = z_train,
          epsilon_1 = epsilon_1, delta_1 = delta_1,
          epsilon_2 = epsilon_2, delta_2 = delta_2,
          rounds = private_rounds,
          eta = eta_interactive * eta_multiplier,
          beta_radius_x = beta_radius_x,
          beta_radius_z = beta_radius_z,
          gradient_clip_x = gradient_clip_x,
          gradient_clip_z = gradient_clip_z,
          message_clip_xy = message_clip_xy,
          message_clip_z = message_clip_z,
          data_mode = data_mode, seed = seed,
          privacy_accountant = reuse_accountant
        )
        prediction_validation <- y_mean +
          as.numeric(x_validation %*% fit_joint$beta_x) +
          as.numeric(z_validation %*% fit_joint$beta_z)
        prediction <- y_mean +
          as.numeric(x_test %*% fit_joint$beta_x) +
          as.numeric(z_test %*% fit_joint$beta_z)
        results[[result_id]] <- data.frame(
          method = "interactive_dp_x_plus_z",
          data_mode = data_mode,
          budget_pattern = budget_grid$budget_pattern[budget_id],
          rounds = private_rounds,
          eta_multiplier = eta_multiplier,
          eta = eta_interactive * eta_multiplier,
          epsilon_1 = epsilon_1,
          epsilon_2 = epsilon_2,
          delta_1 = delta_1,
          delta_2 = delta_2,
          repetition = rep_id,
          seed = seed,
          privacy_accountant = fit_joint$privacy_accountant,
          validation_r2 = r_squared(
            validation[[outcome]], prediction_validation
          ),
          validation_rmse = rmse(
            validation[[outcome]], prediction_validation
          ),
          r2 = r_squared(y_test, prediction),
          rmse = rmse(y_test, prediction),
          epsilon_1_event = fit_joint$epsilon_1_event,
          epsilon_2_event = fit_joint$epsilon_2_event,
          releases_per_participant_1 =
            fit_joint$releases_per_participant_1,
          releases_per_participant_2 =
            fit_joint$releases_per_participant_2
        )
        result_id <- result_id + 1L
        diagnostics_joint[[diagnostic_joint_id]] <- cbind(
          data.frame(
            method = "interactive_dp_x_plus_z", data_mode = data_mode,
            private = TRUE, rounds = private_rounds,
            eta_multiplier = eta_multiplier,
            eta = eta_interactive * eta_multiplier,
            privacy_accountant = fit_joint$privacy_accountant,
            epsilon_1 = epsilon_1, epsilon_2 = epsilon_2,
            budget_pattern = budget_grid$budget_pattern[budget_id],
            repetition = rep_id
          ),
          fit_joint$diagnostics
        )
        diagnostic_joint_id <- diagnostic_joint_id + 1L

        if (rep_id == 1L && epsilon_1 == 2 && epsilon_2 == 2 &&
            eta_multiplier == 1) {
          path_predictions <- vapply(seq_len(private_rounds), function(k) {
            y_mean +
              as.numeric(x_test %*% fit_joint$beta_x_path[k, ]) +
              as.numeric(z_test %*% fit_joint$beta_z_path[k, ])
          }, numeric(nrow(x_test)))
          paths[[path_id]] <- data.frame(
            method = "interactive_dp_x_plus_z", data_mode = data_mode,
            rounds_total = private_rounds,
            eta_multiplier = eta_multiplier,
            epsilon_1 = epsilon_1, epsilon_2 = epsilon_2,
            round = seq_len(private_rounds),
            r2 = apply(
              path_predictions, 2, function(p) r_squared(y_test, p)
            )
          )
          path_id <- path_id + 1L
        }
        completed_runs <- completed_runs + 1L
      }
    }
    }
  }
  message(sprintf("Completed repetition %d/%d (%d/%d fits)",
                  rep_id, repetitions, completed_runs, total_runs))
}

results <- do.call(rbind, results)
write.csv(results, file.path(result_dir, paste0("runs_", output_label, ".csv")),
          row.names = FALSE)

if (length(paths)) {
  paths <- do.call(rbind, paths)
  write.csv(paths,
            file.path(result_dir, paste0("round_paths_", output_label, ".csv")),
            row.names = FALSE)
}

diagnostics_x <- do.call(rbind, diagnostics_x)
diagnostics_joint <- do.call(rbind, diagnostics_joint)
write.csv(
  diagnostics_x,
  file.path(
    result_dir, paste0("clipping_diagnostics_x_", output_label, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  diagnostics_joint,
  file.path(
    result_dir,
    paste0("clipping_diagnostics_interactive_", output_label, ".csv")
  ),
  row.names = FALSE
)

summarize_group <- function(group) {
  data.frame(
    n_repetitions = nrow(group),
    mean_validation_r2 = mean(group$validation_r2),
    sd_validation_r2 = if (nrow(group) > 1) {
      sd(group$validation_r2)
    } else {
      NA_real_
    },
    mean_validation_rmse = mean(group$validation_rmse),
    mean_r2 = mean(group$r2),
    sd_r2 = if (nrow(group) > 1) sd(group$r2) else NA_real_,
    q10_r2 = as.numeric(quantile(group$r2, 0.10, names = FALSE)),
    q90_r2 = as.numeric(quantile(group$r2, 0.90, names = FALSE)),
    mean_rmse = mean(group$rmse)
  )
}

group_keys <- interaction(
  results$method, results$data_mode, results$budget_pattern,
  results$privacy_accountant,
  results$rounds,
  results$eta_multiplier,
  results$epsilon_1,
  ifelse(is.na(results$epsilon_2), "NA", results$epsilon_2),
  drop = TRUE
)
summary_rows <- lapply(split(results, group_keys), function(group) {
  cbind(
    group[1, c("method", "data_mode", "budget_pattern",
               "privacy_accountant", "rounds",
               "eta_multiplier", "eta",
               "epsilon_1", "epsilon_2")],
    summarize_group(group)
  )
})
summary_results <- do.call(rbind, summary_rows)
row.names(summary_results) <- NULL
write.csv(summary_results,
          file.path(result_dir, paste0("summary_", output_label, ".csv")),
          row.names = FALSE)

# Select step size within each fixed round count using mean validation R2. This
# produces the round-sensitivity grid used in the main figure.
eta_selection_keys <- interaction(
  summary_results$method, summary_results$data_mode,
  summary_results$budget_pattern, summary_results$rounds,
  summary_results$epsilon_1,
  ifelse(is.na(summary_results$epsilon_2), "NA",
         summary_results$epsilon_2),
  drop = TRUE
)
best_eta_by_validation <- do.call(rbind, lapply(
  split(summary_results, eta_selection_keys),
  function(group) {
    group[which.max(group$mean_validation_r2), , drop = FALSE]
  }
))
row.names(best_eta_by_validation) <- NULL
write.csv(
  best_eta_by_validation,
  file.path(
    result_dir, paste0("best_eta_by_validation_", output_label, ".csv")
  ),
  row.names = FALSE
)

# Jointly select rounds and step size within each method, data mode, and privacy
# budget using mean validation R2 only. Test outcomes are attached after
# selection and never enter either choice.
selection_keys <- interaction(
  summary_results$method, summary_results$data_mode,
  summary_results$budget_pattern, summary_results$epsilon_1,
  ifelse(is.na(summary_results$epsilon_2), "NA",
         summary_results$epsilon_2),
  drop = TRUE
)
best_by_validation <- do.call(rbind, lapply(
  split(summary_results, selection_keys),
  function(group) {
    group[which.max(group$mean_validation_r2), , drop = FALSE]
  }
))
row.names(best_by_validation) <- NULL
write.csv(
  best_by_validation,
  file.path(
    result_dir, paste0("best_by_validation_", output_label, ".csv")
  ),
  row.names = FALSE
)

configuration <- list(
  run_size = run_size,
  output_label = output_label,
  reuse_accountant = reuse_accountant,
  n_train = nrow(train),
  n_validation = nrow(validation),
  n_test = nrow(test),
  outcome = outcome,
  x_features = x_names,
  z_features = z_names,
  control_rounds = control_rounds,
  private_round_grid = private_round_grid,
  private_eta_multipliers = private_eta_multipliers,
  repetitions = repetitions,
  delta_1 = delta_1,
  delta_2 = delta_2,
  clipping = list(
    x_row = x_row_clip, z_row = z_row_clip, y = y_clip,
    gradient_x_only = gradient_clip_x_only,
    gradient_x = gradient_clip_x, gradient_z = gradient_clip_z,
    message_xy = message_clip_xy, message_z = message_clip_z,
    beta_x_only = beta_radius_x_only,
    beta_x = beta_radius_x, beta_z = beta_radius_z
  ),
  step_size = list(
    x_only_nominal = eta_x_only,
    interactive_nominal = eta_interactive
  ),
  preprocessing_scope = paste(
    "Existing imputation/standardization plus encoded-feature centering,",
    "scaling, and validation-selected clipping are fixed outside the MVP",
    "DP mechanisms."
  ),
  reuse_accounting = if (reuse_accountant == "rdp") {
    paste(
      "Gaussian RDP composition across T or 2T releases, optimized over",
      "Renyi order and converted to the stated total (epsilon, delta)."
    )
  } else {
    "Basic composition across T or 2T releases."
  }
)
jsonlite::write_json(
  configuration,
  file.path(result_dir, paste0("configuration_", output_label, ".json")),
  pretty = TRUE, auto_unbox = TRUE
)

# Main plot: symmetric budgets only.
symmetric_joint <- subset(
  summary_results,
  method == "interactive_dp_x_plus_z" & budget_pattern == "symmetric"
)
x_only_summary <- subset(summary_results, method == "dp_x_only")
plot_summary <- best_eta_by_validation

plot_file <- file.path(figure_dir, paste0("dp_mvp_r2_", output_label, ".png"))
Sys.setenv(XDG_CACHE_HOME = tempdir())
dir.create(file.path(tempdir(), "fontconfig"), showWarnings = FALSE)
if (length(private_round_grid) > 1L) {
  png(plot_file, width = 1250, height = 920, res = 130, type = "cairo")
  old_par <- par(mfrow = c(2, 2), mar = c(4.2, 4.3, 3.2, 1.2))
  round_colors <- hcl.colors(length(private_round_grid), "Dark 3")
  round_pch <- c(15, 16, 17, 18, 8, 4, 3, 7)[
    seq_along(private_round_grid)
  ]
  panel_specs <- list(
    list(method = "dp_x_only", mode = "split",
         title = "DP X-only: split", reference = "nonprivate_x_only"),
    list(method = "dp_x_only", mode = "reuse",
         title = paste("DP X-only:", reuse_accountant_label),
         reference = "nonprivate_x_only"),
    list(method = "interactive_dp_x_plus_z", mode = "split",
         title = "Interactive X+Z: split",
         reference = "nonprivate_x_plus_z"),
    list(method = "interactive_dp_x_plus_z", mode = "reuse",
         title = paste("Interactive X+Z:", reuse_accountant_label),
         reference = "nonprivate_x_plus_z")
  )
  for (panel in panel_specs) {
    panel_data <- subset(
      plot_summary,
      method == panel$method & data_mode == panel$mode &
        (budget_pattern == "symmetric" | method == "dp_x_only")
    )
    reference_r2 <- reference_results$r2[
      reference_results$method == panel$reference
    ]
    plot(
      range(panel_data$epsilon_1),
      range(c(panel_data$mean_r2, reference_r2), finite = TRUE),
      type = "n", log = "x", xaxt = "n", xlab = expression(epsilon),
      ylab = expression("Mean test " * R^2), main = panel$title
    )
    axis(1, at = eps, labels = eps)
    abline(h = reference_r2, col = "#555555", lty = 3)
    for (round_id in seq_along(private_round_grid)) {
      round_value <- private_round_grid[round_id]
      round_data <- subset(panel_data, rounds == round_value)
      round_data <- round_data[order(round_data$epsilon_1), ]
      lines(
        round_data$epsilon_1, round_data$mean_r2,
        col = round_colors[round_id], pch = round_pch[round_id],
        type = "b", lwd = 2
      )
    }
    legend(
      "bottomright",
      legend = c(paste0("T = ", private_round_grid), "Non-private"),
      col = c(round_colors[seq_along(private_round_grid)], "#555555"),
      pch = c(round_pch, NA),
      lty = c(rep(1, length(private_round_grid)), 3),
      bty = "n", cex = 0.76
    )
  }
  par(old_par)
  dev.off()

  selected_plot_file <- file.path(
    figure_dir, paste0("dp_mvp_validation_selected_", output_label, ".png")
  )
  png(
    selected_plot_file, width = 1100, height = 760,
    res = 130, type = "cairo"
  )
  selected_joint <- subset(
    best_by_validation,
    method == "interactive_dp_x_plus_z" & budget_pattern == "symmetric"
  )
  selected_x <- subset(best_by_validation, method == "dp_x_only")
  selected_y <- c(selected_joint$mean_r2, selected_x$mean_r2,
                  reference_results$r2)
  plot(
    range(best_by_validation$epsilon_1),
    range(selected_y, finite = TRUE),
    type = "n", log = "x", xaxt = "n",
    xlab = expression("Total privacy budget " * epsilon),
    ylab = expression("Mean held-out test " * R^2),
    main = "Validation-selected rounds and step size"
  )
  axis(1, at = eps, labels = eps)
  abline(
    h = reference_results$r2[
      reference_results$method == "nonprivate_x_only"
    ], col = "#777777", lty = 2
  )
  abline(
    h = reference_results$r2[
      reference_results$method == "nonprivate_x_plus_z"
    ], col = "#222222", lty = 3
  )
  selected_series <- list(
    list(data = subset(selected_x, data_mode == "split"),
         color = "#1f77b4", pch = 16, lty = 1, label = "DP X-only: split"),
    list(data = subset(selected_x, data_mode == "reuse"),
         color = "#1f77b4", pch = 1, lty = 2,
         label = paste("DP X-only:", reuse_accountant_label)),
    list(data = subset(selected_joint, data_mode == "split"),
         color = "#d62728", pch = 17, lty = 1,
         label = "Interactive X+Z: split"),
    list(data = subset(selected_joint, data_mode == "reuse"),
         color = "#d62728", pch = 2, lty = 2,
         label = paste("Interactive X+Z:", reuse_accountant_label))
  )
  for (item in selected_series) {
    data <- item$data[order(item$data$epsilon_1), ]
    lines(
      data$epsilon_1, data$mean_r2, col = item$color,
      pch = item$pch, lty = item$lty, type = "b", lwd = 2
    )
  }
  legend(
    "bottomright",
    legend = c(
      vapply(selected_series, `[[`, character(1), "label"),
      "Non-private X-only", "Non-private X+Z"
    ),
    col = c(
      vapply(selected_series, `[[`, character(1), "color"),
      "#777777", "#222222"
    ),
    pch = c(vapply(selected_series, `[[`, numeric(1), "pch"), NA, NA),
    lty = c(vapply(selected_series, `[[`, numeric(1), "lty"), 2, 3),
    bty = "n", cex = 0.84
  )
  dev.off()
} else {
  png(plot_file, width = 1100, height = 720, res = 130, type = "cairo")
  all_eps <- sort(unique(c(
    symmetric_joint$epsilon_1, x_only_summary$epsilon_1
  )))
  y_values <- c(
    symmetric_joint$mean_r2, x_only_summary$mean_r2,
    reference_results$r2
  )
  plot(
    range(all_eps), range(y_values, finite = TRUE),
    type = "n", log = "x",
    xlab = expression("Total privacy budget " * epsilon),
    ylab = expression("Held-out test " * R^2),
    main = "NHANES MVP: private X-only vs interactive X+Z"
  )
  abline(
    h = reference_results$r2[
      reference_results$method == "nonprivate_x_only"
    ], col = "#666666", lty = 2
  )
  abline(
    h = reference_results$r2[
      reference_results$method == "nonprivate_x_plus_z"
    ], col = "#222222", lty = 3
  )
  series <- list(
    list(data = subset(x_only_summary, data_mode == "split"),
         color = "#1f77b4", pch = 16, lty = 1,
         label = "DP X-only: split"),
    list(data = subset(x_only_summary, data_mode == "reuse"),
         color = "#1f77b4", pch = 1, lty = 2,
         label = paste("DP X-only:", reuse_accountant_label)),
    list(data = subset(symmetric_joint, data_mode == "split"),
         color = "#d62728", pch = 17, lty = 1,
         label = "Interactive X+Z: split"),
    list(data = subset(symmetric_joint, data_mode == "reuse"),
         color = "#d62728", pch = 2, lty = 2,
         label = paste("Interactive X+Z:", reuse_accountant_label))
  )
  for (item in series) {
    data <- item$data[order(item$data$epsilon_1), ]
    lines(data$epsilon_1, data$mean_r2, col = item$color,
          pch = item$pch, lty = item$lty, type = "b", lwd = 2)
  }
  legend(
    "topleft",
    legend = c(
      vapply(series, `[[`, character(1), "label"),
      "Non-private X-only", "Non-private X+Z"
    ),
    col = c(
      vapply(series, `[[`, character(1), "color"),
      "#666666", "#222222"
    ),
    pch = c(vapply(series, `[[`, numeric(1), "pch"), NA, NA),
    lty = c(vapply(series, `[[`, numeric(1), "lty"), 2, 3),
    bty = "n", cex = 0.85, inset = c(0.01, 0.04)
  )
  dev.off()
}

# Noise-free convergence-control plot.
control_plot_file <- file.path(
  figure_dir,
  paste0("dp_mvp_optimization_controls_", output_label, ".png")
)
png(control_plot_file, width = 1100, height = 720, res = 130, type = "cairo")
control_y <- c(optimization_paths$test_r2, reference_results$r2)
plot(
  range(optimization_paths$round), range(control_y, finite = TRUE),
  type = "n", xlab = "Optimization round",
  ylab = expression("Held-out test " * R^2),
  main = "Noise-free optimization controls with fixed clipping"
)
abline(h = reference_results$r2[reference_results$method == "nonprivate_x_only"],
       col = "#666666", lty = 2)
abline(h = reference_results$r2[
  reference_results$method == "nonprivate_x_plus_z"
], col = "#222222", lty = 3)
control_series <- list(
  list(method = "x_only", mode = "split", color = "#1f77b4",
       pch = 16, lty = 1, label = "X-only: split"),
  list(method = "x_only", mode = "reuse", color = "#1f77b4",
       pch = 1, lty = 2, label = "X-only: reuse"),
  list(method = "interactive_x_plus_z", mode = "split", color = "#d62728",
       pch = 17, lty = 1, label = "Interactive X+Z: split"),
  list(method = "interactive_x_plus_z", mode = "reuse", color = "#d62728",
       pch = 2, lty = 2, label = "Interactive X+Z: reuse")
)
for (item in control_series) {
  data <- subset(
    optimization_paths,
    method == item$method & data_mode == item$mode
  )
  lines(data$round, data$test_r2, col = item$color, pch = item$pch,
        lty = item$lty, type = "b", lwd = 2)
}
legend(
  "topleft",
  legend = c(
    vapply(control_series, `[[`, character(1), "label"),
    "Non-private X-only", "Non-private X+Z"
  ),
  col = c(
    vapply(control_series, `[[`, character(1), "color"),
    "#666666", "#222222"
  ),
  pch = c(vapply(control_series, `[[`, numeric(1), "pch"), NA, NA),
  lty = c(vapply(control_series, `[[`, numeric(1), "lty"), 2, 3),
  bty = "n", cex = 0.85, inset = c(0.01, 0.04)
)
dev.off()

message("Non-private references:")
print(reference_results, row.names = FALSE)
message("Noise-free optimization controls:")
print(optimization_controls, row.names = FALSE)
message("Best validation-only optimization settings:")
print(best_tuning_rows, row.names = FALSE)
message("Private summary:")
print(summary_results, row.names = FALSE)
message("Validation-selected private configurations:")
print(best_by_validation, row.names = FALSE)
message("Wrote results to: ", normalizePath(result_dir))
message("Wrote figure to: ", normalizePath(plot_file))
message("Wrote optimization-control figure to: ",
        normalizePath(control_plot_file))
