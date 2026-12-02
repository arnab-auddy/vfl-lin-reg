#!/usr/bin/env Rscript

# NHANES asymmetric-budget experiment for the delayed paper schedule with L2 clipping.
#
# This varies the two server privacy budgets independently while retaining the
# communication schedule in fit_interactive_paper_split(). It is not the
# manuscript's separate one-way Algorithm 4, which is intended only for an
# extreme privacy-imbalance regime.
#
# Hyperparameters are selected separately in every (epsilon_yx, epsilon_z)
# cell using validation R-squared. Final summaries use fresh privacy-noise
# draws. Coefficient error is measured against non-private OLS fit on the full
# training sample using the same prepared design and outcome.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else
  "scripts/09_run_asymmetric_paper_schedule.R"
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
root_dir <- dirname(script_dir)
source(file.path(script_dir, "04_dp_mvp_algorithms.R"))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package 'jsonlite' is required.")
}

trailing_args <- commandArgs(trailingOnly = TRUE)
smoke_mode <- "--smoke" %in% trailing_args
profile_mode <- "--profiles" %in% trailing_args
artifact_arg <- grep("^--artifact-dir=", trailing_args, value = TRUE)
artifact_dir <- if (length(artifact_arg)) {
  sub("^--artifact-dir=", "", artifact_arg[[1]])
} else {
  ""
}
output_suffix <- if (profile_mode) {
  if (smoke_mode) "_profiles_smoke" else "_profiles"
} else if (smoke_mode) {
  "_smoke"
} else {
  ""
}

source_result_dir <- file.path(root_dir, "results", "dp_mvp")
if (nzchar(artifact_dir)) {
  artifact_dir <- normalizePath(artifact_dir, mustWork = FALSE)
  result_dir <- file.path(artifact_dir, "results")
  figure_dir <- file.path(artifact_dir, "figures")
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
} else {
  result_dir <- source_result_dir
  figure_dir <- file.path(root_dir, "figures")
}
processed_dir <- file.path(root_dir, "data", "processed")
configuration <- jsonlite::fromJSON(file.path(
  source_result_dir, "configuration_medium_rdp_expanded.json"
))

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
  train_matrix[, x_names, drop = FALSE],
  configuration$clipping$x_row
)
z_train <- clip_l2_rows(
  train_matrix[, z_names, drop = FALSE],
  configuration$clipping$z_row
)
x_validation <- clip_l2_rows(
  validation_matrix[, x_names, drop = FALSE],
  configuration$clipping$x_row
)
z_validation <- clip_l2_rows(
  validation_matrix[, z_names, drop = FALSE],
  configuration$clipping$z_row
)
x_test <- clip_l2_rows(
  test_matrix[, x_names, drop = FALSE],
  configuration$clipping$x_row
)
z_test <- clip_l2_rows(
  test_matrix[, z_names, drop = FALSE],
  configuration$clipping$z_row
)
y_train_private <- clip_scalar(
  train[[outcome]] - y_mean,
  configuration$clipping$y
)
y_test <- test[[outcome]]

r_squared <- function(observed, predicted) {
  1 - sum((observed - predicted)^2) /
    sum((observed - mean(observed))^2)
}

rmse <- function(observed, predicted) {
  sqrt(mean((observed - predicted)^2))
}

# The OLS target uses every training observation and exactly the same
# covariate/outcome parameterization as the private estimator.
ols_design <- cbind(x_train, z_train)
ols_fit <- lm.fit(x = ols_design, y = y_train_private)
if (ols_fit$rank != ncol(ols_design)) {
  stop("The matched OLS reference design is rank deficient.")
}
beta_ols <- as.numeric(ols_fit$coefficients)
if (any(!is.finite(beta_ols))) {
  stop("The matched OLS coefficient reference is not finite.")
}
beta_ols_x <- beta_ols[seq_along(x_names)]
beta_ols_z <- beta_ols[length(x_names) + seq_along(z_names)]

ols_reference <- data.frame(
  feature = c(x_names, z_names),
  server = c(rep("YX", length(x_names)), rep("Z", length(z_names))),
  beta_ols = beta_ols
)
write.csv(
  ols_reference,
  file.path(
    result_dir,
    paste0("asymmetric_ols_beta_reference", output_suffix, ".csv")
  ),
  row.names = FALSE
)

if (smoke_mode) {
  epsilon_grid <- c(0.5, 2)
  round_grid <- c(2L, 3L)
  eta_multiplier_grid <- c(0.5, 1)
  gradient_multiplier_grid <- c(0.125, 1)
  message_multiplier_grid <- c(0.25, 1)
  tuning_repetitions <- 2L
  final_repetitions <- 3L
} else {
  epsilon_grid <- c(0.5, 1, 2, 4, 8)
  round_grid <- c(2L, 3L, 5L, 8L, 10L, 15L)
  eta_multiplier_grid <- c(
    0.0625, 0.125, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6
  )
  gradient_multiplier_grid <- c(
    0.03125, 0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16
  )
  message_multiplier_grid <- c(
    0.00390625, 0.0078125, 0.015625, 0.03125,
    0.0625, 0.125, 0.25, 0.5, 1, 2
  )
  tuning_repetitions <- 10L
  final_repetitions <- 50L
}

# Once one server is nonprivate, increasing its clipping radius no longer
# increases privacy noise. Expand the clipping search so that the one-sided
# controls are not constrained by the private-grid upper boundary.
if (profile_mode && !smoke_mode) {
  gradient_multiplier_grid <- sort(unique(c(
    gradient_multiplier_grid, 16, 32
  )))
  message_multiplier_grid <- sort(unique(c(
    message_multiplier_grid, 4, 8
  )))
}

delta_yx <- configuration$delta_1
delta_z <- configuration$delta_2
eta_nominal <- configuration$step_size$interactive_nominal
anchor_gradient_x <- configuration$clipping$gradient_x
anchor_gradient_z <- configuration$clipping$gradient_z
anchor_message_xy <- configuration$clipping$message_xy
anchor_message_z <- configuration$clipping$message_z

if (profile_mode) {
  cell_grid <- rbind(
    data.frame(
      epsilon_yx = Inf, epsilon_z = epsilon_grid,
      finite_epsilon = epsilon_grid,
      path = "YX nonprivate", private_yx = FALSE, private_z = TRUE
    ),
    data.frame(
      epsilon_yx = epsilon_grid, epsilon_z = Inf,
      finite_epsilon = epsilon_grid,
      path = "Z nonprivate", private_yx = TRUE, private_z = FALSE
    )
  )
} else {
  cell_grid <- expand.grid(
    epsilon_yx = epsilon_grid,
    epsilon_z = epsilon_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  cell_grid$finite_epsilon <- NA_real_
  cell_grid$path <- "Both private"
  cell_grid$private_yx <- TRUE
  cell_grid$private_z <- TRUE
}
cell_grid$cell_id <- seq_len(nrow(cell_grid))

evaluate_grid <- function(grid, stage, repetitions, seed_offset) {
  output <- vector("list", nrow(grid) * repetitions)
  output_id <- 1L

  for (candidate_id in seq_len(nrow(grid))) {
    candidate <- grid[candidate_id, , drop = FALSE]
    for (rep_id in seq_len(repetitions)) {
      # Common seeds across candidates and privacy cells within a stage.
      seed <- seed_offset + rep_id
      fit <- fit_interactive_paper_split(
        y = y_train_private, x = x_train, z = z_train,
        epsilon_1 = candidate$epsilon_yx, delta_1 = delta_yx,
        epsilon_2 = candidate$epsilon_z, delta_2 = delta_z,
        rounds = candidate$rounds, eta = candidate$eta,
        beta_radius_x = configuration$clipping$beta_x,
        beta_radius_z = configuration$clipping$beta_z,
        gradient_clip_x = candidate$gradient_clip_x,
        gradient_clip_z = candidate$gradient_clip_z,
        message_clip_xy = candidate$message_clip_xy,
        message_clip_z = candidate$message_clip_z,
        seed = seed,
        private_1 = candidate$private_yx,
        private_2 = candidate$private_z
      )
      validation_prediction <- y_mean +
        as.numeric(x_validation %*% fit$beta_x) +
        as.numeric(z_validation %*% fit$beta_z)
      beta_difference <- c(fit$beta_x, fit$beta_z) - beta_ols

      output[[output_id]] <- data.frame(
        stage = stage,
        cell_id = candidate$cell_id,
        epsilon_yx = candidate$epsilon_yx,
        epsilon_z = candidate$epsilon_z,
        finite_epsilon = candidate$finite_epsilon,
        path = candidate$path,
        private_yx = candidate$private_yx,
        private_z = candidate$private_z,
        candidate_id = candidate_id,
        repetition = rep_id,
        seed = seed,
        rounds = candidate$rounds,
        eta_multiplier = candidate$eta_multiplier,
        eta = candidate$eta,
        gradient_clip_multiplier_x =
          candidate$gradient_clip_multiplier_x,
        gradient_clip_multiplier_z =
          candidate$gradient_clip_multiplier_z,
        message_clip_multiplier_xy =
          candidate$message_clip_multiplier_xy,
        message_clip_multiplier_z =
          candidate$message_clip_multiplier_z,
        gradient_clip_x = candidate$gradient_clip_x,
        gradient_clip_z = candidate$gradient_clip_z,
        message_clip_xy = candidate$message_clip_xy,
        message_clip_z = candidate$message_clip_z,
        validation_r2 = r_squared(
          validation[[outcome]], validation_prediction
        ),
        validation_rmse = rmse(
          validation[[outcome]], validation_prediction
        ),
        beta_l2_sq_error = sum(beta_difference^2),
        mean_gradient_x_clip_fraction =
          mean(fit$diagnostics$gradient_x_clip_fraction),
        mean_gradient_z_clip_fraction =
          mean(fit$diagnostics$gradient_z_clip_fraction),
        mean_xy_message_clip_fraction = mean(
          fit$diagnostics$xy_message_clip_fraction,
          na.rm = TRUE
        ),
        mean_z_message_clip_fraction = mean(
          fit$diagnostics$z_message_clip_fraction,
          na.rm = TRUE
        ),
        beta_projection = any(c(
          fit$diagnostics$beta_x_projection,
          fit$diagnostics$beta_z_projection
        )),
        used_n = fit$used_n
      )
      output_id <- output_id + 1L
    }
  }
  do.call(rbind, output)
}

summarize_stage <- function(runs) {
  rows <- lapply(split(runs, runs$candidate_id), function(group) {
    cbind(
      group[1, c(
        "stage", "cell_id", "epsilon_yx", "epsilon_z",
        "finite_epsilon", "path", "private_yx", "private_z",
        "candidate_id", "rounds", "eta_multiplier", "eta",
        "gradient_clip_multiplier_x",
        "gradient_clip_multiplier_z",
        "message_clip_multiplier_xy",
        "message_clip_multiplier_z",
        "gradient_clip_x", "gradient_clip_z",
        "message_clip_xy", "message_clip_z"
      )],
      data.frame(
        n_repetitions = nrow(group),
        mean_validation_r2 = mean(group$validation_r2),
        sd_validation_r2 = sd(group$validation_r2),
        mean_validation_rmse = mean(group$validation_rmse),
        mean_beta_l2_sq_error = mean(group$beta_l2_sq_error),
        mean_gradient_x_clip_fraction =
          mean(group$mean_gradient_x_clip_fraction),
        mean_gradient_z_clip_fraction =
          mean(group$mean_gradient_z_clip_fraction),
        mean_xy_message_clip_fraction =
          mean(group$mean_xy_message_clip_fraction),
        mean_z_message_clip_fraction =
          mean(group$mean_z_message_clip_fraction),
        beta_projection_rate = mean(group$beta_projection),
        used_n = group$used_n[1]
      )
    )
  })
  summary <- do.call(rbind, rows)
  row.names(summary) <- NULL
  summary
}

select_best_by_cell <- function(summary) {
  selected <- do.call(rbind, lapply(
    split(summary, summary$cell_id),
    function(group) {
      group[which.max(group$mean_validation_r2), , drop = FALSE]
    }
  ))
  row.names(selected) <- NULL
  selected
}

stage1_grid <- merge(
  cell_grid,
  expand.grid(
    rounds = round_grid,
    eta_multiplier = eta_multiplier_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  ),
  by = NULL
)
stage1_grid$eta <- eta_nominal * stage1_grid$eta_multiplier
stage1_grid$gradient_clip_multiplier_x <- 1
stage1_grid$gradient_clip_multiplier_z <- 1
stage1_grid$message_clip_multiplier_xy <- 1
stage1_grid$message_clip_multiplier_z <- 1
stage1_grid$gradient_clip_x <- anchor_gradient_x
stage1_grid$gradient_clip_z <- anchor_gradient_z
stage1_grid$message_clip_xy <- anchor_message_xy
stage1_grid$message_clip_z <- anchor_message_z

expand_selected <- function(selected, grid_1, grid_2, type) {
  rows <- vector("list", nrow(selected))
  for (i in seq_len(nrow(selected))) {
    combinations <- expand.grid(
      multiplier_1 = grid_1,
      multiplier_2 = grid_2,
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    base_columns <- c(
      "cell_id", "epsilon_yx", "epsilon_z",
      "finite_epsilon", "path", "private_yx", "private_z",
      "rounds", "eta_multiplier", "eta",
      "gradient_clip_multiplier_x",
      "gradient_clip_multiplier_z",
      "message_clip_multiplier_xy",
      "message_clip_multiplier_z",
      "gradient_clip_x", "gradient_clip_z",
      "message_clip_xy", "message_clip_z"
    )
    expanded <- selected[
      rep(i, nrow(combinations)), base_columns, drop = FALSE
    ]
    if (type == "gradient") {
      expanded$gradient_clip_multiplier_x <- combinations$multiplier_1
      expanded$gradient_clip_multiplier_z <- combinations$multiplier_2
      expanded$gradient_clip_x <-
        anchor_gradient_x * combinations$multiplier_1
      expanded$gradient_clip_z <-
        anchor_gradient_z * combinations$multiplier_2
    } else if (type == "message") {
      expanded$message_clip_multiplier_xy <- combinations$multiplier_1
      expanded$message_clip_multiplier_z <- combinations$multiplier_2
      expanded$message_clip_xy <-
        anchor_message_xy * combinations$multiplier_1
      expanded$message_clip_z <-
        anchor_message_z * combinations$multiplier_2
    } else if (type == "optimization") {
      expanded$rounds <- combinations$multiplier_1
      expanded$eta_multiplier <- combinations$multiplier_2
      expanded$eta <- eta_nominal * combinations$multiplier_2
    } else {
      stop("Unknown expansion type.")
    }
    rows[[i]] <- expanded
  }
  do.call(rbind, rows)
}

all_tuning_runs <- list()
all_tuning_summaries <- list()

stage1_runs <- evaluate_grid(
  stage1_grid, "initial_T_eta", tuning_repetitions, 1000000L
)
stage1_summary <- summarize_stage(stage1_runs)
stage1_best <- select_best_by_cell(stage1_summary)
all_tuning_runs[[1]] <- stage1_runs
all_tuning_summaries[[1]] <- stage1_summary
message("Completed asymmetric stage 1: initial T/eta tuning.")

stage2_grid <- expand_selected(
  stage1_best,
  gradient_multiplier_grid, gradient_multiplier_grid,
  "gradient"
)
stage2_runs <- evaluate_grid(
  stage2_grid, "gradient_clipping", tuning_repetitions, 2000000L
)
stage2_summary <- summarize_stage(stage2_runs)
stage2_best <- select_best_by_cell(stage2_summary)
all_tuning_runs[[2]] <- stage2_runs
all_tuning_summaries[[2]] <- stage2_summary
message("Completed asymmetric stage 2: gradient clipping tuning.")

stage3_grid <- expand_selected(
  stage2_best,
  message_multiplier_grid, message_multiplier_grid,
  "message"
)
stage3_runs <- evaluate_grid(
  stage3_grid, "message_clipping", tuning_repetitions, 3000000L
)
stage3_summary <- summarize_stage(stage3_runs)
stage3_best <- select_best_by_cell(stage3_summary)
all_tuning_runs[[3]] <- stage3_runs
all_tuning_summaries[[3]] <- stage3_summary
message("Completed asymmetric stage 3: message clipping tuning.")

stage4_grid <- expand_selected(
  stage3_best, round_grid, eta_multiplier_grid, "optimization"
)
stage4_runs <- evaluate_grid(
  stage4_grid, "refined_T_eta", tuning_repetitions, 4000000L
)
stage4_summary <- summarize_stage(stage4_runs)
selected <- select_best_by_cell(stage4_summary)
all_tuning_runs[[4]] <- stage4_runs
all_tuning_summaries[[4]] <- stage4_summary
message("Completed asymmetric stage 4: refined T/eta tuning.")

# Probe one step beyond every selected clipping-grid boundary with common
# seeds. A boundary is accepted only if moving outward improves mean
# validation R-squared by no more than 0.001.
run_boundary_probes <- function(selected) {
  specs <- list(
    list(
      parameter = "eta_multiplier",
      multiplier = "eta_multiplier",
      value = "eta", grid = eta_multiplier_grid,
      anchor = eta_nominal
    ),
    list(
      parameter = "gradient_x",
      multiplier = "gradient_clip_multiplier_x",
      value = "gradient_clip_x", grid = gradient_multiplier_grid,
      anchor = anchor_gradient_x
    ),
    list(
      parameter = "gradient_z",
      multiplier = "gradient_clip_multiplier_z",
      value = "gradient_clip_z", grid = gradient_multiplier_grid,
      anchor = anchor_gradient_z
    ),
    list(
      parameter = "message_xy",
      multiplier = "message_clip_multiplier_xy",
      value = "message_clip_xy", grid = message_multiplier_grid,
      anchor = anchor_message_xy
    ),
    list(
      parameter = "message_z",
      multiplier = "message_clip_multiplier_z",
      value = "message_clip_z", grid = message_multiplier_grid,
      anchor = anchor_message_z
    )
  )
  candidates <- list()
  metadata <- list()
  candidate_id <- 1L
  probe_id <- 1L
  for (row_id in seq_len(nrow(selected))) {
    for (spec in specs) {
      multiplier <- selected[[spec$multiplier]][row_id]
      direction <- if (isTRUE(all.equal(multiplier, min(spec$grid)))) {
        "lower"
      } else if (isTRUE(all.equal(multiplier, max(spec$grid)))) {
        "upper"
      } else {
        ""
      }
      if (!nzchar(direction)) next
      outward_multiplier <- if (direction == "lower") {
        multiplier / 2
      } else {
        multiplier * 2
      }
      baseline <- selected[row_id, , drop = FALSE]
      outward <- baseline
      outward[[spec$multiplier]] <- outward_multiplier
      outward[[spec$value]] <- spec$anchor * outward_multiplier
      candidates[[candidate_id]] <- baseline
      metadata[[candidate_id]] <- data.frame(
        probe_id = probe_id, variant = "baseline",
        parameter = spec$parameter, direction = direction,
        selected_multiplier = multiplier,
        outward_multiplier = outward_multiplier
      )
      candidate_id <- candidate_id + 1L
      candidates[[candidate_id]] <- outward
      metadata[[candidate_id]] <- data.frame(
        probe_id = probe_id, variant = "outward",
        parameter = spec$parameter, direction = direction,
        selected_multiplier = multiplier,
        outward_multiplier = outward_multiplier
      )
      candidate_id <- candidate_id + 1L
      probe_id <- probe_id + 1L
    }
  }
  if (!length(candidates)) {
    return(data.frame(
      probe_id = integer(0), cell_id = integer(0),
      parameter = character(0), direction = character(0),
      selected_multiplier = numeric(0), outward_multiplier = numeric(0),
      baseline_mean_validation_r2 = numeric(0),
      outward_mean_validation_r2 = numeric(0),
      outward_improvement = numeric(0), accepted = logical(0)
    ))
  }
  probe_grid <- do.call(rbind, candidates)
  probe_metadata <- do.call(rbind, metadata)
  probe_runs <- evaluate_grid(
    probe_grid, "boundary_probe", tuning_repetitions, 4500000L
  )
  probe_runs <- cbind(
    probe_runs,
    probe_metadata[probe_runs$candidate_id, , drop = FALSE]
  )
  means <- aggregate(
    validation_r2 ~ probe_id + cell_id + parameter + direction +
      selected_multiplier + outward_multiplier + variant,
    data = probe_runs, FUN = mean
  )
  baseline <- means[means$variant == "baseline", ]
  outward <- means[means$variant == "outward", ]
  keys <- c(
    "probe_id", "cell_id", "parameter", "direction",
    "selected_multiplier", "outward_multiplier"
  )
  result <- merge(
    baseline[, c(keys, "validation_r2")],
    outward[, c(keys, "validation_r2")],
    by = keys, suffixes = c("_baseline", "_outward")
  )
  names(result)[names(result) == "validation_r2_baseline"] <-
    "baseline_mean_validation_r2"
  names(result)[names(result) == "validation_r2_outward"] <-
    "outward_mean_validation_r2"
  result$outward_improvement <-
    result$outward_mean_validation_r2 - result$baseline_mean_validation_r2
  result$accepted <- result$outward_improvement <= 0.001
  result
}

boundary_probes <- if (smoke_mode) {
  data.frame()
} else {
  run_boundary_probes(selected)
}
write.csv(
  boundary_probes,
  file.path(
    result_dir,
    paste0("asymmetric_boundary_probes", output_suffix, ".csv")
  ),
  row.names = FALSE
)
if (nrow(boundary_probes) && any(!boundary_probes$accepted)) {
  stop(
    "A clipping boundary probe improved mean validation R-squared by more ",
    "than 0.001; extend the corresponding grid before final evaluation."
  )
}

all_tuning_runs <- do.call(rbind, all_tuning_runs)
all_tuning_summaries <- do.call(rbind, all_tuning_summaries)
write.csv(
  all_tuning_runs,
  file.path(
    result_dir,
    paste0("asymmetric_tuning_runs", output_suffix, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  all_tuning_summaries,
  file.path(
    result_dir,
    paste0("asymmetric_tuning_summary", output_suffix, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  selected,
  file.path(
    result_dir,
    paste0("asymmetric_selected", output_suffix, ".csv")
  ),
  row.names = FALSE
)

final_runs <- vector("list", nrow(selected) * final_repetitions)
final_id <- 1L
for (cell_row in seq_len(nrow(selected))) {
  setting <- selected[cell_row, , drop = FALSE]
  for (rep_id in seq_len(final_repetitions)) {
    seed <- 5000000L + rep_id
    fit <- fit_interactive_paper_split(
      y = y_train_private, x = x_train, z = z_train,
      epsilon_1 = setting$epsilon_yx, delta_1 = delta_yx,
      epsilon_2 = setting$epsilon_z, delta_2 = delta_z,
      rounds = setting$rounds, eta = setting$eta,
      beta_radius_x = configuration$clipping$beta_x,
      beta_radius_z = configuration$clipping$beta_z,
      gradient_clip_x = setting$gradient_clip_x,
      gradient_clip_z = setting$gradient_clip_z,
      message_clip_xy = setting$message_clip_xy,
      message_clip_z = setting$message_clip_z,
      seed = seed,
      private_1 = setting$private_yx,
      private_2 = setting$private_z
    )
    validation_prediction <- y_mean +
      as.numeric(x_validation %*% fit$beta_x) +
      as.numeric(z_validation %*% fit$beta_z)
    test_prediction <- y_mean +
      as.numeric(x_test %*% fit$beta_x) +
      as.numeric(z_test %*% fit$beta_z)
    difference_x <- fit$beta_x - beta_ols_x
    difference_z <- fit$beta_z - beta_ols_z
    difference <- c(difference_x, difference_z)

    final_runs[[final_id]] <- data.frame(
      cell_id = setting$cell_id,
      epsilon_yx = setting$epsilon_yx,
      epsilon_z = setting$epsilon_z,
      finite_epsilon = setting$finite_epsilon,
      path = setting$path,
      private_yx = setting$private_yx,
      private_z = setting$private_z,
      repetition = rep_id,
      seed = seed,
      rounds = setting$rounds,
      eta = setting$eta,
      gradient_clip_x = setting$gradient_clip_x,
      gradient_clip_z = setting$gradient_clip_z,
      message_clip_xy = setting$message_clip_xy,
      message_clip_z = setting$message_clip_z,
      validation_r2 = r_squared(
        validation[[outcome]], validation_prediction
      ),
      test_r2 = r_squared(y_test, test_prediction),
      test_rmse = rmse(y_test, test_prediction),
      beta_l2_error = sqrt(sum(difference^2)),
      beta_l2_sq_error = sum(difference^2),
      beta_relative_sq_error =
        sum(difference^2) / sum(beta_ols^2),
      beta_x_l2_sq_error = sum(difference_x^2),
      beta_z_l2_sq_error = sum(difference_z^2)
    )
    final_id <- final_id + 1L
  }
  message(sprintf(
    "Completed final cell epsilon_yx=%g, epsilon_z=%g.",
    setting$epsilon_yx, setting$epsilon_z
  ))
}
final_runs <- do.call(rbind, final_runs)
write.csv(
  final_runs,
  file.path(
    result_dir,
    paste0("asymmetric_final_runs", output_suffix, ".csv")
  ),
  row.names = FALSE
)

final_summary <- do.call(rbind, lapply(
  split(final_runs, final_runs$cell_id),
  function(group) {
    cbind(
      group[1, c(
        "cell_id", "epsilon_yx", "epsilon_z",
        "finite_epsilon", "path", "private_yx", "private_z",
        "rounds", "eta",
        "gradient_clip_x", "gradient_clip_z",
        "message_clip_xy", "message_clip_z"
      )],
      data.frame(
        n_repetitions = nrow(group),
        mean_validation_r2 = mean(group$validation_r2),
        mean_test_r2 = mean(group$test_r2),
        sd_test_r2 = sd(group$test_r2),
        q10_test_r2 = as.numeric(quantile(group$test_r2, 0.1)),
        q90_test_r2 = as.numeric(quantile(group$test_r2, 0.9)),
        mean_test_rmse = mean(group$test_rmse),
        mean_beta_l2_error = mean(group$beta_l2_error),
        mean_beta_l2_sq_error = mean(group$beta_l2_sq_error),
        sd_beta_l2_sq_error = sd(group$beta_l2_sq_error),
        q10_beta_l2_sq_error = as.numeric(quantile(
          group$beta_l2_sq_error, 0.1
        )),
        q90_beta_l2_sq_error = as.numeric(quantile(
          group$beta_l2_sq_error, 0.9
        )),
        mean_beta_relative_sq_error =
          mean(group$beta_relative_sq_error),
        mean_beta_x_l2_sq_error =
          mean(group$beta_x_l2_sq_error),
        mean_beta_z_l2_sq_error =
          mean(group$beta_z_l2_sq_error)
      )
    )
  }
))
row.names(final_summary) <- NULL
write.csv(
  final_summary,
  file.path(
    result_dir,
    paste0("asymmetric_final_summary", output_suffix, ".csv")
  ),
  row.names = FALSE
)

heat_color <- function(value, limits, palette) {
  if (diff(limits) < 1e-12) {
    return(palette[ceiling(length(palette) / 2)])
  }
  position <- (value - limits[1]) / diff(limits)
  palette[
    pmax(1L, pmin(length(palette), 1L + floor(
      position * (length(palette) - 1L)
    )))
  ]
}

draw_heatmap <- function(values, labels, file, palette, limits) {
  png(
    file, width = 1350, height = 1125, res = 180,
    type = "cairo"
  )
  par(
    mar = c(5.2, 5.5, 1.2, 1.2),
    family = "sans", xaxs = "i", yaxs = "i"
  )
  plot(
    c(0.5, length(epsilon_grid) + 0.5),
    c(0.5, length(epsilon_grid) + 0.5),
    type = "n", axes = FALSE, xlab = "", ylab = "", asp = 1
  )
  for (x_id in seq_along(epsilon_grid)) {
    for (y_id in seq_along(epsilon_grid)) {
      row <- final_summary[
        final_summary$epsilon_yx == epsilon_grid[x_id] &
          final_summary$epsilon_z == epsilon_grid[y_id],
        ,
        drop = FALSE
      ]
      stopifnot(nrow(row) == 1L)
      value <- values(row)
      fill <- heat_color(value, limits, palette)
      rect(
        x_id - 0.5, y_id - 0.5,
        x_id + 0.5, y_id + 0.5,
        col = fill, border = "white", lwd = 2
      )
      if (x_id == y_id) {
        rect(
          x_id - 0.47, y_id - 0.47,
          x_id + 0.47, y_id + 0.47,
          border = "black", lwd = 2
        )
      }
      text(
        x_id, y_id, labels(row),
        cex = 0.95,
        col = if (value > mean(limits)) "white" else "black"
      )
    }
  }
  axis(1, at = seq_along(epsilon_grid), labels = epsilon_grid)
  axis(2, at = seq_along(epsilon_grid), labels = epsilon_grid, las = 1)
  mtext("MEC / label-server privacy budget (epsilon_YX)", side = 1, line = 3)
  mtext("Interview-server privacy budget (epsilon_Z)", side = 2, line = 3.5)
  box()
  dev.off()
}

if (!smoke_mode && !profile_mode) {
  r2_limits <- range(final_summary$mean_test_r2, finite = TRUE)
  r2_palette <- rev(hcl.colors(100, palette = "YlGnBu"))
  draw_heatmap(
    values = function(row) row$mean_test_r2,
    labels = function(row) sprintf("%.3f", row$mean_test_r2),
    file = file.path(figure_dir, "dp_mvp_asymmetric_r2_heatmap.png"),
    palette = r2_palette,
    limits = r2_limits
  )

  log_error <- log10(final_summary$mean_beta_l2_sq_error)
  error_limits <- range(log_error, finite = TRUE)
  error_palette <- rev(hcl.colors(100, palette = "YlOrRd"))
  draw_heatmap(
    values = function(row) log10(row$mean_beta_l2_sq_error),
    labels = function(row) sprintf("%.2f", row$mean_beta_l2_sq_error),
    file = file.path(
      figure_dir, "dp_mvp_asymmetric_beta_error_heatmap.png"
    ),
    palette = error_palette,
    limits = error_limits
  )
}

if (!smoke_mode && profile_mode) {
  grid_summary_file <- file.path(
    result_dir, "asymmetric_final_summary.csv"
  )
  if (!file.exists(grid_summary_file)) {
    stop("Run the full asymmetric grid before generating profile plots.")
  }
  grid_summary <- read.csv(grid_summary_file)
  symmetric <- grid_summary[
    grid_summary$epsilon_yx == grid_summary$epsilon_z,
    ,
    drop = FALSE
  ]
  symmetric_profile <- data.frame(
    finite_epsilon = symmetric$epsilon_yx,
    path = "Both private: epsilon_YX = epsilon_Z",
    mean_relative_sq_error = symmetric$mean_beta_relative_sq_error,
    q10_relative_sq_error =
      symmetric$q10_beta_l2_sq_error / sum(beta_ols^2),
    q90_relative_sq_error =
      symmetric$q90_beta_l2_sq_error / sum(beta_ols^2)
  )
  one_sided_profiles <- data.frame(
    finite_epsilon = final_summary$finite_epsilon,
    path = ifelse(
      final_summary$path == "YX nonprivate",
      "YX nonprivate: epsilon_YX = infinity",
      "Z nonprivate: epsilon_Z = infinity"
    ),
    mean_relative_sq_error =
      final_summary$mean_beta_relative_sq_error,
    q10_relative_sq_error =
      final_summary$q10_beta_l2_sq_error / sum(beta_ols^2),
    q90_relative_sq_error =
      final_summary$q90_beta_l2_sq_error / sum(beta_ols^2)
  )
  coefficient_profiles <- rbind(
    symmetric_profile, one_sided_profiles
  )
  coefficient_profiles <- coefficient_profiles[
    order(coefficient_profiles$path, coefficient_profiles$finite_epsilon),
  ]
  write.csv(
    coefficient_profiles,
    file.path(result_dir, "coefficient_error_profiles.csv"),
    row.names = FALSE
  )

  path_order <- c(
    "Both private: epsilon_YX = epsilon_Z",
    "YX nonprivate: epsilon_YX = infinity",
    "Z nonprivate: epsilon_Z = infinity"
  )
  path_labels <- c(
    "Both private",
    "YX nonprivate",
    "Z nonprivate"
  )
  path_colors <- c("#1B4F72", "#D35400", "#2E8B57")
  path_pch <- c(16, 17, 15)
  plot_file <- file.path(
    figure_dir, "dp_mvp_relative_beta_error_profiles.png"
  )
  png(plot_file, width = 1500, height = 1050, res = 180, type = "cairo")
  par(mar = c(5.2, 5.4, 1.0, 1.0), family = "sans")
  y_limits <- range(
    coefficient_profiles$q10_relative_sq_error,
    coefficient_profiles$q90_relative_sq_error,
    finite = TRUE
  )
  plot(
    seq_along(epsilon_grid), rep(NA_real_, length(epsilon_grid)),
    ylim = y_limits, axes = FALSE, xlab = "", ylab = "", type = "n"
  )
  abline(h = pretty(y_limits), col = "grey90", lwd = 1)
  for (path_id in seq_along(path_order)) {
    group <- coefficient_profiles[
      coefficient_profiles$path == path_order[path_id],
      ,
      drop = FALSE
    ]
    group <- group[match(epsilon_grid, group$finite_epsilon), ]
    x_position <- seq_along(epsilon_grid)
    arrows(
      x_position, group$q10_relative_sq_error,
      x_position, group$q90_relative_sq_error,
      angle = 90, code = 3, length = 0.04,
      col = adjustcolor(path_colors[path_id], alpha.f = 0.65),
      lwd = 1.4
    )
    lines(
      x_position, group$mean_relative_sq_error,
      col = path_colors[path_id], lwd = 2.6,
      type = "b", pch = path_pch[path_id], cex = 1.1
    )
  }
  axis(1, at = seq_along(epsilon_grid), labels = epsilon_grid)
  axis(2, las = 1)
  box()
  mtext("Finite privacy budget (epsilon)", side = 1, line = 3.2)
  mtext(
    "Relative squared coefficient error",
    side = 2, line = 3.8
  )
  legend(
    "topright",
    legend = path_labels,
    col = path_colors, pch = path_pch, lwd = 2.6,
    bty = "n", cex = 0.82
  )
  dev.off()
}

cat(if (profile_mode) {
  "One-sided nonprivate profile experiment complete.\n"
} else {
  "Asymmetric-budget experiment complete.\n"
})
print(final_summary[, c(
  "epsilon_yx", "epsilon_z", "rounds", "eta",
  "mean_test_r2", "mean_beta_l2_sq_error"
)], row.names = FALSE)
