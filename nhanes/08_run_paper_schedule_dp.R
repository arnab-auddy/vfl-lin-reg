#!/usr/bin/env Rscript

# NHANES experiment for the manuscript's symmetric delayed communication
# schedule with replacement-calibrated analytic Gaussian noise.
#
# The paper-schedule method:
#   * uses only 2T-block disjoint sample splitting;
#   * initializes v_Z on J_1 and v_XY on J_2 to zero;
#   * prepares v_Z for J_{2t+3} and v_XY for J_{2t+4};
#   * clips participant gradients in L2 norm;
#   * calibrates gradients and scalar messages with exact replacement
#     sensitivities and the analytic Gaussian mechanism.
#
# Tuning uses validation R-squared only. Final test evaluation uses 50 new
# privacy-noise draws after all hyperparameters are frozen.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else
  "scripts/08_run_paper_schedule_dp.R"
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
root_dir <- dirname(script_dir)
source(file.path(script_dir, "04_dp_mvp_algorithms.R"))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package 'jsonlite' is required.")
}

trailing_args <- commandArgs(trailingOnly = TRUE)
artifact_arg <- grep("^--artifact-dir=", trailing_args, value = TRUE)
artifact_dir <- if (length(artifact_arg)) {
  sub("^--artifact-dir=", "", artifact_arg[[1]])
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
  train_matrix[, x_names, drop = FALSE], configuration$clipping$x_row
)
z_train <- clip_l2_rows(
  train_matrix[, z_names, drop = FALSE], configuration$clipping$z_row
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

eps_grid <- c(0.5, 1, 2, 4, 8)
delta_1 <- configuration$delta_1
delta_2 <- configuration$delta_2
eta_nominal <- configuration$step_size$interactive_nominal
round_grid <- c(2L, 3L, 5L, 8L, 10L, 15L)
eta_multiplier_grid <- c(0.0625, 0.125, 0.25, 0.5, 1, 1.5, 2, 3, 4)
gradient_multiplier_grid <- c(
  0.03125, 0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16
)
message_multiplier_grid <- c(
  0.00390625, 0.0078125, 0.015625, 0.03125,
  0.0625, 0.125, 0.25, 0.5, 1, 2
)
tuning_repetitions <- 10L
final_repetitions <- 50L

anchor_gradient_x <- configuration$clipping$gradient_x
anchor_gradient_z <- configuration$clipping$gradient_z
anchor_message_xy <- configuration$clipping$message_xy
anchor_message_z <- configuration$clipping$message_z

evaluate_paper_grid <- function(grid, stage, repetitions, seed_offset) {
  output <- vector("list", nrow(grid) * repetitions)
  output_id <- 1L

  for (candidate_id in seq_len(nrow(grid))) {
    candidate <- grid[candidate_id, , drop = FALSE]
    eps_id <- match(candidate$epsilon, eps_grid)

    for (rep_id in seq_len(repetitions)) {
      # Common random numbers within each epsilon and tuning stage.
      seed <- seed_offset + eps_id * 10000L + rep_id
      fit <- fit_interactive_paper_split(
        y = y_train_private, x = x_train, z = z_train,
        epsilon_1 = candidate$epsilon, delta_1 = delta_1,
        epsilon_2 = candidate$epsilon, delta_2 = delta_2,
        rounds = candidate$rounds, eta = candidate$eta,
        beta_radius_x = configuration$clipping$beta_x,
        beta_radius_z = configuration$clipping$beta_z,
        gradient_clip_x = candidate$gradient_clip_x,
        gradient_clip_z = candidate$gradient_clip_z,
        message_clip_xy = candidate$message_clip_xy,
        message_clip_z = candidate$message_clip_z,
        seed = seed
      )
      validation_prediction <- y_mean +
        as.numeric(x_validation %*% fit$beta_x) +
        as.numeric(z_validation %*% fit$beta_z)

      output[[output_id]] <- data.frame(
        stage = stage,
        epsilon = candidate$epsilon,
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
        gradient_x_noise_sd =
          fit$diagnostics$gradient_x_noise_sd[1],
        gradient_z_noise_sd =
          fit$diagnostics$gradient_z_noise_sd[1],
        xy_message_noise_sd = fit$diagnostics$xy_message_noise_sd[1],
        z_message_noise_sd = fit$diagnostics$z_message_noise_sd[1],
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

summarize_tuning_stage <- function(runs) {
  keys <- interaction(
    runs$epsilon, runs$candidate_id, drop = TRUE
  )
  rows <- lapply(split(runs, keys), function(group) {
    cbind(
      group[1, c(
        "stage", "epsilon", "candidate_id", "rounds",
        "eta_multiplier", "eta",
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
        mean_gradient_x_clip_fraction =
          mean(group$mean_gradient_x_clip_fraction),
        mean_gradient_z_clip_fraction =
          mean(group$mean_gradient_z_clip_fraction),
        mean_xy_message_clip_fraction =
          mean(group$mean_xy_message_clip_fraction),
        mean_z_message_clip_fraction =
          mean(group$mean_z_message_clip_fraction),
        mean_gradient_x_noise_sd = mean(group$gradient_x_noise_sd),
        mean_gradient_z_noise_sd = mean(group$gradient_z_noise_sd),
        mean_xy_message_noise_sd = mean(group$xy_message_noise_sd),
        mean_z_message_noise_sd = mean(group$z_message_noise_sd),
        beta_projection_rate = mean(group$beta_projection),
        used_n = group$used_n[1]
      )
    )
  })
  summary <- do.call(rbind, rows)
  row.names(summary) <- NULL
  summary
}

select_best_by_epsilon <- function(summary) {
  selected <- do.call(rbind, lapply(
    split(summary, summary$epsilon),
    function(group) group[
      which.max(group$mean_validation_r2), , drop = FALSE
    ]
  ))
  row.names(selected) <- NULL
  selected
}

make_stage1_grid <- function() {
  grid <- expand.grid(
    epsilon = eps_grid,
    rounds = round_grid,
    eta_multiplier = eta_multiplier_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  transform(
    grid,
    eta = eta_nominal * eta_multiplier,
    gradient_clip_multiplier_x = 1,
    gradient_clip_multiplier_z = 1,
    message_clip_multiplier_xy = 1,
    message_clip_multiplier_z = 1,
    gradient_clip_x = anchor_gradient_x,
    gradient_clip_z = anchor_gradient_z,
    message_clip_xy = anchor_message_xy,
    message_clip_z = anchor_message_z
  )
}

cross_selected <- function(selected, grid_x, grid_z, type) {
  rows <- list()
  row_id <- 1L
  for (i in seq_len(nrow(selected))) {
    base <- selected[i, , drop = FALSE]
    combinations <- expand.grid(
      multiplier_x = grid_x,
      multiplier_z = grid_z,
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    for (j in seq_len(nrow(combinations))) {
      candidate <- base[, c(
        "epsilon", "rounds", "eta_multiplier", "eta",
        "gradient_clip_multiplier_x", "gradient_clip_multiplier_z",
        "message_clip_multiplier_xy", "message_clip_multiplier_z",
        "gradient_clip_x", "gradient_clip_z",
        "message_clip_xy", "message_clip_z"
      ), drop = FALSE]
      if (type == "gradient") {
        candidate$gradient_clip_multiplier_x <-
          combinations$multiplier_x[j]
        candidate$gradient_clip_multiplier_z <-
          combinations$multiplier_z[j]
        candidate$gradient_clip_x <- anchor_gradient_x *
          combinations$multiplier_x[j]
        candidate$gradient_clip_z <- anchor_gradient_z *
          combinations$multiplier_z[j]
      } else {
        candidate$message_clip_multiplier_xy <-
          combinations$multiplier_x[j]
        candidate$message_clip_multiplier_z <-
          combinations$multiplier_z[j]
        candidate$message_clip_xy <- anchor_message_xy *
          combinations$multiplier_x[j]
        candidate$message_clip_z <- anchor_message_z *
          combinations$multiplier_z[j]
      }
      rows[[row_id]] <- candidate
      row_id <- row_id + 1L
    }
  }
  do.call(rbind, rows)
}

make_refinement_grid <- function(selected) {
  rows <- list()
  row_id <- 1L
  for (i in seq_len(nrow(selected))) {
    base <- selected[i, , drop = FALSE]
    for (rounds in round_grid) {
      for (eta_multiplier in eta_multiplier_grid) {
        candidate <- base[, c(
          "epsilon",
          "gradient_clip_multiplier_x", "gradient_clip_multiplier_z",
          "message_clip_multiplier_xy", "message_clip_multiplier_z",
          "gradient_clip_x", "gradient_clip_z",
          "message_clip_xy", "message_clip_z"
        ), drop = FALSE]
        candidate$rounds <- rounds
        candidate$eta_multiplier <- eta_multiplier
        candidate$eta <- eta_nominal * eta_multiplier
        rows[[row_id]] <- candidate
        row_id <- row_id + 1L
      }
    }
  }
  do.call(rbind, rows)
}

all_tuning_runs <- list()
all_tuning_summaries <- list()

stage1_grid <- make_stage1_grid()
stage1_runs <- evaluate_paper_grid(
  stage1_grid, "initial_T_eta", tuning_repetitions, 1000000L
)
stage1_summary <- summarize_tuning_stage(stage1_runs)
stage1_best <- select_best_by_epsilon(stage1_summary)
all_tuning_runs[[1]] <- stage1_runs
all_tuning_summaries[[1]] <- stage1_summary
message("Completed stage 1: initial T/eta tuning.")

stage2_grid <- cross_selected(
  stage1_best,
  gradient_multiplier_grid, gradient_multiplier_grid,
  "gradient"
)
stage2_runs <- evaluate_paper_grid(
  stage2_grid, "gradient_clipping", tuning_repetitions, 2000000L
)
stage2_summary <- summarize_tuning_stage(stage2_runs)
stage2_best <- select_best_by_epsilon(stage2_summary)
all_tuning_runs[[2]] <- stage2_runs
all_tuning_summaries[[2]] <- stage2_summary
message("Completed stage 2: gradient clipping tuning.")

stage3_grid <- cross_selected(
  stage2_best,
  message_multiplier_grid, message_multiplier_grid,
  "message"
)
stage3_runs <- evaluate_paper_grid(
  stage3_grid, "message_clipping", tuning_repetitions, 3000000L
)
stage3_summary <- summarize_tuning_stage(stage3_runs)
stage3_best <- select_best_by_epsilon(stage3_summary)
all_tuning_runs[[3]] <- stage3_runs
all_tuning_summaries[[3]] <- stage3_summary
message("Completed stage 3: message clipping tuning.")

stage4_grid <- make_refinement_grid(stage3_best)
stage4_runs <- evaluate_paper_grid(
  stage4_grid, "refined_T_eta", tuning_repetitions, 4000000L
)
stage4_summary <- summarize_tuning_stage(stage4_runs)
paper_selected <- select_best_by_epsilon(stage4_summary)
all_tuning_runs[[4]] <- stage4_runs
all_tuning_summaries[[4]] <- stage4_summary
message("Completed stage 4: refined T/eta tuning.")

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
      probe_id = integer(0), epsilon = numeric(0),
      parameter = character(0), direction = character(0),
      selected_multiplier = numeric(0), outward_multiplier = numeric(0),
      baseline_mean_validation_r2 = numeric(0),
      outward_mean_validation_r2 = numeric(0),
      outward_improvement = numeric(0), accepted = logical(0)
    ))
  }
  probe_grid <- do.call(rbind, candidates)
  probe_metadata <- do.call(rbind, metadata)
  probe_runs <- evaluate_paper_grid(
    probe_grid, "boundary_probe", tuning_repetitions, 4500000L
  )
  probe_runs <- cbind(
    probe_runs,
    probe_metadata[probe_runs$candidate_id, , drop = FALSE]
  )
  means <- aggregate(
    validation_r2 ~ probe_id + epsilon + parameter + direction +
      selected_multiplier + outward_multiplier + variant,
    data = probe_runs, FUN = mean
  )
  baseline <- means[means$variant == "baseline", ]
  outward <- means[means$variant == "outward", ]
  keys <- c(
    "probe_id", "epsilon", "parameter", "direction",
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

boundary_probes <- run_boundary_probes(paper_selected)
write.csv(
  boundary_probes,
  file.path(result_dir, "paper_schedule_boundary_probes.csv"),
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
  file.path(result_dir, "paper_schedule_tuning_runs.csv"),
  row.names = FALSE
)
write.csv(
  all_tuning_summaries,
  file.path(result_dir, "paper_schedule_tuning_summary.csv"),
  row.names = FALSE
)
write.csv(
  paper_selected,
  file.path(result_dir, "paper_schedule_selected.csv"),
  row.names = FALSE
)

# Import the existing validation-selected practical and X-only split settings
# for a fresh-noise final comparison.
existing_selected <- read.csv(file.path(
  source_result_dir, "clipping_tuning_best_medium_rdp_expanded.csv"
))
x_only_selected <- existing_selected[
  existing_selected$method == "dp_x_only" &
    existing_selected$data_mode == "split",
  ,
  drop = FALSE
]
practical_selected <- existing_selected[
  existing_selected$method == "interactive_dp_x_plus_z" &
    existing_selected$data_mode == "split",
  ,
  drop = FALSE
]

final_runs <- list()
final_id <- 1L

for (eps_id in seq_along(eps_grid)) {
  epsilon <- eps_grid[eps_id]
  paper_setting <- paper_selected[
    paper_selected$epsilon == epsilon, , drop = FALSE
  ]
  x_setting <- x_only_selected[
    x_only_selected$epsilon_1 == epsilon, , drop = FALSE
  ]
  practical_setting <- practical_selected[
    practical_selected$epsilon_1 == epsilon, , drop = FALSE
  ]
  stopifnot(
    nrow(paper_setting) == 1L,
    nrow(x_setting) == 1L,
    nrow(practical_setting) == 1L
  )

  for (rep_id in seq_len(final_repetitions)) {
    seed <- 5000000L + eps_id * 10000L + rep_id

    fit_paper <- fit_interactive_paper_split(
      y = y_train_private, x = x_train, z = z_train,
      epsilon_1 = epsilon, delta_1 = delta_1,
      epsilon_2 = epsilon, delta_2 = delta_2,
      rounds = paper_setting$rounds,
      eta = paper_setting$eta,
      beta_radius_x = configuration$clipping$beta_x,
      beta_radius_z = configuration$clipping$beta_z,
      gradient_clip_x = paper_setting$gradient_clip_x,
      gradient_clip_z = paper_setting$gradient_clip_z,
      message_clip_xy = paper_setting$message_clip_xy,
      message_clip_z = paper_setting$message_clip_z,
      seed = seed
    )
    paper_validation_prediction <- y_mean +
      as.numeric(x_validation %*% fit_paper$beta_x) +
      as.numeric(z_validation %*% fit_paper$beta_z)
    paper_test_prediction <- y_mean +
      as.numeric(x_test %*% fit_paper$beta_x) +
      as.numeric(z_test %*% fit_paper$beta_z)
    final_runs[[final_id]] <- data.frame(
      method = "interactive_paper_schedule",
      epsilon = epsilon,
      repetition = rep_id,
      seed = seed,
      rounds = paper_setting$rounds,
      eta = paper_setting$eta,
      gradient_clip_x = paper_setting$gradient_clip_x,
      gradient_clip_z = paper_setting$gradient_clip_z,
      message_clip_xy = paper_setting$message_clip_xy,
      message_clip_z = paper_setting$message_clip_z,
      validation_r2 = r_squared(
        validation[[outcome]], paper_validation_prediction
      ),
      test_r2 = r_squared(y_test, paper_test_prediction),
      test_rmse = rmse(y_test, paper_test_prediction)
    )
    final_id <- final_id + 1L

    fit_practical <- fit_interactive_dp(
      y = y_train_private, x = x_train, z = z_train,
      epsilon_1 = epsilon, delta_1 = delta_1,
      epsilon_2 = epsilon, delta_2 = delta_2,
      rounds = practical_setting$rounds,
      eta = practical_setting$eta,
      beta_radius_x = configuration$clipping$beta_x,
      beta_radius_z = configuration$clipping$beta_z,
      gradient_clip_x = practical_setting$gradient_clip_x,
      gradient_clip_z = practical_setting$gradient_clip_z,
      message_clip_xy = configuration$clipping$message_xy,
      message_clip_z = configuration$clipping$message_z,
      data_mode = "split", seed = seed
    )
    practical_validation_prediction <- y_mean +
      as.numeric(x_validation %*% fit_practical$beta_x) +
      as.numeric(z_validation %*% fit_practical$beta_z)
    practical_test_prediction <- y_mean +
      as.numeric(x_test %*% fit_practical$beta_x) +
      as.numeric(z_test %*% fit_practical$beta_z)
    final_runs[[final_id]] <- data.frame(
      method = "interactive_practical",
      epsilon = epsilon,
      repetition = rep_id,
      seed = seed,
      rounds = practical_setting$rounds,
      eta = practical_setting$eta,
      gradient_clip_x = practical_setting$gradient_clip_x,
      gradient_clip_z = practical_setting$gradient_clip_z,
      message_clip_xy = configuration$clipping$message_xy,
      message_clip_z = configuration$clipping$message_z,
      validation_r2 = r_squared(
        validation[[outcome]], practical_validation_prediction
      ),
      test_r2 = r_squared(y_test, practical_test_prediction),
      test_rmse = rmse(y_test, practical_test_prediction)
    )
    final_id <- final_id + 1L

    fit_x <- fit_dp_x_only(
      y = y_train_private, x = x_train,
      epsilon = epsilon, delta = delta_1,
      rounds = x_setting$rounds,
      eta = x_setting$eta,
      beta_radius = configuration$clipping$beta_x_only,
      gradient_clip = x_setting$gradient_clip_x,
      data_mode = "split", seed = seed
    )
    x_validation_prediction <- y_mean +
      as.numeric(x_validation %*% fit_x$beta_x)
    x_test_prediction <- y_mean + as.numeric(x_test %*% fit_x$beta_x)
    final_runs[[final_id]] <- data.frame(
      method = "dp_x_only",
      epsilon = epsilon,
      repetition = rep_id,
      seed = seed,
      rounds = x_setting$rounds,
      eta = x_setting$eta,
      gradient_clip_x = x_setting$gradient_clip_x,
      gradient_clip_z = NA_real_,
      message_clip_xy = NA_real_,
      message_clip_z = NA_real_,
      validation_r2 = r_squared(
        validation[[outcome]], x_validation_prediction
      ),
      test_r2 = r_squared(y_test, x_test_prediction),
      test_rmse = rmse(y_test, x_test_prediction)
    )
    final_id <- final_id + 1L
  }
  message(sprintf("Completed final evaluation for epsilon=%g.", epsilon))
}

final_runs <- do.call(rbind, final_runs)
write.csv(
  final_runs,
  file.path(result_dir, "paper_schedule_final_runs.csv"),
  row.names = FALSE
)

final_keys <- interaction(
  final_runs$method, final_runs$epsilon, drop = TRUE
)
final_summary <- do.call(rbind, lapply(
  split(final_runs, final_keys),
  function(group) {
    cbind(
      group[1, c(
        "method", "epsilon", "rounds", "eta",
        "gradient_clip_x", "gradient_clip_z",
        "message_clip_xy", "message_clip_z"
      )],
      data.frame(
        n_repetitions = nrow(group),
        mean_validation_r2 = mean(group$validation_r2),
        sd_validation_r2 = sd(group$validation_r2),
        mean_test_r2 = mean(group$test_r2),
        sd_test_r2 = sd(group$test_r2),
        q10_test_r2 = as.numeric(quantile(group$test_r2, 0.1)),
        q90_test_r2 = as.numeric(quantile(group$test_r2, 0.9)),
        mean_test_rmse = mean(group$test_rmse)
      )
    )
  }
))
row.names(final_summary) <- NULL
write.csv(
  final_summary,
  file.path(result_dir, "paper_schedule_final_summary.csv"),
  row.names = FALSE
)

paper_runs <- final_runs[
  final_runs$method == "interactive_paper_schedule",
  c("epsilon", "repetition", "test_r2")
]
names(paper_runs)[3] <- "paper_test_r2"

make_contrast <- function(reference_method) {
  reference_runs <- final_runs[
    final_runs$method == reference_method,
    c("epsilon", "repetition", "test_r2")
  ]
  names(reference_runs)[3] <- "reference_test_r2"
  paired <- merge(
    paper_runs, reference_runs,
    by = c("epsilon", "repetition"),
    all = FALSE
  )
  differences <- paired$paper_test_r2 - paired$reference_test_r2
  do.call(rbind, lapply(
    split(seq_len(nrow(paired)), paired$epsilon),
    function(row_ids) {
      data.frame(
        epsilon = paired$epsilon[row_ids[1]],
        reference_method = reference_method,
        n_pairs = length(row_ids),
        mean_paper_minus_reference = mean(differences[row_ids]),
        sd_paper_minus_reference = sd(differences[row_ids]),
        paper_win_fraction = mean(differences[row_ids] > 0)
      )
    }
  ))
}

final_contrasts <- rbind(
  make_contrast("dp_x_only"),
  make_contrast("interactive_practical")
)
write.csv(
  final_contrasts,
  file.path(result_dir, "paper_schedule_final_contrasts.csv"),
  row.names = FALSE
)

references <- read.csv(file.path(
  source_result_dir, "nonprivate_references.csv"
))
figure_file <- file.path(
  figure_dir, "dp_mvp_paper_schedule_r2.png"
)
method_order <- c(
  "interactive_paper_schedule"
)
method_labels <- c(
  "Paper schedule (X + Z)"
)
method_colors <- c("#0072B2")
method_shapes <- c(16)
plot_ylim <- range(
  final_summary$q10_test_r2,
  final_summary$q90_test_r2,
  references$r2,
  finite = TRUE
)
plot_ylim <- plot_ylim + c(-0.02, 0.02)

png(
  figure_file, width = 1700, height = 1050, res = 180,
  type = "cairo"
)
par(mar = c(5, 5, 2, 1) + 0.1, family = "sans")
plot(
  eps_grid, rep(NA_real_, length(eps_grid)),
  type = "n", ylim = plot_ylim, xlab = "Privacy budget (epsilon)",
  ylab = "Held-out test R-squared", xaxt = "n"
)
axis(1, at = eps_grid, labels = eps_grid)
abline(h = 0, col = "grey75", lty = 3)
for (method_id in seq_along(method_order)) {
  group <- final_summary[
    final_summary$method == method_order[method_id],
  ]
  group <- group[order(group$epsilon), ]
  lines(
    group$epsilon, group$mean_test_r2,
    type = "b", lwd = 2.2, pch = method_shapes[method_id],
    col = method_colors[method_id]
  )
  arrows(
    group$epsilon, group$q10_test_r2,
    group$epsilon, group$q90_test_r2,
    angle = 90, code = 3, length = 0.04,
    col = method_colors[method_id]
  )
}
x_reference <- references$r2[
  references$method == "nonprivate_x_only"
]
xz_reference <- references$r2[
  references$method == "nonprivate_x_plus_z"
]
abline(h = x_reference, col = "grey35", lty = 2, lwd = 1.7)
abline(h = xz_reference, col = "black", lty = 5, lwd = 1.7)
legend(
  "bottomright",
  legend = c(
    method_labels,
    "Non-private OLS: X only",
    "Non-private OLS: X + Z"
  ),
  col = c(method_colors, "grey35", "black"),
  pch = c(method_shapes, NA, NA),
  lty = c(1, 2, 5),
  lwd = c(2.2, 1.7, 1.7),
  bty = "n", cex = 0.85
)
dev.off()

cat("Paper-schedule experiment complete.\n")
print(final_summary[, c(
  "method", "epsilon", "rounds", "eta",
  "mean_test_r2", "sd_test_r2"
)], row.names = FALSE)
