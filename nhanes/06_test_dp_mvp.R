#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else
  "scripts/06_test_dp_mvp.R"
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
source(file.path(script_dir, "04_dp_mvp_algorithms.R"))

set.seed(42)
n <- 240
x <- matrix(rnorm(n * 3), n, 3)
z <- matrix(rnorm(n * 2), n, 2)
y <- as.numeric(x %*% c(0.5, -0.25, 0.1) +
                  z %*% c(0.4, -0.2) + rnorm(n, sd = 0.5))

# Check the analytic Gaussian calibration at a representative budget.
epsilon_check <- 2
delta_check <- 1e-5
multiplier_check <- analytic_gaussian_multiplier(epsilon_check, delta_check)
mu_check <- 1 / multiplier_check
achieved_delta <- pnorm(mu_check / 2 - epsilon_check / mu_check) -
  exp(epsilon_check) * pnorm(-mu_check / 2 - epsilon_check / mu_check)
stopifnot(abs(achieved_delta - delta_check) < 1e-10)

# Replacement-adjacency sensitivities for the delayed paper schedule. These
# checks also ensure that calibration is dimension-invariant once participant
# gradients are clipped to a fixed L2 radius.
paper_calibration <- paper_split_noise_calibration(
  eta = 0.1, block_size = 60,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5
)
expected_multiplier <- analytic_gaussian_multiplier(2, 1e-5)
stopifnot(
  isTRUE(all.equal(paper_calibration$gradient_x_sensitivity,
                   2 * 0.1 * 8 / 60)),
  isTRUE(all.equal(paper_calibration$gradient_z_sensitivity,
                   2 * 0.1 * 8 / 60)),
  isTRUE(all.equal(paper_calibration$xy_message_sensitivity, 2 * 4)),
  isTRUE(all.equal(paper_calibration$z_message_sensitivity, 2 * 4)),
  isTRUE(all.equal(paper_calibration$gradient_x_noise_sd,
                   2 * 0.1 * 8 / 60 * expected_multiplier)),
  isTRUE(all.equal(paper_calibration$xy_message_noise_sd,
                   2 * 4 * expected_multiplier)),
  paper_calibration$clipping_geometry == "participant_l2",
  paper_calibration$adjacency == "replace_one_participant",
  paper_calibration$privacy_accountant == "parallel_exact_gaussian"
)

# Direct neighboring-record bounds attain the same factors of two.
gradient_a <- clip_l2(c(100, 0, 0), 8)
gradient_b <- clip_l2(c(-100, 0, 0), 8)
gradient_update_difference <- 0.1 / 60 *
  sqrt(sum((gradient_a - gradient_b)^2))
message_difference <- abs(clip_scalar(100, 4) - clip_scalar(-100, 4))
stopifnot(
  isTRUE(all.equal(gradient_update_difference, 2 * 0.1 * 8 / 60)),
  isTRUE(all.equal(message_difference, 2 * 4))
)

# Check the Gaussian RDP composition calibration and conversion back to the
# requested total (epsilon, delta).
rdp_releases <- 10L
rdp_multiplier <- rdp_gaussian_multiplier(
  epsilon_check, delta_check, rdp_releases
)
rdp_rho <- rdp_releases / (2 * rdp_multiplier^2)
rdp_epsilon_achieved <- rdp_rho +
  2 * sqrt(rdp_rho * log(1 / delta_check))
stopifnot(abs(rdp_epsilon_achieved - epsilon_check) < 1e-10)

fit_x_split <- fit_dp_x_only(
  y, x, epsilon = 2, delta = 1e-5, rounds = 3, eta = 0.1,
  beta_radius = 3, gradient_clip = 8, data_mode = "split", seed = 11
)
fit_x_reuse <- fit_dp_x_only(
  y, x, epsilon = 2, delta = 1e-5, rounds = 3, eta = 0.1,
  beta_radius = 3, gradient_clip = 8, data_mode = "reuse", seed = 11
)
stopifnot(
  all(is.finite(fit_x_split$beta_x)),
  all(is.finite(fit_x_reuse$beta_x)),
  fit_x_split$releases_per_participant == 1,
  fit_x_reuse$releases_per_participant == 3,
  isTRUE(all.equal(fit_x_reuse$epsilon_event, 2 / 3)),
  sum(fit_x_split$block_sizes) == n
)

fit_x_reuse_rdp <- fit_dp_x_only(
  y, x, epsilon = 2, delta = 1e-5, rounds = 3, eta = 0.1,
  beta_radius = 3, gradient_clip = 8, data_mode = "reuse", seed = 11,
  privacy_accountant = "rdp"
)
stopifnot(
  all(is.finite(fit_x_reuse_rdp$beta_x)),
  fit_x_reuse_rdp$privacy_accountant == "rdp",
  is.na(fit_x_reuse_rdp$epsilon_event),
  is.na(fit_x_reuse_rdp$delta_event),
  fit_x_reuse_rdp$rho_total > 0
)

fit_x_control <- fit_dp_x_only(
  y, x, epsilon = 2, delta = 1e-5, rounds = 3, eta = 0.1,
  beta_radius = 3, gradient_clip = 8, data_mode = "reuse", seed = 11,
  private = FALSE
)
stopifnot(
  !fit_x_control$private,
  fit_x_control$releases_per_participant == 0,
  all(fit_x_control$diagnostics$gradient_noise_sd == 0),
  all(fit_x_control$diagnostics$gradient_clip_fraction >= 0),
  all(fit_x_control$diagnostics$gradient_clip_fraction <= 1)
)

fit_joint_split <- fit_interactive_dp(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 3, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  data_mode = "split", seed = 12
)
fit_joint_reuse <- fit_interactive_dp(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 3, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  data_mode = "reuse", seed = 12
)
stopifnot(
  all(is.finite(fit_joint_split$beta_x)),
  all(is.finite(fit_joint_split$beta_z)),
  all(is.finite(fit_joint_reuse$beta_x)),
  all(is.finite(fit_joint_reuse$beta_z)),
  fit_joint_split$releases_per_participant_1 == 1,
  fit_joint_split$releases_per_participant_2 == 1,
  fit_joint_reuse$releases_per_participant_1 == 6,
  fit_joint_reuse$releases_per_participant_2 == 6,
  isTRUE(all.equal(fit_joint_reuse$epsilon_1_event, 2 / 6)),
  isTRUE(all.equal(fit_joint_reuse$epsilon_2_event, 2 / 6)),
  sum(fit_joint_split$x_block_sizes) +
    sum(fit_joint_split$z_block_sizes) == n
)

fit_joint_reuse_rdp <- fit_interactive_dp(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 3, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  data_mode = "reuse", seed = 12,
  privacy_accountant = "rdp"
)
stopifnot(
  all(is.finite(fit_joint_reuse_rdp$beta_x)),
  all(is.finite(fit_joint_reuse_rdp$beta_z)),
  fit_joint_reuse_rdp$privacy_accountant == "rdp",
  is.na(fit_joint_reuse_rdp$epsilon_1_event),
  is.na(fit_joint_reuse_rdp$epsilon_2_event),
  fit_joint_reuse_rdp$rho_total_1 > 0,
  fit_joint_reuse_rdp$rho_total_2 > 0
)

fit_joint_control <- fit_interactive_dp(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 3, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  data_mode = "reuse", seed = 12, private = FALSE
)
stopifnot(
  !fit_joint_control$private,
  fit_joint_control$releases_per_participant_1 == 0,
  fit_joint_control$releases_per_participant_2 == 0,
  all(fit_joint_control$diagnostics$z_message_noise_sd == 0),
  all(fit_joint_control$diagnostics$gradient_x_noise_sd == 0),
  all(fit_joint_control$diagnostics$xy_message_noise_sd == 0),
  all(fit_joint_control$diagnostics$gradient_z_noise_sd == 0),
  all(fit_joint_control$diagnostics$gradient_x_clip_fraction >= 0),
  all(fit_joint_control$diagnostics$gradient_x_clip_fraction <= 1),
  all(fit_joint_control$diagnostics$gradient_z_clip_fraction >= 0),
  all(fit_joint_control$diagnostics$gradient_z_clip_fraction <= 1)
)

# Repeated seeds must reproduce identical private outputs.
fit_joint_split_again <- fit_interactive_dp(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 3, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  data_mode = "split", seed = 12
)
stopifnot(
  isTRUE(all.equal(fit_joint_split$beta_x,
                   fit_joint_split_again$beta_x)),
  isTRUE(all.equal(fit_joint_split$beta_z,
                   fit_joint_split_again$beta_z))
)

# Paper-schedule routine: the first X and Z updates consume initialized zero
# cross-server messages. With noise disabled and T=1, beta_Z must remain zero.
fit_paper_one_round_control <- fit_interactive_paper_split(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 1, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  seed = 21, private = FALSE
)
stopifnot(
  any(abs(fit_paper_one_round_control$beta_x) > 0),
  all(fit_paper_one_round_control$beta_z == 0),
  fit_paper_one_round_control$diagnostics$x_used_initialized_zero_message,
  fit_paper_one_round_control$diagnostics$z_used_initialized_zero_message,
  is.na(fit_paper_one_round_control$diagnostics$xy_message_target_block),
  is.na(fit_paper_one_round_control$diagnostics$z_message_target_block)
)

# With T=2, round 1 must prepare v_Z for J_3 and v_XY for J_4, which are
# consumed by round 2. Exact replacement-calibrated scales are deterministic.
fit_paper_two_round <- fit_interactive_paper_split(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 2, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  seed = 22
)
paper_block_size <- floor(n / 4)
expected_paper_calibration <- paper_split_noise_calibration(
  eta = 0.1, block_size = paper_block_size,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5
)
expected_paper_gradient_x_sd <-
  expected_paper_calibration$gradient_x_noise_sd
expected_paper_gradient_z_sd <-
  expected_paper_calibration$gradient_z_noise_sd
expected_paper_message_sd <- expected_paper_calibration$xy_message_noise_sd
stopifnot(
  identical(
    fit_paper_two_round$diagnostics$xy_message_target_block,
    c(4L, NA_integer_)
  ),
  identical(
    fit_paper_two_round$diagnostics$z_message_target_block,
    c(3L, NA_integer_)
  ),
  isTRUE(all.equal(
    unique(fit_paper_two_round$diagnostics$gradient_x_noise_sd),
    expected_paper_gradient_x_sd
  )),
  isTRUE(all.equal(
    unique(fit_paper_two_round$diagnostics$gradient_z_noise_sd),
    expected_paper_gradient_z_sd
  )),
  isTRUE(all.equal(
    fit_paper_two_round$diagnostics$xy_message_noise_sd[1],
    expected_paper_message_sd
  )),
  isTRUE(all.equal(
    fit_paper_two_round$diagnostics$z_message_noise_sd[1],
    expected_paper_message_sd
  )),
  all(fit_paper_two_round$diagnostics$gradient_x_sensitivity ==
        2 * 0.1 * 8 / paper_block_size),
  all(fit_paper_two_round$diagnostics$xy_message_sensitivity == 2 * 4),
  all(fit_paper_two_round$diagnostics$clipping_geometry ==
        "participant_l2"),
  all(fit_paper_two_round$diagnostics$adjacency ==
        "replace_one_participant"),
  fit_paper_two_round$privacy_accountant == "parallel_exact_gaussian",
  fit_paper_two_round$releases_per_participant_1 == 1L,
  fit_paper_two_round$releases_per_participant_2 == 1L,
  fit_paper_two_round$used_n == 4 * paper_block_size,
  length(fit_paper_two_round$unused_indices) == n - 4 * paper_block_size
)

# An infinite privacy budget at one server is implemented by disabling only
# that server's two noise sources. Noise from the other server remains active.
fit_paper_yx_nonprivate <- fit_interactive_paper_split(
  y, x, z,
  epsilon_1 = Inf, delta_1 = 1e-5,
  epsilon_2 = 2, delta_2 = 1e-5,
  rounds = 2, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  seed = 23, private_1 = FALSE, private_2 = TRUE
)
fit_paper_z_nonprivate <- fit_interactive_paper_split(
  y, x, z,
  epsilon_1 = 2, delta_1 = 1e-5,
  epsilon_2 = Inf, delta_2 = 1e-5,
  rounds = 2, eta = 0.1,
  beta_radius_x = 3, beta_radius_z = 3,
  gradient_clip_x = 8, gradient_clip_z = 8,
  message_clip_xy = 4, message_clip_z = 4,
  seed = 24, private_1 = TRUE, private_2 = FALSE
)
stopifnot(
  !fit_paper_yx_nonprivate$private_1,
  fit_paper_yx_nonprivate$private_2,
  all(fit_paper_yx_nonprivate$diagnostics$gradient_x_noise_sd == 0),
  fit_paper_yx_nonprivate$diagnostics$xy_message_noise_sd[1] == 0,
  all(fit_paper_yx_nonprivate$diagnostics$gradient_z_noise_sd > 0),
  fit_paper_yx_nonprivate$diagnostics$z_message_noise_sd[1] > 0,
  fit_paper_z_nonprivate$private_1,
  !fit_paper_z_nonprivate$private_2,
  all(fit_paper_z_nonprivate$diagnostics$gradient_x_noise_sd > 0),
  fit_paper_z_nonprivate$diagnostics$xy_message_noise_sd[1] > 0,
  all(fit_paper_z_nonprivate$diagnostics$gradient_z_noise_sd == 0),
  fit_paper_z_nonprivate$diagnostics$z_message_noise_sd[1] == 0
)

cat("All DP MVP algorithm tests passed.\n")
