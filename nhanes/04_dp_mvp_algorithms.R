# Reusable differentially private regression routines for the NHANES MVP.
#
# Privacy unit: replacement of one participant record at one server.
#
# Two-server model:
#   Server 1 holds (Y, X)
#   Server 2 holds Z
#
# "split" gives each participant to exactly one release per server, so the
# full server budget is available for that release (parallel composition).
# "reuse" uses every participant in every round. The total server budget is
# calibrated across all releases using either basic sequential composition or
# Gaussian-specific Renyi differential privacy composition.
#
# The interactive routine follows the alternating residual-message structure
# in the paper's interact-symm*.R simulations. Unlike those prototypes, all
# clipping constants are fixed inputs: no private round chooses a clipping
# threshold from its own data.

clip_scalar <- function(x, radius) {
  stopifnot(length(radius) == 1L, is.finite(radius), radius > 0)
  sign(x) * pmin(abs(x), radius)
}

clip_l2 <- function(x, radius) {
  stopifnot(length(radius) == 1L, is.finite(radius), radius > 0)
  norm_x <- sqrt(sum(x^2))
  if (!is.finite(norm_x) || norm_x == 0 || norm_x <= radius) {
    return(x)
  }
  x * (radius / norm_x)
}

clip_l2_rows <- function(x, radius) {
  x <- as.matrix(x)
  stopifnot(length(radius) == 1L, is.finite(radius), radius > 0)
  norms <- sqrt(rowSums(x^2))
  scales <- pmin(1, radius / pmax(norms, .Machine$double.eps))
  x * scales
}

project_l2 <- function(beta, radius) {
  clip_l2(beta, radius)
}

# Exact calibration of the Gaussian mechanism using its privacy-loss tradeoff.
# If mu = sensitivity / sigma, then
# delta(epsilon) = Phi(mu/2 - epsilon/mu)
#                  - exp(epsilon) Phi(-mu/2 - epsilon/mu).
.gaussian_multiplier_cache <- new.env(parent = emptyenv())

analytic_gaussian_multiplier <- function(epsilon, delta) {
  stopifnot(length(epsilon) == 1L, is.finite(epsilon), epsilon > 0)
  stopifnot(length(delta) == 1L, is.finite(delta), delta > 0, delta < 1)
  cache_key <- sprintf("%.17g|%.17g", epsilon, delta)
  if (exists(cache_key, envir = .gaussian_multiplier_cache, inherits = FALSE)) {
    return(get(cache_key, envir = .gaussian_multiplier_cache, inherits = FALSE))
  }

  achieved_delta <- function(log_multiplier) {
    multiplier <- exp(log_multiplier)
    mu <- 1 / multiplier
    first <- pnorm(mu / 2 - epsilon / mu)
    second_log <- epsilon + pnorm(-mu / 2 - epsilon / mu, log.p = TRUE)
    second <- if (second_log < log(.Machine$double.xmin)) 0 else exp(second_log)
    max(0, first - second)
  }

  objective <- function(log_multiplier) achieved_delta(log_multiplier) - delta
  lower <- -12
  upper <- 12
  while (objective(lower) < 0) lower <- lower - 4
  while (objective(upper) > 0) upper <- upper + 4
  multiplier <- exp(
    uniroot(objective, interval = c(lower, upper), tol = 1e-12)$root
  )
  assign(cache_key, multiplier, envir = .gaussian_multiplier_cache)
  multiplier
}

gaussian_sd <- function(sensitivity, epsilon, delta) {
  stopifnot(is.finite(sensitivity), sensitivity >= 0)
  if (sensitivity == 0) return(0)
  sensitivity * analytic_gaussian_multiplier(epsilon, delta)
}

# Exact Gaussian calibration for the delayed, disjoint-block NHANES
# mechanism. The privacy unit is replacement of one participant record.
# Participant gradients are clipped to an L2 ball, so their vector
# sensitivity has no additional dimension factor. A block of scalar messages
# is one vector release; replacing one participant changes one coordinate.
paper_split_noise_calibration <- function(
    eta, block_size,
    gradient_clip_x, gradient_clip_z,
    message_clip_xy, message_clip_z,
    epsilon_1, delta_1, epsilon_2, delta_2,
    private_1 = TRUE, private_2 = TRUE) {
  stopifnot(
    is.finite(eta), eta > 0,
    length(block_size) == 1L, is.finite(block_size), block_size >= 1,
    is.finite(gradient_clip_x), gradient_clip_x > 0,
    is.finite(gradient_clip_z), gradient_clip_z > 0,
    is.finite(message_clip_xy), message_clip_xy > 0,
    is.finite(message_clip_z), message_clip_z > 0,
    length(private_1) == 1L, !is.na(private_1),
    length(private_2) == 1L, !is.na(private_2)
  )

  gradient_x_sensitivity <- 2 * eta * gradient_clip_x / block_size
  gradient_z_sensitivity <- 2 * eta * gradient_clip_z / block_size
  xy_message_sensitivity <- 2 * message_clip_xy
  z_message_sensitivity <- 2 * message_clip_z
  multiplier_1 <- if (private_1) {
    analytic_gaussian_multiplier(epsilon_1, delta_1)
  } else {
    0
  }
  multiplier_2 <- if (private_2) {
    analytic_gaussian_multiplier(epsilon_2, delta_2)
  } else {
    0
  }

  list(
    gradient_x_sensitivity = gradient_x_sensitivity,
    gradient_z_sensitivity = gradient_z_sensitivity,
    xy_message_sensitivity = xy_message_sensitivity,
    z_message_sensitivity = z_message_sensitivity,
    multiplier_1 = multiplier_1,
    multiplier_2 = multiplier_2,
    gradient_x_noise_sd = gradient_x_sensitivity * multiplier_1,
    gradient_z_noise_sd = gradient_z_sensitivity * multiplier_2,
    xy_message_noise_sd = xy_message_sensitivity * multiplier_1,
    z_message_noise_sd = z_message_sensitivity * multiplier_2,
    clipping_geometry = "participant_l2",
    adjacency = "replace_one_participant",
    privacy_accountant = "parallel_exact_gaussian"
  )
}

rdp_gaussian_multiplier <- function(epsilon, delta, n_releases) {
  stopifnot(length(epsilon) == 1L, is.finite(epsilon), epsilon > 0)
  stopifnot(length(delta) == 1L, is.finite(delta), delta > 0, delta < 1)
  stopifnot(
    length(n_releases) == 1L, is.finite(n_releases),
    n_releases >= 1, n_releases == as.integer(n_releases)
  )

  # A Gaussian mechanism with normalized noise m = sigma / sensitivity is
  # (alpha, alpha / (2 m^2))-RDP. Under k-fold adaptive composition, the
  # RDP parameters add. Optimizing the standard RDP-to-(epsilon, delta)
  # conversion over alpha yields
  #
  #   epsilon = rho + 2 sqrt(rho log(1 / delta)),
  #   rho = k / (2 m^2).
  #
  # The algebraically equivalent ratio below avoids cancellation when epsilon
  # is small relative to log(1 / delta).
  log_delta <- log(1 / delta)
  sqrt_rho <- epsilon /
    (sqrt(log_delta + epsilon) + sqrt(log_delta))
  rho_total <- sqrt_rho^2
  sqrt(n_releases / (2 * rho_total))
}

calibrate_composed_gaussian <- function(
    epsilon, delta, n_releases,
    accountant = c("basic", "rdp")) {
  accountant <- match.arg(accountant)
  stopifnot(
    length(n_releases) == 1L, is.finite(n_releases),
    n_releases >= 1, n_releases == as.integer(n_releases)
  )

  if (accountant == "basic") {
    epsilon_event <- epsilon / n_releases
    delta_event <- delta / n_releases
    multiplier <- analytic_gaussian_multiplier(epsilon_event, delta_event)
    rho_total <- NA_real_
  } else {
    epsilon_event <- NA_real_
    delta_event <- NA_real_
    multiplier <- rdp_gaussian_multiplier(
      epsilon, delta, n_releases
    )
    rho_total <- n_releases / (2 * multiplier^2)
  }

  list(
    accountant = accountant,
    n_releases = as.integer(n_releases),
    epsilon_event = epsilon_event,
    delta_event = delta_event,
    noise_multiplier = multiplier,
    rho_total = rho_total
  )
}

make_disjoint_blocks <- function(n, n_blocks, seed) {
  stopifnot(n >= n_blocks, n_blocks >= 1)
  set.seed(seed)
  shuffled <- sample.int(n)
  labels <- rep(seq_len(n_blocks), length.out = n)
  split(shuffled, labels)
}

validate_common_inputs <- function(y, x, epsilon, delta, rounds, eta,
                                   beta_radius, gradient_clip) {
  x <- as.matrix(x)
  stopifnot(length(y) == nrow(x), nrow(x) >= 2, ncol(x) >= 1)
  stopifnot(all(is.finite(y)), all(is.finite(x)))
  stopifnot(epsilon > 0, delta > 0, delta < 1)
  stopifnot(rounds >= 1, eta > 0, beta_radius > 0, gradient_clip > 0)
  invisible(TRUE)
}

fit_dp_x_only <- function(
    y, x, epsilon, delta, rounds, eta, beta_radius, gradient_clip,
    data_mode = c("split", "reuse"), seed = 1L, private = TRUE,
    privacy_accountant = c("basic", "rdp")) {
  data_mode <- match.arg(data_mode)
  privacy_accountant <- match.arg(privacy_accountant)
  x <- as.matrix(x)
  y <- as.numeric(y)
  validate_common_inputs(
    y, x, epsilon, delta, rounds, eta, beta_radius, gradient_clip
  )

  n <- length(y)
  d_x <- ncol(x)
  if (data_mode == "split") {
    blocks <- make_disjoint_blocks(n, rounds, seed)
    epsilon_event <- if (private) epsilon else NA_real_
    delta_event <- if (private) delta else NA_real_
    noise_multiplier <- if (private) {
      analytic_gaussian_multiplier(epsilon, delta)
    } else {
      NA_real_
    }
    rho_total <- NA_real_
    accountant_used <- "parallel_exact_gaussian"
    releases_per_participant <- if (private) 1L else 0L
  } else {
    blocks <- rep(list(seq_len(n)), rounds)
    calibration <- if (private) {
      calibrate_composed_gaussian(
        epsilon, delta, rounds, privacy_accountant
      )
    } else {
      list(
        epsilon_event = NA_real_, delta_event = NA_real_,
        noise_multiplier = NA_real_, rho_total = NA_real_
      )
    }
    epsilon_event <- calibration$epsilon_event
    delta_event <- calibration$delta_event
    noise_multiplier <- calibration$noise_multiplier
    rho_total <- calibration$rho_total
    accountant_used <- privacy_accountant
    releases_per_participant <- if (private) rounds else 0L
  }

  beta <- numeric(d_x)
  beta_path <- matrix(NA_real_, nrow = rounds, ncol = d_x)
  diagnostics <- vector("list", rounds)

  set.seed(seed + 100003L)
  for (round_id in seq_len(rounds)) {
    idx <- blocks[[round_id]]
    residual <- as.numeric(x[idx, , drop = FALSE] %*% beta) - y[idx]
    gradients <- x[idx, , drop = FALSE] * residual
    gradient_norms <- sqrt(rowSums(gradients^2))
    gradient_clip_fraction <- mean(gradient_norms > gradient_clip)
    gradients <- clip_l2_rows(gradients, gradient_clip)
    mean_gradient <- colMeans(gradients)

    sensitivity <- 2 * gradient_clip / length(idx)
    noise_sd <- if (private) {
      sensitivity * noise_multiplier
    } else {
      0
    }
    noise <- if (private) rnorm(d_x, mean = 0, sd = noise_sd) else numeric(d_x)
    beta_unprojected <- beta - eta * (mean_gradient + noise)
    beta_projected <- sqrt(sum(beta_unprojected^2)) > beta_radius
    beta <- project_l2(beta_unprojected, beta_radius)
    beta_path[round_id, ] <- beta
    diagnostics[[round_id]] <- data.frame(
      round = round_id,
      block_size = length(idx),
      gradient_clip_fraction = gradient_clip_fraction,
      beta_projection = beta_projected,
      gradient_noise_sd = noise_sd
    )
  }

  list(
    beta_x = beta,
    beta_x_path = beta_path,
    diagnostics = do.call(rbind, diagnostics),
    private = private,
    data_mode = data_mode,
    rounds = rounds,
    eta = eta,
    epsilon_total = epsilon,
    delta_total = delta,
    epsilon_event = epsilon_event,
    delta_event = delta_event,
    privacy_accountant = accountant_used,
    noise_multiplier = noise_multiplier,
    rho_total = rho_total,
    releases_per_participant = releases_per_participant,
    block_sizes = vapply(blocks, length, integer(1))
  )
}

fit_interactive_dp <- function(
    y, x, z,
    epsilon_1, delta_1, epsilon_2, delta_2,
    rounds, eta, beta_radius_x, beta_radius_z,
    gradient_clip_x, gradient_clip_z,
    message_clip_xy, message_clip_z,
    data_mode = c("split", "reuse"), seed = 1L, private = TRUE,
    privacy_accountant = c("basic", "rdp")) {
  data_mode <- match.arg(data_mode)
  privacy_accountant <- match.arg(privacy_accountant)
  x <- as.matrix(x)
  z <- as.matrix(z)
  y <- as.numeric(y)

  validate_common_inputs(
    y, x, epsilon_1, delta_1, rounds, eta,
    beta_radius_x, gradient_clip_x
  )
  stopifnot(nrow(z) == nrow(x), ncol(z) >= 1, all(is.finite(z)))
  stopifnot(epsilon_2 > 0, delta_2 > 0, delta_2 < 1)
  stopifnot(beta_radius_z > 0, gradient_clip_z > 0)
  stopifnot(message_clip_xy > 0, message_clip_z > 0)

  n <- length(y)
  d_x <- ncol(x)
  d_z <- ncol(z)

  if (data_mode == "split") {
    split_blocks <- make_disjoint_blocks(n, 2 * rounds, seed)
    x_blocks <- split_blocks[seq(1, 2 * rounds, by = 2)]
    z_blocks <- split_blocks[seq(2, 2 * rounds, by = 2)]
    epsilon_1_event <- if (private) epsilon_1 else NA_real_
    delta_1_event <- if (private) delta_1 else NA_real_
    epsilon_2_event <- if (private) epsilon_2 else NA_real_
    delta_2_event <- if (private) delta_2 else NA_real_
    noise_multiplier_1 <- if (private) {
      analytic_gaussian_multiplier(epsilon_1, delta_1)
    } else {
      NA_real_
    }
    noise_multiplier_2 <- if (private) {
      analytic_gaussian_multiplier(epsilon_2, delta_2)
    } else {
      NA_real_
    }
    rho_total_1 <- NA_real_
    rho_total_2 <- NA_real_
    accountant_used <- "parallel_exact_gaussian"
    releases_per_participant_1 <- if (private) 1L else 0L
    releases_per_participant_2 <- if (private) 1L else 0L
  } else {
    x_blocks <- rep(list(seq_len(n)), rounds)
    z_blocks <- rep(list(seq_len(n)), rounds)
    # Each server makes two releases per round: one gradient and one residual
    # message. The selected accountant calibrates a common normalized Gaussian
    # noise multiplier across all 2T releases at that server.
    calibration_1 <- if (private) {
      calibrate_composed_gaussian(
        epsilon_1, delta_1, 2 * rounds, privacy_accountant
      )
    } else {
      list(
        epsilon_event = NA_real_, delta_event = NA_real_,
        noise_multiplier = NA_real_, rho_total = NA_real_
      )
    }
    calibration_2 <- if (private) {
      calibrate_composed_gaussian(
        epsilon_2, delta_2, 2 * rounds, privacy_accountant
      )
    } else {
      list(
        epsilon_event = NA_real_, delta_event = NA_real_,
        noise_multiplier = NA_real_, rho_total = NA_real_
      )
    }
    epsilon_1_event <- calibration_1$epsilon_event
    delta_1_event <- calibration_1$delta_event
    epsilon_2_event <- calibration_2$epsilon_event
    delta_2_event <- calibration_2$delta_event
    noise_multiplier_1 <- calibration_1$noise_multiplier
    noise_multiplier_2 <- calibration_2$noise_multiplier
    rho_total_1 <- calibration_1$rho_total
    rho_total_2 <- calibration_2$rho_total
    accountant_used <- privacy_accountant
    releases_per_participant_1 <- if (private) 2L * rounds else 0L
    releases_per_participant_2 <- if (private) 2L * rounds else 0L
  }

  beta_x <- numeric(d_x)
  beta_z <- numeric(d_z)
  beta_x_path <- matrix(NA_real_, nrow = rounds, ncol = d_x)
  beta_z_path <- matrix(NA_real_, nrow = rounds, ncol = d_z)
  diagnostics <- vector("list", rounds)

  set.seed(seed + 200003L)
  for (round_id in seq_len(rounds)) {
    # Direction 2 -> 1 on the X-update block.
    idx_x <- x_blocks[[round_id]]
    z_signal_raw <- as.numeric(z[idx_x, , drop = FALSE] %*% beta_z)
    z_message_clip_fraction <- mean(abs(z_signal_raw) > message_clip_z)
    z_signal <- clip_scalar(z_signal_raw, message_clip_z)
    z_message_sd <- if (private) {
      2 * message_clip_z * noise_multiplier_2
    } else {
      0
    }
    private_z_signal <- z_signal +
      if (private) rnorm(length(idx_x), sd = z_message_sd) else 0

    residual_x <- as.numeric(x[idx_x, , drop = FALSE] %*% beta_x) +
      private_z_signal - y[idx_x]
    gradients_x <- x[idx_x, , drop = FALSE] * residual_x
    gradient_x_norms <- sqrt(rowSums(gradients_x^2))
    gradient_x_clip_fraction <- mean(gradient_x_norms > gradient_clip_x)
    gradients_x <- clip_l2_rows(gradients_x, gradient_clip_x)
    gradient_x_sd <- if (private) {
      2 * gradient_clip_x / length(idx_x) * noise_multiplier_1
    } else {
      0
    }
    private_gradient_x <- colMeans(gradients_x) +
      if (private) rnorm(d_x, sd = gradient_x_sd) else 0
    beta_x_unprojected <- beta_x - eta * private_gradient_x
    beta_x_projected <- sqrt(sum(beta_x_unprojected^2)) > beta_radius_x
    beta_x <- project_l2(beta_x_unprojected, beta_radius_x)

    # Direction 1 -> 2 on the Z-update block.
    idx_z <- z_blocks[[round_id]]
    xy_residual_raw <- as.numeric(
      x[idx_z, , drop = FALSE] %*% beta_x
    ) - y[idx_z]
    xy_message_clip_fraction <- mean(abs(xy_residual_raw) > message_clip_xy)
    xy_residual <- clip_scalar(xy_residual_raw, message_clip_xy)
    xy_message_sd <- if (private) {
      2 * message_clip_xy * noise_multiplier_1
    } else {
      0
    }
    private_xy_residual <- xy_residual +
      if (private) rnorm(length(idx_z), sd = xy_message_sd) else 0

    residual_z <- as.numeric(z[idx_z, , drop = FALSE] %*% beta_z) +
      private_xy_residual
    gradients_z <- z[idx_z, , drop = FALSE] * residual_z
    gradient_z_norms <- sqrt(rowSums(gradients_z^2))
    gradient_z_clip_fraction <- mean(gradient_z_norms > gradient_clip_z)
    gradients_z <- clip_l2_rows(gradients_z, gradient_clip_z)
    gradient_z_sd <- if (private) {
      2 * gradient_clip_z / length(idx_z) * noise_multiplier_2
    } else {
      0
    }
    private_gradient_z <- colMeans(gradients_z) +
      if (private) rnorm(d_z, sd = gradient_z_sd) else 0
    beta_z_unprojected <- beta_z - eta * private_gradient_z
    beta_z_projected <- sqrt(sum(beta_z_unprojected^2)) > beta_radius_z
    beta_z <- project_l2(beta_z_unprojected, beta_radius_z)

    beta_x_path[round_id, ] <- beta_x
    beta_z_path[round_id, ] <- beta_z
    diagnostics[[round_id]] <- data.frame(
      round = round_id,
      x_block_size = length(idx_x),
      z_block_size = length(idx_z),
      z_message_clip_fraction = z_message_clip_fraction,
      gradient_x_clip_fraction = gradient_x_clip_fraction,
      beta_x_projection = beta_x_projected,
      xy_message_clip_fraction = xy_message_clip_fraction,
      gradient_z_clip_fraction = gradient_z_clip_fraction,
      beta_z_projection = beta_z_projected,
      z_message_noise_sd = z_message_sd,
      gradient_x_noise_sd = gradient_x_sd,
      xy_message_noise_sd = xy_message_sd,
      gradient_z_noise_sd = gradient_z_sd
    )
  }

  list(
    beta_x = beta_x,
    beta_z = beta_z,
    beta_x_path = beta_x_path,
    beta_z_path = beta_z_path,
    diagnostics = do.call(rbind, diagnostics),
    private = private,
    data_mode = data_mode,
    rounds = rounds,
    eta = eta,
    epsilon_1_total = epsilon_1,
    delta_1_total = delta_1,
    epsilon_2_total = epsilon_2,
    delta_2_total = delta_2,
    epsilon_1_event = epsilon_1_event,
    delta_1_event = delta_1_event,
    epsilon_2_event = epsilon_2_event,
    delta_2_event = delta_2_event,
    privacy_accountant = accountant_used,
    noise_multiplier_1 = noise_multiplier_1,
    noise_multiplier_2 = noise_multiplier_2,
    rho_total_1 = rho_total_1,
    rho_total_2 = rho_total_2,
    releases_per_participant_1 = releases_per_participant_1,
    releases_per_participant_2 = releases_per_participant_2,
    x_block_sizes = vapply(x_blocks, length, integer(1)),
    z_block_sizes = vapply(z_blocks, length, integer(1))
  )
}

# Paper-schedule symmetric interactive algorithm.
#
# This routine follows Algorithm 3's displayed delayed-message pipeline:
#   * X updates use J_{2t+1}; Z updates use J_{2t+2}.
#   * after the X update, Server 1 prepares v_XY for J_{2t+4};
#   * after the Z update, Server 2 prepares v_Z for J_{2t+3};
#   * v_Z on J_1 and v_XY on J_2 are initialized to zero.
#
# All releases use exact analytic-Gaussian calibration for replacement
# adjacency. Gradient sensitivities are 2 * eta * R / m after participant-L2
# clipping; scalar-message vector sensitivities are 2 * R. The disjoint block
# schedule gives each participant at most one release at each server, so the
# full corresponding server budget applies by parallel composition.
#
# This function intentionally supports disjoint sample splitting only. It does
# not use sequential composition, RDP composition, or data reuse.
fit_interactive_paper_split <- function(
    y, x, z,
    epsilon_1, delta_1, epsilon_2, delta_2,
    rounds, eta, beta_radius_x, beta_radius_z,
    gradient_clip_x, gradient_clip_z,
    message_clip_xy, message_clip_z,
    seed = 1L, private = TRUE,
    private_1 = private, private_2 = private) {
  x <- as.matrix(x)
  z <- as.matrix(z)
  y <- as.numeric(y)

  validate_common_inputs(
    y, x, epsilon_1, delta_1, rounds, eta,
    beta_radius_x, gradient_clip_x
  )
  stopifnot(nrow(z) == nrow(x), ncol(z) >= 1, all(is.finite(z)))
  stopifnot(epsilon_2 > 0, delta_2 > 0, delta_2 < 1)
  stopifnot(beta_radius_z > 0, gradient_clip_z > 0)
  stopifnot(message_clip_xy > 0, message_clip_z > 0)
  stopifnot(
    length(private_1) == 1L, !is.na(private_1),
    length(private_2) == 1L, !is.na(private_2)
  )

  n <- length(y)
  d_x <- ncol(x)
  d_z <- ncol(z)
  n_blocks <- 2L * rounds
  block_size <- floor(n / n_blocks)
  if (block_size < 1L) {
    stop("n is too small for 2*rounds nonempty blocks.")
  }

  set.seed(seed)
  shuffled <- sample.int(n)
  used_n <- n_blocks * block_size
  used_indices <- shuffled[seq_len(used_n)]
  blocks <- split(
    used_indices,
    rep(seq_len(n_blocks), each = block_size)
  )
  unused_indices <- if (used_n < n) shuffled[(used_n + 1L):n] else integer(0)

  beta_x <- numeric(d_x)
  beta_z <- numeric(d_z)
  beta_x_path <- matrix(NA_real_, nrow = rounds, ncol = d_x)
  beta_z_path <- matrix(NA_real_, nrow = rounds, ncol = d_z)

  # Only the first two blocks need explicit boundary values. Every later
  # message is prepared by the preceding outer iteration.
  v_z <- rep(NA_real_, n)
  v_xy <- rep(NA_real_, n)
  v_z[blocks[[1L]]] <- 0
  v_xy[blocks[[2L]]] <- 0

  calibration <- paper_split_noise_calibration(
    eta = eta, block_size = block_size,
    gradient_clip_x = gradient_clip_x,
    gradient_clip_z = gradient_clip_z,
    message_clip_xy = message_clip_xy,
    message_clip_z = message_clip_z,
    epsilon_1 = epsilon_1, delta_1 = delta_1,
    epsilon_2 = epsilon_2, delta_2 = delta_2,
    private_1 = private_1, private_2 = private_2
  )
  gradient_x_noise_sd <- calibration$gradient_x_noise_sd
  gradient_z_noise_sd <- calibration$gradient_z_noise_sd
  xy_message_noise_sd <- calibration$xy_message_noise_sd
  z_message_noise_sd <- calibration$z_message_noise_sd

  diagnostics <- vector("list", rounds)
  set.seed(seed + 300003L)

  for (round_id in seq_len(rounds)) {
    t <- round_id - 1L

    # Server 1 update on J_{2t+1}, consuming the previously prepared v_Z.
    idx_x <- blocks[[2L * t + 1L]]
    if (any(!is.finite(v_z[idx_x]))) {
      stop("Missing delayed Z message on X-update block.")
    }
    residual_x <- as.numeric(x[idx_x, , drop = FALSE] %*% beta_x) +
      v_z[idx_x] - y[idx_x]
    gradients_x_raw <- x[idx_x, , drop = FALSE] * residual_x
    gradient_x_norms <- sqrt(rowSums(gradients_x_raw^2))
    gradients_x <- clip_l2_rows(gradients_x_raw, gradient_clip_x)
    coefficient_noise_x <- if (private_1) {
      rnorm(d_x, sd = gradient_x_noise_sd)
    } else {
      numeric(d_x)
    }
    beta_x_unprojected <- beta_x - eta * colMeans(gradients_x) +
      coefficient_noise_x
    beta_x_projected <- sqrt(sum(beta_x_unprojected^2)) > beta_radius_x
    beta_x <- project_l2(beta_x_unprojected, beta_radius_x)

    # Server 1 prepares v_XY for J_{2t+4}, if that future block exists.
    xy_target_id <- 2L * t + 4L
    xy_message_clip_fraction <- NA_real_
    if (xy_target_id <= n_blocks) {
      idx_xy <- blocks[[xy_target_id]]
      xy_raw <- as.numeric(x[idx_xy, , drop = FALSE] %*% beta_x) - y[idx_xy]
      xy_message_clip_fraction <- mean(abs(xy_raw) > message_clip_xy)
      v_xy[idx_xy] <- clip_scalar(xy_raw, message_clip_xy) +
        if (private_1) rnorm(block_size, sd = xy_message_noise_sd) else 0
    }

    # Server 2 update on J_{2t+2}, consuming the previously prepared v_XY.
    idx_z <- blocks[[2L * t + 2L]]
    if (any(!is.finite(v_xy[idx_z]))) {
      stop("Missing delayed XY message on Z-update block.")
    }
    residual_z <- as.numeric(z[idx_z, , drop = FALSE] %*% beta_z) +
      v_xy[idx_z]
    gradients_z_raw <- z[idx_z, , drop = FALSE] * residual_z
    gradient_z_norms <- sqrt(rowSums(gradients_z_raw^2))
    gradients_z <- clip_l2_rows(gradients_z_raw, gradient_clip_z)
    coefficient_noise_z <- if (private_2) {
      rnorm(d_z, sd = gradient_z_noise_sd)
    } else {
      numeric(d_z)
    }
    beta_z_unprojected <- beta_z - eta * colMeans(gradients_z) +
      coefficient_noise_z
    beta_z_projected <- sqrt(sum(beta_z_unprojected^2)) > beta_radius_z
    beta_z <- project_l2(beta_z_unprojected, beta_radius_z)

    # Server 2 prepares v_Z for J_{2t+3}, if that future block exists.
    z_target_id <- 2L * t + 3L
    z_message_clip_fraction <- NA_real_
    if (z_target_id <= n_blocks) {
      idx_message_z <- blocks[[z_target_id]]
      z_raw <- as.numeric(
        z[idx_message_z, , drop = FALSE] %*% beta_z
      )
      z_message_clip_fraction <- mean(abs(z_raw) > message_clip_z)
      v_z[idx_message_z] <- clip_scalar(z_raw, message_clip_z) +
        if (private_2) rnorm(block_size, sd = z_message_noise_sd) else 0
    }

    beta_x_path[round_id, ] <- beta_x
    beta_z_path[round_id, ] <- beta_z
    diagnostics[[round_id]] <- data.frame(
      round = round_id,
      x_block_id = 2L * t + 1L,
      z_block_id = 2L * t + 2L,
      x_used_initialized_zero_message = round_id == 1L,
      z_used_initialized_zero_message = round_id == 1L,
      x_block_size = block_size,
      z_block_size = block_size,
      gradient_x_clip_fraction = mean(
        gradient_x_norms > gradient_clip_x
      ),
      gradient_z_clip_fraction = mean(
        gradient_z_norms > gradient_clip_z
      ),
      xy_message_target_block = if (
        xy_target_id <= n_blocks
      ) xy_target_id else NA_integer_,
      z_message_target_block = if (
        z_target_id <= n_blocks
      ) z_target_id else NA_integer_,
      xy_message_clip_fraction = xy_message_clip_fraction,
      z_message_clip_fraction = z_message_clip_fraction,
      gradient_x_noise_sd = gradient_x_noise_sd,
      gradient_z_noise_sd = gradient_z_noise_sd,
      xy_message_noise_sd = if (
        xy_target_id <= n_blocks
      ) xy_message_noise_sd else NA_real_,
      z_message_noise_sd = if (
        z_target_id <= n_blocks
      ) z_message_noise_sd else NA_real_,
      gradient_x_sensitivity = calibration$gradient_x_sensitivity,
      gradient_z_sensitivity = calibration$gradient_z_sensitivity,
      xy_message_sensitivity = calibration$xy_message_sensitivity,
      z_message_sensitivity = calibration$z_message_sensitivity,
      gaussian_multiplier_1 = calibration$multiplier_1,
      gaussian_multiplier_2 = calibration$multiplier_2,
      clipping_geometry = calibration$clipping_geometry,
      adjacency = calibration$adjacency,
      privacy_accountant = calibration$privacy_accountant,
      beta_x_projection = beta_x_projected,
      beta_z_projection = beta_z_projected
    )
  }

  list(
    beta_x = beta_x,
    beta_z = beta_z,
    beta_x_path = beta_x_path,
    beta_z_path = beta_z_path,
    diagnostics = do.call(rbind, diagnostics),
    private = private_1 || private_2,
    private_1 = private_1,
    private_2 = private_2,
    data_mode = "paper_split",
    rounds = rounds,
    eta = eta,
    epsilon_1 = epsilon_1,
    delta_1 = delta_1,
    epsilon_2 = epsilon_2,
    delta_2 = delta_2,
    privacy_accountant = calibration$privacy_accountant,
    clipping_geometry = calibration$clipping_geometry,
    adjacency = calibration$adjacency,
    gaussian_multiplier_1 = calibration$multiplier_1,
    gaussian_multiplier_2 = calibration$multiplier_2,
    releases_per_participant_1 = if (private_1) 1L else 0L,
    releases_per_participant_2 = if (private_2) 1L else 0L,
    block_size = block_size,
    used_n = used_n,
    unused_indices = unused_indices,
    blocks = blocks
  )
}
