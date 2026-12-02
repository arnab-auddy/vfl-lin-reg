#!/usr/bin/env Rscript

# Regenerate the relative coefficient-error profile without rerunning tuning.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1]])
} else {
  "scripts/10_plot_coefficient_error_profiles.R"
}
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
root_dir <- dirname(script_dir)
trailing_args <- commandArgs(trailingOnly = TRUE)
artifact_arg <- grep("^--artifact-dir=", trailing_args, value = TRUE)
artifact_dir <- if (length(artifact_arg)) {
  sub("^--artifact-dir=", "", artifact_arg[[1]])
} else {
  ""
}
if (nzchar(artifact_dir)) {
  artifact_dir <- normalizePath(artifact_dir, mustWork = FALSE)
  result_dir <- file.path(artifact_dir, "results")
  figure_dir <- file.path(artifact_dir, "figures")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
} else {
  result_dir <- file.path(root_dir, "results", "dp_mvp")
  figure_dir <- file.path(root_dir, "figures")
}

profiles <- read.csv(file.path(
  result_dir, "coefficient_error_profiles.csv"
))
epsilon_grid <- c(0.5, 1, 2, 4, 8)
path_order <- c(
  "Both private: epsilon_YX = epsilon_Z",
  "YX nonprivate: epsilon_YX = infinity",
  "Z nonprivate: epsilon_Z = infinity"
)
path_labels <- c("Both private", "YX nonprivate", "Z nonprivate")
path_colors <- c("#1B4F72", "#D35400", "#2E8B57")
path_pch <- c(16, 17, 15)

stopifnot(
  nrow(profiles) == length(epsilon_grid) * length(path_order),
  all(is.finite(profiles$mean_relative_sq_error)),
  all(profiles$q10_relative_sq_error <= profiles$mean_relative_sq_error),
  all(profiles$mean_relative_sq_error <= profiles$q90_relative_sq_error)
)

plot_file <- file.path(
  figure_dir, "dp_mvp_relative_beta_error_profiles.png"
)
png(plot_file, width = 1500, height = 1050, res = 180, type = "cairo")
par(mar = c(5.2, 5.4, 1.0, 1.0), family = "sans")
y_limits <- range(
  profiles$q10_relative_sq_error,
  profiles$q90_relative_sq_error,
  finite = TRUE
)
plot(
  seq_along(epsilon_grid), rep(NA_real_, length(epsilon_grid)),
  ylim = y_limits, axes = FALSE, xlab = "", ylab = "", type = "n"
)
abline(h = pretty(y_limits), col = "grey90", lwd = 1)
for (path_id in seq_along(path_order)) {
  group <- profiles[
    profiles$path == path_order[path_id],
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
mtext("Relative squared coefficient error", side = 2, line = 3.8)
legend(
  "topright",
  legend = path_labels,
  col = path_colors, pch = path_pch, lwd = 2.6,
  bty = "n", cex = 0.9
)
dev.off()

cat("Wrote", plot_file, "\n")
