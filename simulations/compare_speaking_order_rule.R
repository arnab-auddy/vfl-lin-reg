# Compare the empirical-best method against the theoretical speaking-order rule.
# Input: all_replications.rds from heatmap_asym_3x1_updated.R.
# The *_error columns contain UNscaled squared estimation errors.
# We divide by 2 exactly once before computing mean scaled MSE and its SE.
# No simulations or algorithm tuning are changed here.

library(dplyr)
library(tidyr)
library(ggplot2)

input_file <- results_file
out_dir <- "speaking_order_comparison"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

results_all <- readRDS(input_file)
required_columns <- c("n", "dX", "dZ", "eps1", "eps2", "rep",
                      "int_error", "asym1_error", "asym2_error")
stopifnot(all(required_columns %in% names(results_all)))

# The source simulation uses delta1 = delta2 = 1e-5.
# The general expression is retained to allow unequal delta values later.
delta1 <- 1e-5
delta2 <- 1e-5
thresholds <- c(0.05, 0.10, 0.20)  # fractional tolerances for MSE agreement
common_min <- 0
common_max <- 2
text_cutoff <- 1
method_levels <- c("int-alt", "asym1", "asym2")

settings <- data.frame(
  dX = c(30, 58, 2),
  dZ = c(30, 2, 58),
  setting = c("(30, 30)", "(58, 2)", "(2, 58)")
)
settings$setting <- factor(settings$setting, levels = settings$setting)
keys <- c("n", "dX", "dZ", "eps1", "eps2")

# 1. Mean scaled MSE and Monte Carlo SE for each method at each configuration.
summary_df <- results_all %>%
  pivot_longer(c(int_error, asym1_error, asym2_error),
               names_to = "method", values_to = "squared_error") %>%
  mutate(
    method = recode(method,
      int_error = "int-alt", asym1_error = "asym1", asym2_error = "asym2"
    ),
    method = factor(method, levels = method_levels),
    scaled_error = squared_error / 2
  ) %>%
  group_by(across(all_of(c(keys, "method")))) %>%
  summarise(
    n_rep = n(),
    n_valid = sum(!is.na(scaled_error)),
    scaled_MSE = mean(scaled_error, na.rm = TRUE),
    SE = sd(scaled_error, na.rm = TRUE) / sqrt(n_valid),
    .groups = "drop"
  )

if (any(summary_df$n_valid != 50) || any(!is.finite(summary_df$scaled_MSE)) ||
    any(!is.finite(summary_df$SE))) {
  stop("Expected 50 nonmissing replication errors per method and configuration.")
}

# 2. Theory-selected method (boundary equalities select int-alt).
choices <- summary_df %>%
  distinct(across(all_of(keys))) %>%
  mutate(
    eps1_tilde = eps1 / sqrt(log(2 / delta1)),
    eps2_tilde = eps2 / sqrt(log(2 / delta2)),
    eps_ratio_sq = (eps1_tilde / eps2_tilde)^2,
    rule_method = case_when(
      eps_ratio_sq < 1 / dZ ~ "asym2",  # Server 2 first
      eps_ratio_sq >= (1) * dX     ~ "asym1",  # Server 1 first
      TRUE                  ~ "int-alt" # Alternating
    )
  )

# 3. Empirical best (minimize over method AFTER averaging all 50 reps).
best <- summary_df %>%
  group_by(across(all_of(keys))) %>%
  arrange(scaled_MSE, method, .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  transmute(across(all_of(keys)),
            best_method = as.character(method),
            best_scaled_MSE = scaled_MSE, best_SE = SE)

# 4. Scaled MSE and SE at the theory-selected method.
rule <- summary_df %>%
  inner_join(choices, by = keys) %>%
  filter(as.character(method) == rule_method) %>%
  transmute(across(all_of(keys)),
            rule_method, eps_ratio_sq,
            rule_scaled_MSE = scaled_MSE, rule_SE = SE)

# Preserve every method's mean and SE in the full table for other metrics.
wide_methods <- summary_df %>%
  mutate(method_key = if_else(as.character(method) == "int-alt",
                              "int_alt", as.character(method))) %>%
  select(all_of(keys), method_key, scaled_MSE, SE) %>%
  pivot_wider(names_from = method_key,
              values_from = c(scaled_MSE, SE),
              names_glue = "{method_key}_{.value}")

full_diff <- wide_methods %>%
  inner_join(rule, by = keys) %>%
  inner_join(best, by = keys) %>%
  mutate(
    difference_scaled_MSE = rule_scaled_MSE - best_scaled_MSE,
    deterioration_pct = case_when(
      best_scaled_MSE > 0 ~ 100 * difference_scaled_MSE / best_scaled_MSE,
      rule_scaled_MSE == 0 ~ 0,
      TRUE ~ Inf
    ),
    exact_method_match = rule_method == best_method,
    match_5pct = deterioration_pct <= 100 * thresholds[1],
    match_10pct = deterioration_pct <= 100 * thresholds[2],
    match_20pct = deterioration_pct <= 100 * thresholds[3]
  ) %>%
  left_join(settings, by = c("dX", "dZ")) %>%
  arrange(setting, eps1, eps2)

stopifnot(nrow(full_diff) == 75L, !anyNA(full_diff$setting),
          all(full_diff$difference_scaled_MSE >= -1e-10))

# Friendly column order, with every method available for further analysis.
full_diff <- full_diff %>%
  select(n, dX, dZ, eps1, eps2, setting,
         int_alt_scaled_MSE, int_alt_SE,
         asym1_scaled_MSE, asym1_SE,
         asym2_scaled_MSE, asym2_SE,
         best_method, best_scaled_MSE, best_SE,
         rule_method, rule_scaled_MSE, rule_SE,
         eps_ratio_sq, difference_scaled_MSE, deterioration_pct,
         exact_method_match, match_5pct, match_10pct, match_20pct)

# 5. Summary requested: deterioration, agreement counts and agreement rates.
summary_table <- full_diff %>%
  group_by(setting, n, dX, dZ) %>%
  summarise(
    configs = n(),
    mean_deterioration_pct = mean(deterioration_pct),
    median_deterioration_pct = median(deterioration_pct),
    max_deterioration_pct = max(deterioration_pct),
    exact_method_matches = sum(exact_method_match),
    matches_5pct = sum(match_5pct),
    matches_10pct = sum(match_10pct),
    matches_20pct = sum(match_20pct),
    match_rate_5pct = 100 * mean(match_5pct),
    match_rate_10pct = 100 * mean(match_10pct),
    match_rate_20pct = 100 * mean(match_20pct),
    .groups = "drop"
  )

write.csv(full_diff, file.path(out_dir, "rule_vs_best_full_difference_table.csv"),
          row.names = FALSE)
write.csv(summary_table, file.path(out_dir, "rule_vs_best_summary.csv"),
          row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "all_method_mean_SE_scaled_MSE.csv"),
          row.names = FALSE)

# 6. Rule-based heatmap: same Viridis fill and high-contrast winning-method
#    borders as in the earlier minimum-MSE heatmap. Three horizontal panels,
#    math dimension headings without gray boxes. Tile text is mean (SE).
plot_df <- full_diff %>%
  mutate(
    rule_method = factor(rule_method, levels = method_levels),
    label = sprintf("%.3f\n(%.3f)", rule_scaled_MSE, rule_SE)
  )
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

p_rule <- ggplot(
  plot_df,
  aes(x = factor(eps1, levels = eps_levels),
      y = factor(eps2, levels = eps_levels), fill = rule_scaled_MSE)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(
    data = function(d) dplyr::filter(d, rule_scaled_MSE < text_cutoff),
    aes(label = label), color = "white", fontface = "bold",
    size = 3.3, lineheight = 0.9
  ) +
  geom_text(
    data = function(d) dplyr::filter(d, rule_scaled_MSE >= text_cutoff),
    aes(label = label), color = "black", fontface = "plain",
    size = 3.3, lineheight = 0.9
  ) +
  # Dark outer stroke ensures border visibility on dark and light Viridis tiles.
  geom_tile(aes(linetype = rule_method), fill = NA,
            width = 0.94, height = 0.94,
            color = "#161616", linewidth = 2.6, show.legend = FALSE) +
  geom_tile(aes(color = rule_method, linetype = rule_method), fill = NA,
            width = 0.94, height = 0.94, linewidth = 1.65) +
  facet_wrap(
    ~ setting, nrow = 1,
    labeller = as_labeller(math_dimension_labels, default = label_parsed)
  ) +
  scale_fill_viridis_c(
    limits = c(common_min, common_max), oob = scales::squish,
    name = "scaled\nMSE"
  ) +
  scale_color_manual(
    name = "Rule-selected\nmethod", values = method_colors,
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
       title = "Scaled MSE with the rule selected method", caption = NULL) +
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

print(p_rule)
print(summary_table)
ggsave(file.path(out_dir, "heatmap_rule_selected_scaled_MSE.pdf"),
       p_rule, width = 15, height = 5.4)
ggsave(file.path(out_dir, "heatmap_rule_selected_scaled_MSE.png"),
       p_rule, width = 15, height = 5.4, dpi = 250)

# The full_diff object can also be used to try different tolerances:
# mean(full_diff$deterioration_pct <= 15) * 100
# full_diff %>% filter(deterioration_pct > 50) %>% arrange(desc(deterioration_pct))
