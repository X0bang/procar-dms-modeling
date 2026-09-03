source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Analysis with Binary.R")
# ============================================================
# DMS149 plasmid-library representation QC
# ============================================================

library(tidyverse)
#install.packages("ggbeeswarm")
library(ggbeeswarm)

# ----------------------------
# Settings
# ----------------------------

n_transduced_cells <- 450000
min_cells_required <- 40

# Expected-count threshold:
# frequency giving 10 cells on average
freq_min_expected_10 <- min_cells_required / n_transduced_cells

# More conservative threshold:
# frequency required for >=95% probability of at least 10 cells
lambda_min_p95_10 <- uniroot(
  function(lambda) {
    ppois(min_cells_required - 1, lambda, lower.tail = FALSE) - 0.95
  },
  interval = c(min_cells_required, 100)
)$root

freq_min_p95_10 <- lambda_min_p95_10 / n_transduced_cells

freq_min_expected_10
freq_min_p95_10

# ----------------------------
# DMS149 library counts
# ----------------------------

dms149_long <- long_all %>%
  filter(sample_type == "DMS149") %>%
  filter(ID != "_wt") %>%
  group_by(ID, Barcode, seq_rep) %>%
  summarise(count = sum(count), .groups = "drop")

# ----------------------------
# Barcode-level frequencies
# ----------------------------

barcode_library_summary <- dms149_long %>%
  group_by(seq_rep) %>%
  mutate(
    total_counts_rep = sum(count),
    barcode_freq_rep = count / total_counts_rep
  ) %>%
  ungroup() %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_count = mean(count),
    total_count = sum(count),
    mean_freq = mean(barcode_freq_rep),
    min_freq = min(barcode_freq_rep),
    max_freq = max(barcode_freq_rep),
    n_reps_detected = sum(count > 0),
    expected_cells = mean_freq * n_transduced_cells,
    keep_expected_10 = expected_cells >= min_cells_required,
    keep_p95_10 = mean_freq >= freq_min_p95_10,
    .groups = "drop"
  ) %>%
  arrange(mean_freq)

write_csv(barcode_library_summary, "DMS149_barcode_library_representation.csv")

# ----------------------------
# Variant-level frequencies
# Sums all barcodes belonging to the same variant ID
# ----------------------------

variant_library_summary <- dms149_long %>%
  group_by(ID, seq_rep) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  group_by(seq_rep) %>%
  mutate(
    total_counts_rep = sum(count),
    variant_freq_rep = count / total_counts_rep
  ) %>%
  ungroup() %>%
  group_by(ID) %>%
  summarise(
    mean_count = mean(count),
    total_count = sum(count),
    mean_freq = mean(variant_freq_rep),
    min_freq = min(variant_freq_rep),
    max_freq = max(variant_freq_rep),
    n_reps_detected = sum(count > 0),
    expected_cells = mean_freq * n_transduced_cells,
    keep_expected_10 = expected_cells >= min_cells_required,
    keep_p95_10 = mean_freq >= freq_min_p95_10,
    .groups = "drop"
  ) %>%
  arrange(mean_freq)

write_csv(variant_library_summary, "DMS149_variant_library_representation.csv")

# ----------------------------
# Summary
# ----------------------------

library_representation_summary <- tibble(
  level = c("Barcode", "Variant"),
  n_total = c(nrow(barcode_library_summary), nrow(variant_library_summary)),
  n_keep_expected_10 = c(
    sum(barcode_library_summary$keep_expected_10),
    sum(variant_library_summary$keep_expected_10)
  ),
  n_keep_p95_10 = c(
    sum(barcode_library_summary$keep_p95_10),
    sum(variant_library_summary$keep_p95_10)
  ),
  threshold_expected_10 = freq_min_expected_10,
  threshold_p95_10 = freq_min_p95_10
)

library_representation_summary

write_csv(
  library_representation_summary,
  "DMS149_library_representation_summary.csv"
)

# ----------------------------
# Plot: variant frequency distribution
# Each point is one variant
# y-axis is log10 frequency
# ----------------------------

variant_plot_df <- variant_library_summary %>%
  mutate(
    representation_class = case_when(
      keep_p95_10 ~ ">=95% chance of >=10 cells",
      keep_expected_10 ~ ">=10 cells expected only",
      TRUE ~ "Below 10 cells expected"
    ),
    representation_class = factor(
      representation_class,
      levels = c(
        "Below 10 cells expected",
        ">=10 cells expected only",
        ">=95% chance of >=10 cells"
      )
    )
  )

# ----------------------------
# Frequency version: points form the violin
# ----------------------------

p_dms149_variant_freq <- ggplot(
  variant_plot_df,
  aes(x = "DMS149 plasmid library", y = mean_freq)
) +
  ggbeeswarm::geom_quasirandom(
    aes(colour = representation_class),
    width = 0.35,
    alpha = 0.65,
    size = 1.1
  ) +
  geom_hline(yintercept = freq_min_expected_10, linetype = "dashed") +
  geom_hline(yintercept = freq_min_p95_10, linetype = "dotted") +
  scale_y_log10(labels = scales::scientific) +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    y = "Mean variant frequency in DMS149 library",
    colour = "Representation",
    title = "DMS149 plasmid-library variant frequencies",
    subtitle = paste0(
      "Dashed = 10 cells expected; dotted = 95% probability of >=10 cells after ",
      scales::comma(n_transduced_cells),
      " transduced cells"
    )
  )

p_dms149_variant_freq


ggsave(
  "DMS149_variant_frequency_spot_violin.pdf",
  p_dms149_variant_freq,
  width = 6,
  height = 5
)

# ----------------------------
# Counts version: points form the violin
# ----------------------------

count_min_expected_10 <- freq_min_expected_10 * mean(
  dms149_long %>%
    group_by(seq_rep) %>%
    summarise(total_counts_rep = sum(count), .groups = "drop") %>%
    pull(total_counts_rep)
)

count_min_p95_10 <- freq_min_p95_10 * mean(
  dms149_long %>%
    group_by(seq_rep) %>%
    summarise(total_counts_rep = sum(count), .groups = "drop") %>%
    pull(total_counts_rep)
)

p_dms149_variant_counts <- variant_library_summary %>%
  mutate(
    representation_class = case_when(
      keep_p95_10 ~ ">=95% chance of >=10 cells",
      keep_expected_10 ~ ">=10 cells expected only",
      TRUE ~ "Below 10 cells expected"
    ),
    representation_class = factor(
      representation_class,
      levels = c(
        "Below 10 cells expected",
        ">=10 cells expected only",
        ">=95% chance of >=10 cells"
      )
    )
  ) %>%
  ggplot(aes(x = "DMS149 plasmid library", y = mean_count)) +
  ggbeeswarm::geom_quasirandom(
    aes(colour = representation_class),
    width = 0.35,
    alpha = 0.65,
    size = 1.1
  ) +
  geom_hline(yintercept = count_min_expected_10, linetype = "dashed") +
  geom_hline(yintercept = count_min_p95_10, linetype = "dotted") +
  scale_y_log10(labels = scales::comma) +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    y = "Mean DMS149 read count per variant",
    colour = "Representation",
    title = "DMS149 plasmid-library variant counts",
    subtitle = paste0(
      "Dashed/dotted thresholds converted from frequency using mean DMS149 sequencing depth"
    )
  )

p_dms149_variant_counts

ggsave(
  "DMS149_variant_count_spot_violin.pdf",
  p_dms149_variant_counts,
  width = 6,
  height = 5
)


# ----------------------------
# Optional: histogram on log10 scale
# Useful for checking approximate log-normality
# ----------------------------

p_dms149_variant_lognormal_check <- variant_library_summary %>%
  filter(mean_freq > 0) %>%
  ggplot(aes(x = log10(mean_freq))) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 60,
    fill = "grey80",
    colour = "grey40"
  ) +
  geom_density(linewidth = 0.8) +
  geom_vline(
    xintercept = log10(freq_min_expected_10),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = log10(freq_min_p95_10),
    linetype = "dotted"
  ) +
  theme_bw() +
  labs(
    x = "log10(mean variant frequency)",
    y = "Density",
    title = "DMS149 variant frequencies on log scale",
    subtitle = "A roughly normal shape here is consistent with log-normal library representation"
  )

p_dms149_variant_lognormal_check

ggsave(
  "DMS149_variant_frequency_lognormal_check.pdf",
  p_dms149_variant_lognormal_check,
  width = 6,
  height = 5
)

# ----------------------------
# Filter table for downstream use
# ----------------------------

well_represented_variants <- variant_library_summary %>%
  filter(keep_p95_10, n_reps_detected == 3)

low_representation_variants <- variant_library_summary %>%
  filter(!keep_p95_10 | n_reps_detected < 3)

write_csv(well_represented_variants, "DMS149_well_represented_variants_p95_10cells.csv")
write_csv(low_representation_variants, "DMS149_low_representation_variants.csv")



variant_score_df <- variant_library_summary %>%
  select(ID, expected_cells, keep_p95_10, n_reps_detected) %>%
  left_join(
    score_table_norm %>%
      select(ID, score_norm, variant_class),
    by = "ID"
  ) %>%
  left_join(
    binary_score_table_norm %>%
      select(ID, binary_score_norm),
    by = "ID"
  ) %>%
  mutate(
    representation_class = case_when(
      keep_p95_10 & n_reps_detected == 3 ~ "Well represented",
      keep_p95_10 ~ "Freq OK, replicate dropout",
      TRUE ~ "Low frequency"
    )
  )


plot_df_long <- variant_score_df %>%
  select(ID, expected_cells, score_norm, binary_score_norm, variant_class) %>%
  pivot_longer(
    cols = c(score_norm, binary_score_norm),
    names_to = "score_type",
    values_to = "score"
  ) %>%
  mutate(
    score_type = recode(
      score_type,
      score_norm = "3-bin score",
      binary_score_norm = "Binary score"
    )
  )
p_scores_facet <- ggplot(
  plot_df_long,
  aes(x = expected_cells + 0.5, y = score)
) +
  geom_point(
    colour = "grey70",
    alpha = 0.4,
    size = 0.8
  ) +
  geom_point(
    data = filter(plot_df_long, variant_class == "Early STOP"),
    colour = "blue",
    alpha = 0.8,
    size = 1.2
  ) +
  geom_point(
    data = filter(plot_df_long, variant_class == "SY"),
    colour = "red",
    alpha = 0.8,
    size = 1.2
  ) +
  facet_wrap(~ score_type, ncol = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  scale_x_log10(
    breaks = c(1, 3, 10, 30, 100, 300),
    labels = scales::comma
  ) +
  theme_bw() +
  labs(
    x = "Expected number of transduced cells (log10)",
    y = "Score",
    title = "Scores vs expected representation",
    subtitle = "Red = _sy; Blue = early STOP"
  )

p_scores_facet


variant_error_df <- variant_library_summary %>%
  select(ID, expected_cells, keep_p95_10, n_reps_detected) %>%
  left_join(
    score_table_norm %>%
      select(ID, sd_score, variant_class),
    by = "ID"
  ) %>%
  left_join(
    binary_score_table_norm %>%
      select(ID, sd_binary_score),
    by = "ID"
  ) %>%
  mutate(
    representation_class = case_when(
      keep_p95_10 & n_reps_detected == 3 ~ "Well represented",
      keep_p95_10 ~ "Freq OK, replicate dropout",
      TRUE ~ "Low frequency"
    )
  )

plot_error_long <- variant_error_df %>%
  select(ID, expected_cells, sd_score, sd_binary_score, variant_class) %>%
  pivot_longer(
    cols = c(sd_score, sd_binary_score),
    names_to = "score_type",
    values_to = "score_error"
  ) %>%
  mutate(
    score_type = recode(
      score_type,
      sd_score = "3-bin score",
      sd_binary_score = "Binary score"
    )
  )

p_error_vs_cells <- ggplot(
  plot_error_long,
  aes(x = expected_cells + 0.5, y = score_error)
) +
  geom_point(
    colour = "grey70",
    alpha = 0.4,
    size = 0.8
  ) +
  geom_point(
    data = filter(plot_error_long, variant_class == "Early STOP"),
    colour = "blue",
    alpha = 0.8,
    size = 1.2
  ) +
  geom_point(
    data = filter(plot_error_long, variant_class == "SY"),
    colour = "red",
    alpha = 0.8,
    size = 1.2
  ) +
  facet_wrap(~ score_type, ncol = 1, scales = "free_y") +
  scale_x_log10(
    breaks = c(1, 3, 10, 30, 100, 300),
    labels = scales::comma
  ) +
  theme_bw() +
  labs(
    x = "Expected number of transduced cells (log10)",
    y = "Score SD across biological replicates",
    title = "Score uncertainty vs library representation",
    subtitle = "Red = _sy; Blue = early STOP"
  )

p_error_vs_cells

