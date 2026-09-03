# ============================================================
# 14. Single-position substitution heatmap:
# W1, L2, T3, L23, L24, W25
# ============================================================
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Analysis with Binary.R")
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Post_QC.R")

# ----------------------------
# Define target positions
# ----------------------------

target_positions <- tribble(
  ~position_label, ~ref_aa, ~pos,
  "W1",  "Trp", 1,
  "L2",  "Leu", 2,
  "T3",  "Thr", 3,
  "L23", "Leu", 23,
  "L24", "Leu", 24,
  "W25", "Trp", 25
)

# ----------------------------
# Parse substitutions at each target position
# ----------------------------

parse_position_subs <- function(scores_df, target_df, aa_alt) {
  purrr::map_dfr(seq_len(nrow(target_df)), function(i) {
    
    ref <- target_df$ref_aa[i]
    pos <- target_df$pos[i]
    label <- target_df$position_label[i]
    
    pattern <- paste0(
      "p\\.",
      ref,
      pos,
      "(",
      aa_alt,
      ")(?=\\s|,|$|\\|)"
    )
    
    scores_df %>%
      mutate(
        position_label = label,
        ref_aa = ref,
        position = pos,
        subst_aa = str_match(ID, pattern)[, 2]
      ) %>%
      filter(!is.na(subst_aa))
  })
}

well_represented_ids <- well_represented_variants %>%
  pull(ID) %>%
  unique()

position_scores <- parse_position_subs(
  scores_df = barcode_scores_norm %>%
    filter(ID %in% well_represented_ids),
  target_df = target_positions,
  aa_alt = aa_alt
) %>%
  mutate(
    position_label = factor(position_label, levels = target_positions$position_label),
    subst_aa = factor(subst_aa, levels = aa_order)
  )

# ----------------------------
# Collapse internal barcode/codon replicates within each biological replicate
# ----------------------------

position_by_biorep <- position_scores %>%
  group_by(position_label, position, ref_aa, subst_aa, bio_rep) %>%
  summarise(
    score_norm = mean(score_norm, na.rm = TRUE),
    n_barcodes_this_biorep = n_distinct(Barcode),
    internal_barcode_sd = sd(score_norm, na.rm = TRUE),
    .groups = "drop"
  )

# ----------------------------
# Summarise across biological replicates
# ----------------------------

position_summary <- position_by_biorep %>%
  group_by(position_label, position, ref_aa, subst_aa) %>%
  summarise(
    mean_score_norm = mean(score_norm, na.rm = TRUE),
    sd_biorep = sd(score_norm, na.rm = TRUE),
    sem_biorep = sd_biorep / sqrt(sum(!is.na(score_norm))),
    n_bioreps = sum(!is.na(score_norm)),
    mean_internal_barcode_sd = mean(internal_barcode_sd, na.rm = TRUE),
    mean_n_barcodes_per_biorep = mean(n_barcodes_this_biorep, na.rm = TRUE),
    .groups = "drop"
  )

# ----------------------------
# Add total barcode/codon replication
# ----------------------------

position_replication <- position_scores %>%
  group_by(position_label, position, ref_aa, subst_aa) %>%
  summarise(
    n_barcodes_total = n_distinct(Barcode),
    .groups = "drop"
  )

position_summary <- position_summary %>%
  left_join(
    position_replication,
    by = c("position_label", "position", "ref_aa", "subst_aa")
  )

# ----------------------------
# Complete full position x amino acid grid
# ----------------------------

position_summary_full <- position_summary %>%
  complete(
    position_label = factor(target_positions$position_label, levels = target_positions$position_label),
    subst_aa = factor(aa_order, levels = aa_order)
  )

# ----------------------------
# Save tables
# ----------------------------

write_csv(position_by_biorep, "surface_position_substitution_scores_by_biorep.csv")
write_csv(position_summary, "surface_position_substitution_scores_summary.csv")

# ----------------------------
# Heatmap: mean normalised score
# ----------------------------

p_position_heatmap <- ggplot(
  position_summary_full,
  aes(x = subst_aa, y = position_label, fill = mean_score_norm)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_x_discrete(
    limits = rev(aa_order),
    position = "top"
  ) +
  scale_y_discrete(
    limits = rev(levels(position_summary_full$position_label))
  ) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.75, 1.25),
    oob = scales::squish,
    na.value = "grey70"
  ) +
  labs(
    x = "Substituting amino acid",
    y = "Position",
    fill = "Normalised\nscore",
    title = "Surface-expression scores for single-position substitutions",
    subtitle = "Surface sort only; BioReps 1–3; _sy mean = 1; early STOP mean = 0"
  )

p_position_heatmap

# ----------------------------
# Heatmap: biological replicate SEM
# ----------------------------

p_position_error <- ggplot(
  position_summary_full,
  aes(x = subst_aa, y = position_label, fill = sem_biorep)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_x_discrete(
    limits = rev(aa_order),
    position = "top"
  ) +
  scale_y_discrete(
    limits = rev(levels(position_summary_full$position_label))
  ) +
  scale_fill_viridis_c(
    option = "magma",
    na.value = "grey70",
    name = "SEM"
  ) +
  labs(
    x = "Substituting amino acid",
    y = "Position",
    title = "Biological replicate uncertainty for single-position substitutions",
    subtitle = "Surface sort only; BioReps 1–3"
  )

p_position_error

# ----------------------------
# Internal replication check
# ----------------------------

position_replication_check <- position_summary %>%
  arrange(position, desc(n_barcodes_total)) %>%
  select(
    position_label, ref_aa, position, subst_aa,
    mean_score_norm,
    sd_biorep,
    sem_biorep,
    n_bioreps,
    n_barcodes_total,
    mean_n_barcodes_per_biorep,
    mean_internal_barcode_sd
  )

position_replication_check

write_csv(
  position_replication_check,
  "surface_position_substitution_internal_replication_check.csv"
)

position_summary_spaced <- position_summary_full %>%
  mutate(position_label = as.character(position_label)) %>%
  bind_rows(
    tibble(
      position_label = " ",   # spacer row
      subst_aa = factor(aa_order, levels = aa_order),
      mean_score_norm = NA,
      sem_biorep = NA
    )
  ) %>%
  mutate(
    position_label = factor(
      position_label,
      levels = c("W1", "L2", "T3", " ", "L23", "L24", "W25")
    )
  )

p_position_heatmap <- ggplot(
  position_summary_spaced,
  aes(x = subst_aa, y = position_label, fill = mean_score_norm)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_x_discrete(
    limits = rev(aa_order),
    position = "top"
  ) +
  scale_y_discrete(
    limits = rev(levels(position_summary_spaced$position_label))
  ) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.75, 1.25),
    oob = scales::squish,
    na.value = "grey70"
  ) +
  labs(
    x = "Substituting amino acid",
    y = "Position",
    fill = "Normalised\nscore",
    title = "Surface-expression scores for single-position substitutions",
    subtitle = "Surface sort only; BioReps 1–3; _sy mean = 1; early STOP mean = 0"
  )

p_position_heatmap
