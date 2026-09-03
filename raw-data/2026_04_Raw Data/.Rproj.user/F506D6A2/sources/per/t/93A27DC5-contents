source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/01__surface_qc_and_scoring.R")
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/02_DMS_Plotting.R")

# ============================================================
# Minimal setup for Chunk 2
# ============================================================

library(tidyverse)

# --- load objects ---
surface_analysis <- readRDS("surface_analysis_qc_scoring_objects.rds")

score_table_norm_filtered <- surface_analysis$scores$score_table_norm_filtered
barcode_scores_norm_filtered <- surface_analysis$scores$barcode_scores_norm_filtered

settings <- surface_analysis$settings

aa_order <- settings$aa_order
residue_levels <- settings$residue_levels
base_seq <- settings$base_seq

# --- AA mappings (REQUIRED for core collapsing) ---
aa3_to_aa1 <- c(
  Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
  Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
  Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P",
  Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
  Stop = "*", Ter = "*"
)

aa3 <- paste(names(aa3_to_aa1), collapse = "|")

# ============================================================
# Substitution parsing (REQUIRED)
# ============================================================

parse_single_substitutions_long <- function(score_table_norm_filtered) {
  score_table_norm_filtered %>%
    mutate(
      protein_part = str_split_fixed(ID, "\\s*\\|", 2)[, 1],
      sub_matches = str_match_all(
        protein_part,
        paste0("(", aa3, ")([0-9]+)(", aa3, "|Ter|Stop)")
      ),
      n_subs_in_id = map_int(sub_matches, nrow)
    ) %>%
    filter(n_subs_in_id > 0) %>%
    mutate(
      sub_tbl = map(sub_matches, ~ tibble(
        ref_aa3 = .x[, 2],
        protein_pos = as.integer(.x[, 3]),
        alt_aa3 = .x[, 4]
      ))
    ) %>%
    select(
      ID, Barcode,
      mean_score, sd_score, score_norm,
      mean_high, mean_mid, mean_lowneg,
      variant_class,
      n_subs_in_id,
      sub_tbl
    ) %>%
    unnest(sub_tbl) %>%
    mutate(
      terminus = case_when(
        protein_pos <= 3 ~ "N-term",
        protein_pos >= 23 ~ "C-term",
        TRUE ~ "Core"
      ),
      core_pos = case_when(
        protein_pos == 1  ~ -3L,
        protein_pos == 2  ~ -2L,
        protein_pos == 3  ~ -1L,
        protein_pos == 23 ~ 1L,
        protein_pos == 24 ~ 2L,
        protein_pos == 25 ~ 3L,
        TRUE ~ NA_integer_
      ),
      substitution_type = if_else(
        n_subs_in_id == 1,
        "Single substitution",
        "Compound substitution"
      )
    )
}

substitution_long <- parse_single_substitutions_long(score_table_norm_filtered)


# ============================================================
# Chunk 2: Core-collapsed variant scoring
# ============================================================
# This chunk assumes Chunk 1 has already been run.
# It uses the same loaded objects:
#   - score_table_norm_filtered
#   - substitution_long
#   - barcode_scores_norm_filtered
#   - aa_order
#   - residue_levels
#   - base_aa
# ============================================================

# ============================================================
# 1. Core expansion helpers
# ============================================================

protein_pos_to_core_pos <- function(pos) {
  case_when(
    pos == 1  ~ -3L,
    pos == 2  ~ -2L,
    pos == 3  ~ -1L,
    pos == 23 ~ 1L,
    pos == 24 ~ 2L,
    pos == 25 ~ 3L,
    TRUE ~ NA_integer_
  )
}

make_core_pos_labels <- function(x) {
  paste0("c", if_else(x > 0, paste0("+", x), as.character(x)))
}

# ============================================================
# 2. Core-collapsed substitutions
# ============================================================

core_substitution_scores <- substitution_long %>%
  filter(
    !is.na(core_pos),
    variant_class != "Early STOP",
    alt_aa3 != "Stop"
  ) %>%
  transmute(
    ID,
    Barcode,
    score_norm,
    mean_score,
    mean_high,
    mean_mid,
    mean_lowneg,
    variant_class,
    core_pos,
    residue = unname(aa3_to_aa1[alt_aa3]),
    edit_type = substitution_type
  )

# ============================================================
# 3. Core-collapsed insertions
# ============================================================
# For core-collapsed representation:
#   - N-terminal insertion contributes WT W plus inserted residues
#     at positions extending N-terminally from c-3.
#   - C-terminal insertion contributes inserted residues plus WT W
#     extending C-terminally from c+3.
#
# These are barcode-level rows, so the same variant score may contribute
# to multiple core-relative positions.

expand_insertion_to_core <- function(id) {
  n_ins_match <- str_match(
    id,
    paste0("^p\\.Trp1_Leu2ins(", aa3, ")(?:(", aa3, "))?(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(n_ins_match[1, 1])) {
    ins <- c(
      unname(aa3_to_aa1[n_ins_match[1, 2]]),
      if (!is.na(n_ins_match[1, 3])) unname(aa3_to_aa1[n_ins_match[1, 3]]) else NULL
    )
    
    return(tibble(
      core_pos = seq(from = -3 - length(ins), to = -3),
      residue = c("W", ins),
      edit_type = "Insertion_N"
    ))
  }
  
  c_ins_match <- str_match(
    id,
    paste0("^p\\.Leu24_Trp25ins(", aa3, ")(?:(", aa3, "))?(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(c_ins_match[1, 1])) {
    ins <- c(
      unname(aa3_to_aa1[c_ins_match[1, 2]]),
      if (!is.na(c_ins_match[1, 3])) unname(aa3_to_aa1[c_ins_match[1, 3]]) else NULL
    )
    
    return(tibble(
      core_pos = seq(from = 3, to = 3 + length(ins)),
      residue = c(ins, "W"),
      edit_type = "Insertion_C"
    ))
  }
  
  tibble()
}

core_insertion_scores <- score_table_norm_filtered %>%
  filter(str_detect(ID, "^p\\.Trp1_Leu2ins|^p\\.Leu24_Trp25ins")) %>%
  mutate(row_id = row_number()) %>%
  group_by(row_id) %>%
  group_modify(~ {
    expand_insertion_to_core(.x$ID) %>%
      mutate(
        ID = .x$ID,
        Barcode = .x$Barcode,
        score_norm = .x$score_norm,
        mean_score = .x$mean_score,
        mean_high = .x$mean_high,
        mean_mid = .x$mean_mid,
        mean_lowneg = .x$mean_lowneg,
        variant_class = .x$variant_class
      )
  }) %>%
  ungroup() %>%
  select(
    ID, Barcode,
    score_norm, mean_score,
    mean_high, mean_mid, mean_lowneg,
    variant_class,
    core_pos, residue, edit_type
  )

# ============================================================
# 4. Core-collapsed deletions
# ============================================================
# Keep the original logic from the working script:
# explicit deletions are represented as shifted observed terminal residues.

expand_deletion_to_core <- function(id) {
  if (str_detect(id, "^p\\.Leu2del(?:\\s*\\|.*)?$|^L2_del$")) {
    return(tibble(
      core_pos = c(-2, -3, -4, -5),
      residue = c("W", "F", "P", "D"),
      edit_type = "Deletion_N"
    ))
  }
  
  if (str_detect(id, "^p\\.Leu24del(?:\\s*\\|.*)?$|^L24_del$")) {
    return(tibble(
      core_pos = c(2, 3, 4, 5),
      residue = c("W", "V", "R", "S"),
      edit_type = "Deletion_C"
    ))
  }
  
  tibble()
}

core_deletion_scores <- score_table_norm_filtered %>%
  filter(str_detect(ID, "^p\\.Leu2del|^L2_del|^p\\.Leu24del|^L24_del")) %>%
  mutate(row_id = row_number()) %>%
  group_by(row_id) %>%
  group_modify(~ {
    expand_deletion_to_core(.x$ID) %>%
      mutate(
        ID = .x$ID,
        Barcode = .x$Barcode,
        score_norm = .x$score_norm,
        mean_score = .x$mean_score,
        mean_high = .x$mean_high,
        mean_mid = .x$mean_mid,
        mean_lowneg = .x$mean_lowneg,
        variant_class = .x$variant_class
      )
  }) %>%
  ungroup() %>%
  select(
    ID, Barcode,
    score_norm, mean_score,
    mean_high, mean_mid, mean_lowneg,
    variant_class,
    core_pos, residue, edit_type
  )

# ============================================================
# 5. Combined core-collapsed scores
# ============================================================

core_collapsed_scores <- bind_rows(
  core_substitution_scores,
  core_insertion_scores,
  core_deletion_scores
) %>%
  filter(
    !is.na(core_pos),
    residue != "*",
    variant_class != "Early STOP"
  ) %>%
  mutate(
    terminus = case_when(
      core_pos < 0 ~ "N-term",
      core_pos > 0 ~ "C-term",
      TRUE ~ NA_character_
    ),
    core_variant = paste0(
      "c",
      if_else(core_pos > 0, paste0("+", core_pos), as.character(core_pos)),
      residue
    )
  )

core_collapsed_summary <- core_collapsed_scores %>%
  group_by(terminus, core_pos, residue, core_variant) %>%
  summarise(
    mean_score = mean(score_norm, na.rm = TRUE),
    median_score = median(score_norm, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    mean_high = mean(mean_high, na.rm = TRUE),
    mean_mid = mean(mean_mid, na.rm = TRUE),
    mean_lowneg = mean(mean_lowneg, na.rm = TRUE),
    n_barcodes = n_distinct(Barcode),
    n_variants = n_distinct(ID),
    n_single_substitution_variants = n_distinct(ID[edit_type == "Single substitution"]),
    n_compound_substitution_variants = n_distinct(ID[edit_type == "Compound substitution"]),
    n_insertion_variants = n_distinct(ID[str_detect(edit_type, "^Insertion")]),
    n_deletion_variants = n_distinct(ID[str_detect(edit_type, "^Deletion")]),
    .groups = "drop"
  )

core_collapsed_summary_by_edit_type <- core_collapsed_scores %>%
  group_by(edit_type, terminus, core_pos, residue, core_variant) %>%
  summarise(
    mean_score = mean(score_norm, na.rm = TRUE),
    median_score = median(score_norm, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    n_barcodes = n_distinct(Barcode),
    n_variants = n_distinct(ID),
    .groups = "drop"
  )

# ============================================================
# 6. Core-collapsed viridis heatmap plotting
# ============================================================

plot_core_collapsed_heatmap <- function(
    core_collapsed_summary,
    core_pos_levels,
    residue_levels,
    title,
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1),
    show_y_title = TRUE
) {
  
  plateau <- sort(plateau)
  plateau[1] <- max(plateau[1], limits[1])
  plateau[2] <- min(plateau[2], limits[2])
  eps <- diff(limits) * 1e-3
  
  p <- core_collapsed_summary %>%
    filter(core_pos %in% core_pos_levels) %>%
    mutate(
      core_pos_label = factor(
        make_core_pos_labels(core_pos),
        levels = make_core_pos_labels(core_pos_levels)
      ),
      residue = factor(residue, levels = rev(residue_levels))
    ) %>%
    ggplot(aes(x = core_pos_label, y = residue, fill = mean_score)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(aes(label = n_variants), size = 2.4) +
    scale_fill_gradientn(
      colours = c(
        "#3B4CC0",
        "#C6D4FF",
        "#FFFFFF",
        "#FFFFFF",
        "#FFD1C2",
        "#B40426"
      ),
      values = scales::rescale(c(
        limits[1],
        plateau[1] - eps,
        plateau[1],
        plateau[2],
        plateau[2] + eps,
        limits[2]
      )),
      limits = limits,
      oob = scales::squish,
      na.value = "grey70",
      name = "Normalised\nscore"
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(
      x = "Position relative to core",
      y = "Residue",
      title = title,
      subtitle = "Tile label = number of contributing variant IDs"
    )
  
  if (!show_y_title) {
    p <- p + theme(axis.title.y = element_blank())
  }
  
  p
}
  


n_core_pos_levels <- c(-5, -4, -3, -2, -1)
c_core_pos_levels <- c(1, 2, 3, 4, 5)

p_core_collapsed_nterm_heatmap <- plot_core_collapsed_heatmap(
  core_collapsed_summary = core_collapsed_summary,
  core_pos_levels = n_core_pos_levels,
  residue_levels = residue_levels,
  title = "N-terminal core-collapsed variant scores",
  limits = c(0.5, 1.5),
  show_y_title = TRUE
)

p_core_collapsed_cterm_heatmap <- plot_core_collapsed_heatmap(
  core_collapsed_summary = core_collapsed_summary,
  core_pos_levels = c_core_pos_levels,
  residue_levels = residue_levels,
  title = "C-terminal core-collapsed variant scores",
  limits = c(0.5, 1.5),
  show_y_title = FALSE
)

p_core_collapsed_heatmap_split <-
  p_core_collapsed_nterm_heatmap +
  p_core_collapsed_cterm_heatmap +
  patchwork::plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "right")

# ============================================================
# 7. Export core-collapsed tables
# ============================================================

write_csv(core_substitution_scores, "surface_core_substitution_scores.csv")
write_csv(core_insertion_scores, "surface_core_insertion_scores.csv")
write_csv(core_deletion_scores, "surface_core_deletion_scores.csv")

write_csv(core_collapsed_scores, "surface_core_collapsed_scores.csv")
write_csv(core_collapsed_summary, "surface_core_collapsed_summary.csv")
write_csv(core_collapsed_summary_by_edit_type, "surface_core_collapsed_summary_by_edit_type.csv")

# ============================================================
# 8. Print core-collapsed heatmaps
# ============================================================
p_core_collapsed_heatmap_split

