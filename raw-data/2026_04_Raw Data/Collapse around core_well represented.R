# ============================================================
# Core-aligned terminal variant expansion
# Each variant contributes score to all observed N/C flank positions
# Core = p4-p22: VALILGIFLGTFIAFWVVY
# ============================================================
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Analysis with Binary.R")
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Post_QC.R")
library(tidyverse)
library(patchwork)

base_seq <- "WLTVALILGIFLGTFIAFWVVYLLW"
base_aa <- str_split(base_seq, "", simplify = TRUE)[1, ]

core_start <- 4
core_end   <- 22

aa3_to_aa1 <- c(
  Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
  Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
  Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P",
  Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
  Stop = "*", Ter = "*"
)

aa3 <- paste(names(aa3_to_aa1), collapse = "|")

# ----------------------------
# Function: convert variant ID into core-aligned terminal residues
# ----------------------------

expand_to_core_aligned <- function(id) {
  
  seq_vec <- base_aa
  
  # synonymous / WT-like
  if (id == "_wt" || str_detect(id, "_sy")) {
    return(tibble(
      core_pos = c(-3, -2, -1, 1, 2, 3),
      residue = c(seq_vec[1:3], seq_vec[23:25]),
      edit_type = "WT/SY"
    ))
  }
  
  # ----------------------------
  # Substitution: p.Trp1Asn etc
  # Return only the changed residue
  # ----------------------------
  
  sub_match <- str_match(
    id,
    paste0("^p\\.(", aa3, ")([0-9]+)(", aa3, "|Ter|Stop)(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(sub_match[1, 1])) {
    pos <- as.integer(sub_match[1, 3])
    alt <- aa3_to_aa1[[sub_match[1, 4]]]
    
    core_pos <- case_when(
      pos == 1  ~ -3,
      pos == 2  ~ -2,
      pos == 3  ~ -1,
      pos == 23 ~ 1,
      pos == 24 ~ 2,
      pos == 25 ~ 3,
      TRUE ~ NA_integer_
    )
    
    return(tibble(
      core_pos = core_pos,
      residue = alt,
      edit_type = "Substitution"
    ))
  }
  
  # ----------------------------
  # Explicit deletion handling
  # Only two deletions in library
  # ----------------------------
  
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
  
  # N insertion: p.Trp1_Leu2insAsnLys or p.Trp1_Leu2insAsn
  # ----------------------------
  # Insertion patterns
  # Allow optional trailing DNA annotation after the protein-level change
  # ----------------------------
  
  # ----------------------------
  # N-terminal insertion
  # Include WT first residue + inserted residues
  # Example: p.Trp1_Leu2insStopGly -> c-5W, c-4*, c-3G
  # ----------------------------
  
  n_ins_match <- str_match(
    id,
    paste0("^p\\.Trp1_Leu2ins(", aa3, ")(?:(", aa3, "))?(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(n_ins_match[1, 1])) {
    ins <- c(
      aa3_to_aa1[[n_ins_match[1, 2]]],
      if (!is.na(n_ins_match[1, 3])) aa3_to_aa1[[n_ins_match[1, 3]]] else NULL
    )
    
    residues <- c("W", ins)
    
    core_positions <- seq(
      from = -3 - length(ins),
      to   = -3,
      by   = 1
    )
    
    return(tibble(
      core_pos = core_positions,
      residue = residues,
      edit_type = "Insertion_N"
    ))
  }
  
  # ----------------------------
  # C-terminal insertion
  # Include inserted residues + WT last residue
  # Example: p.Leu24_Trp25insAsnLys -> c+3N, c+4K, c+5W
  # ----------------------------
  
  c_ins_match <- str_match(
    id,
    paste0("^p\\.Leu24_Trp25ins(", aa3, ")(?:(", aa3, "))?(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(c_ins_match[1, 1])) {
    ins <- c(
      aa3_to_aa1[[c_ins_match[1, 2]]],
      if (!is.na(c_ins_match[1, 3])) aa3_to_aa1[[c_ins_match[1, 3]]] else NULL
    )
    
    residues <- c(ins, "W")
    
    core_positions <- seq(
      from = 3,
      to   = 3 + length(ins),
      by   = 1
    )
    
    return(tibble(
      core_pos = core_positions,
      residue = residues,
      edit_type = "Insertion_C"
    ))
  }  
  # Find core sequence in edited sequence
  core_seq <- paste0(base_aa[core_start:core_end], collapse = "")
  edited_seq <- paste0(seq_vec, collapse = "")
  core_start_new <- str_locate(edited_seq, fixed(core_seq))[1, 1]
  
  if (is.na(core_start_new)) {
    return(tibble())
  }
  
  core_end_new <- core_start_new + nchar(core_seq) - 1
  
  n_flank <- seq_vec[seq_len(core_start_new - 1)]
  c_flank <- seq_vec[(core_end_new + 1):length(seq_vec)]
  
  bind_rows(
    tibble(
      core_pos = seq(-length(n_flank), -1),
      residue = n_flank,
      edit_type = "N flank"
    ),
    tibble(
      core_pos = seq_along(c_flank),
      residue = c_flank,
      edit_type = "C flank"
    )
  )
}

# ----------------------------
# Expand every scored variant
# ----------------------------

well_represented_ids <- well_represented_variants %>%
  pull(ID) %>%
  unique()

core_aligned_variant_scores <- binary_score_table_norm %>%
  filter(ID %in% well_represented_ids) %>%
  mutate(row_id = row_number()) %>%
  group_by(row_id) %>%
  group_modify(~ {
    expand_to_core_aligned(.x$ID) %>%
      mutate(
        ID = .x$ID,
        Barcode = .x$Barcode,
        binary_score_norm = .x$binary_score_norm,
        mean_binary_score = .x$mean_binary_score,
        mean_log2_high_vs_nothigh = .x$mean_log2_high_vs_nothigh,
        variant_class = .x$variant_class
      )
  }) %>%
  ungroup() %>%
  mutate(
    core_variant = paste0(
      "c",
      if_else(core_pos > 0, paste0("+", core_pos), as.character(core_pos)),
      residue
    )
  )

write_csv(
  core_aligned_variant_scores,
  "surface_binary_core_aligned_variant_scores.csv"
)

library(patchwork)

# ----------------------------
# Drop any variant containing an early stop
# ----------------------------

core_variant_summary_no_stop <- core_aligned_variant_scores %>%
  filter(
    variant_class != "Early STOP",
    !str_detect(ID, "Stop|Ter"),
    residue != "*"
  ) %>%
  mutate(
    terminus = case_when(
      core_pos < 0 ~ "N-term",
      core_pos > 0 ~ "C-term",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(terminus)) %>%
  group_by(terminus, core_pos, residue, core_variant) %>%
  summarise(
    mean_binary_score_norm = mean(binary_score_norm, na.rm = TRUE),
    median_binary_score_norm = median(binary_score_norm, na.rm = TRUE),
    sd_binary_score_norm = sd(binary_score_norm, na.rm = TRUE),
    mean_log2_high_vs_nothigh = mean(mean_log2_high_vs_nothigh, na.rm = TRUE),
    n_barcodes = n_distinct(Barcode),
    n_variants = n_distinct(ID),
    .groups = "drop"
  )

write_csv(
  core_variant_summary_no_stop,
  "surface_binary_core_variant_summary_no_stop.csv"
)

# ----------------------------
# Plot settings
# ----------------------------

residue_levels <- c(
  "H", "K", "R", "D", "E", "N", "Q", "P", "G", "S",
  "T", "C", "M", "A", "I", "L", "V", "F", "W", "Y"
)

n_core_pos_levels <- c(-5, -4, -3, -2, -1)
c_core_pos_levels <- c(1, 2, 3, 4, 5)

make_core_pos_labels <- function(x) {
  paste0("c", if_else(x > 0, paste0("+", x), as.character(x)))
}

# ----------------------------
# N-term heatmap
# ----------------------------

p_core_variant_heatmap_n <- core_variant_summary_no_stop %>%
  filter(core_pos %in% n_core_pos_levels) %>%
  mutate(
    core_pos_label = factor(
      make_core_pos_labels(core_pos),
      levels = make_core_pos_labels(n_core_pos_levels)
    ),
    residue = factor(residue, levels = rev(residue_levels))
  ) %>%
  ggplot(aes(x = core_pos_label, y = residue, fill = mean_binary_score_norm)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = n_variants), size = 2.4) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0, 2),
    oob = scales::squish,
    na.value = "grey70",
    name = "Binary\nscore"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    x = "Position relative to core",
    y = "Residue",
    title = "N-terminal core-aligned variants"
  )

# ----------------------------
# C-term heatmap
# ----------------------------

p_core_variant_heatmap_c <- core_variant_summary_no_stop %>%
  filter(core_pos %in% c_core_pos_levels) %>%
  mutate(
    core_pos_label = factor(
      make_core_pos_labels(core_pos),
      levels = make_core_pos_labels(c_core_pos_levels)
    ),
    residue = factor(residue, levels = rev(residue_levels))
  ) %>%
  ggplot(aes(x = core_pos_label, y = residue, fill = mean_binary_score_norm)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = n_variants), size = 2.4) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0, 2),
    oob = scales::squish,
    na.value = "grey70",
    name = "Binary\nscore"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.y = element_blank()
  ) +
  labs(
    x = "Position relative to core",
    title = "C-terminal core-aligned variants"
  )
# ----------------------------
# Patchwork
# ----------------------------

p_core_variant_heatmap_split <-
  p_core_variant_heatmap_n +
  p_core_variant_heatmap_c +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "right")

p_core_variant_heatmap_split
