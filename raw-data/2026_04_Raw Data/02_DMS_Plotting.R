# ============================================================
# 02_surface_variant_heatmaps.R
# Chunk 1: Direct variant representations with viridis heatmaps
# ============================================================

library(tidyverse)
library(patchwork)

# ============================================================
# 0. Load scored objects and settings
# ============================================================

surface_analysis <- readRDS("surface_analysis_qc_scoring_objects.rds")

score_table_norm_filtered <- surface_analysis$scores$score_table_norm_filtered
barcode_scores_norm_filtered <- surface_analysis$scores$barcode_scores_norm_filtered

settings <- surface_analysis$settings

aa_order <- settings$aa_order
residue_levels <- settings$residue_levels
residue_levels_3aa <- c(
  "His", "Lys", "Arg",
  "Asp", "Glu",
  "Asn", "Gln",
  "Pro", "Gly",
  "Ser", "Thr",
  "Cys", "Met",
  "Ala", "Ile", "Leu", "Val",
  "Phe", "Trp", "Tyr",
  "Stop"
)
base_seq <- settings$base_seq

base_aa <- str_split(base_seq, "", simplify = TRUE)[1, ]

aa3_to_aa1 <- c(
  Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
  Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
  Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P",
  Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
  Stop = "*", Ter = "*"
)

aa1_to_aa3 <- setNames(names(aa3_to_aa1), aa3_to_aa1)
aa3 <- paste(names(aa3_to_aa1), collapse = "|")
aa_alt <- paste(aa_order, collapse = "|")

n_2ins_pattern <- paste0("^p\\.Trp1_Leu2ins(", aa_alt, ")(", aa_alt, ")")
c_2ins_pattern <- paste0("^p\\.Leu24_Trp25ins(", aa_alt, ")(", aa_alt, ")")

n_1ins_pattern <- paste0("^p\\.Trp1_Leu2ins(", aa_alt, ")(?:\\s*\\|.*)?$")
c_1ins_pattern <- paste0("^p\\.Leu24_Trp25ins(", aa_alt, ")(?:\\s*\\|.*)?$")

# ============================================================
# 1. Insertion summaries
# ============================================================

summarise_2aa_insertion_scores <- function(
    barcode_scores_norm,
    score_col,
    ins_pattern,
    aa_order,
    required_ids = NULL
) {
  insert_scores <- barcode_scores_norm %>%
    {
      if (!is.null(required_ids)) filter(., ID %in% required_ids) else .
    } %>%
    mutate(
      ins_aa1 = str_match(ID, ins_pattern)[, 2],
      ins_aa2 = str_match(ID, ins_pattern)[, 3]
    ) %>%
    filter(!is.na(ins_aa1), !is.na(ins_aa2)) %>%
    mutate(
      ins_aa1 = factor(ins_aa1, levels = aa_order),
      ins_aa2 = factor(ins_aa2, levels = aa_order)
    )
  
  insert_by_biorep <- insert_scores %>%
    group_by(ins_aa1, ins_aa2, bio_rep) %>%
    summarise(
      score_value = mean(.data[[score_col]], na.rm = TRUE),
      n_barcodes_this_biorep = n_distinct(Barcode),
      internal_barcode_sd = sd(.data[[score_col]], na.rm = TRUE),
      .groups = "drop"
    )
  
  insert_summary <- insert_by_biorep %>%
    group_by(ins_aa1, ins_aa2) %>%
    summarise(
      mean_score = mean(score_value, na.rm = TRUE),
      sd_biorep = sd(score_value, na.rm = TRUE),
      sem_biorep = sd_biorep / sqrt(sum(!is.na(score_value))),
      n_bioreps = sum(!is.na(score_value)),
      mean_internal_barcode_sd = mean(internal_barcode_sd, na.rm = TRUE),
      mean_n_barcodes_per_biorep = mean(n_barcodes_this_biorep, na.rm = TRUE),
      .groups = "drop"
    )
  
  barcode_replication <- insert_scores %>%
    group_by(ins_aa1, ins_aa2) %>%
    summarise(
      n_barcodes_total = n_distinct(Barcode),
      .groups = "drop"
    )
  
  insert_summary <- insert_summary %>%
    left_join(barcode_replication, by = c("ins_aa1", "ins_aa2"))
  
  insert_summary_full <- insert_summary %>%
    complete(
      ins_aa1 = factor(ins_aa1, levels = aa_order),
      ins_aa2 = factor(ins_aa2, levels = aa_order)
    )
  
  replication_check <- insert_summary %>%
    arrange(desc(n_barcodes_total)) %>%
    select(
      ins_aa1, ins_aa2,
      mean_score,
      sd_biorep,
      sem_biorep,
      n_bioreps,
      n_barcodes_total,
      mean_n_barcodes_per_biorep,
      mean_internal_barcode_sd
    )
  
  list(
    insert_scores = insert_scores,
    insert_by_biorep = insert_by_biorep,
    insert_summary = insert_summary,
    insert_summary_full = insert_summary_full,
    replication_check = replication_check
  )
}

summarise_1aa_insertion_scores <- function(
    barcode_scores_norm,
    score_col,
    ins_pattern,
    terminus_label,
    aa_order
) {
  insert_scores <- barcode_scores_norm %>%
    mutate(ins_aa1 = str_match(ID, ins_pattern)[, 2]) %>%
    filter(!is.na(ins_aa1)) %>%
    mutate(
      terminus = terminus_label,
      ins_aa1 = factor(ins_aa1, levels = aa_order)
    )
  
  insert_by_biorep <- insert_scores %>%
    group_by(terminus, ins_aa1, bio_rep) %>%
    summarise(
      score_value = mean(.data[[score_col]], na.rm = TRUE),
      n_barcodes_this_biorep = n_distinct(Barcode),
      internal_barcode_sd = sd(.data[[score_col]], na.rm = TRUE),
      .groups = "drop"
    )
  
  insert_summary <- insert_by_biorep %>%
    group_by(terminus, ins_aa1) %>%
    summarise(
      mean_score = mean(score_value, na.rm = TRUE),
      sd_biorep = sd(score_value, na.rm = TRUE),
      sem_biorep = sd_biorep / sqrt(sum(!is.na(score_value))),
      n_bioreps = sum(!is.na(score_value)),
      mean_internal_barcode_sd = mean(internal_barcode_sd, na.rm = TRUE),
      mean_n_barcodes_per_biorep = mean(n_barcodes_this_biorep, na.rm = TRUE),
      .groups = "drop"
    )
  
  barcode_replication <- insert_scores %>%
    group_by(terminus, ins_aa1) %>%
    summarise(
      n_barcodes_total = n_distinct(Barcode),
      .groups = "drop"
    )
  
  insert_summary %>%
    left_join(barcode_replication, by = c("terminus", "ins_aa1")) %>%
    complete(
      terminus = terminus_label,
      ins_aa1 = factor(aa_order, levels = aa_order)
    )
}

insert_2aa_nterm <- summarise_2aa_insertion_scores(
  barcode_scores_norm = barcode_scores_norm_filtered,
  score_col = "score_norm",
  ins_pattern = n_2ins_pattern,
  aa_order = aa_order
)

insert_2aa_cterm <- summarise_2aa_insertion_scores(
  barcode_scores_norm = barcode_scores_norm_filtered,
  score_col = "score_norm",
  ins_pattern = c_2ins_pattern,
  aa_order = aa_order
)

insert_1aa_nterm <- summarise_1aa_insertion_scores(
  barcode_scores_norm = barcode_scores_norm_filtered,
  score_col = "score_norm",
  ins_pattern = n_1ins_pattern,
  terminus_label = "N-term",
  aa_order = aa_order
)

insert_1aa_cterm <- summarise_1aa_insertion_scores(
  barcode_scores_norm = barcode_scores_norm_filtered,
  score_col = "score_norm",
  ins_pattern = c_1ins_pattern,
  terminus_label = "C-term",
  aa_order = aa_order
)

insert_1aa_summary <- bind_rows(insert_1aa_nterm, insert_1aa_cterm) %>%
  complete(
    terminus = c("N-term", "C-term"),
    ins_aa1 = factor(aa_order, levels = aa_order)
  )

# ============================================================
# 2. Substitution and compound-substitution parsing
# ============================================================

parse_substitutions_long <- function(score_table_norm_filtered) {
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
      substitution_type = if_else(
        n_subs_in_id == 1,
        "Single substitution",
        "Compound substitution"
      )
    )
}

substitution_long <- parse_substitutions_long(score_table_norm_filtered)

# ============================================================
# 2a. DMS-style single-substitution representation
# ============================================================
# This is deliberately NOT core-remapped.
# One tile = one protein-level single substitution, e.g. Trp1Arg.
# Multiple synonymous codons / barcodes for the same protein variant are pooled
# only within that exact protein variant.

# ============================================================
# 2a. DMS-style single-substitution representation (barcode-level)
# No core mapping
# No early stop filtering
# Preserves multiple barcodes per protein variant
# ============================================================

# ============================================================
# 2a. DMS-style single-substitution representation
# Protein-level grouping; codon/barcode variants pooled within protein variant
# No core mapping
# No early stop filtering
# ============================================================

dms_single_substitution_scores <- barcode_scores_norm_filtered %>%
  mutate(
    protein_variant = str_split_fixed(ID, "\\s*\\|", 2)[, 1],
    protein_part = protein_variant,
    sub_matches = str_match_all(
      protein_part,
      paste0("(", aa3, ")([0-9]+)(", aa3, "|Ter|Stop)")
    ),
    n_subs_in_id = map_int(sub_matches, nrow)
  ) %>%
  filter(n_subs_in_id == 1) %>%
  mutate(
    ref_aa3 = map_chr(sub_matches, ~ .x[1, 2]),
    protein_pos = map_int(sub_matches, ~ as.integer(.x[1, 3])),
    alt_aa3 = map_chr(sub_matches, ~ .x[1, 4]),
    terminus = case_when(
      protein_pos <= 3 ~ "N-term",
      protein_pos >= 23 ~ "C-term",
      TRUE ~ "Core"
    )
  ) %>%
  filter(
    protein_pos %in% c(1, 2, 3, 23, 24, 25)
  ) %>%
  group_by(terminus, protein_pos, ref_aa3, alt_aa3, protein_variant) %>%
  summarise(
    score_norm = mean(score_norm, na.rm = TRUE),
    score = mean(score, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    n_barcodes = n_distinct(Barcode),
    n_codon_variants = n_distinct(ID),
    codon_variant_examples = paste(head(unique(ID), 3), collapse = " ; "),
    .groups = "drop"
  )



# ============================================================
# 2b. Compound substitutions
# ============================================================

parse_compound_substitution_pairs <- function(substitution_long) {
  substitution_long %>%
    filter(n_subs_in_id == 2) %>%
    arrange(ID, Barcode, protein_pos) %>%
    group_by(ID, Barcode) %>%
    summarise(
      score_norm = first(score_norm),
      mean_score_raw = first(mean_score),
      sd_score = first(sd_score),
      variant_class = first(variant_class),
      pos_1 = protein_pos[1],
      pos_2 = protein_pos[2],
      ref_1 = ref_aa3[1],
      ref_2 = ref_aa3[2],
      alt_1 = alt_aa3[1],
      alt_2 = alt_aa3[2],
      .groups = "drop"
    ) %>%
    mutate(
      pair_label = paste0(ref_1, pos_1, "/", ref_2, pos_2),
      terminus = case_when(
        pos_1 <= 3 & pos_2 <= 3 ~ "N-term",
        pos_1 >= 23 & pos_2 >= 23 ~ "C-term",
        TRUE ~ "Mixed/core"
      ),
      alt_1 = factor(alt_1, levels = aa_order),
      alt_2 = factor(alt_2, levels = aa_order)
    )
}

compound_substitution_pairs <- parse_compound_substitution_pairs(substitution_long)

compound_substitution_pair_summary <- compound_substitution_pairs %>%
  group_by(pair_label, terminus, pos_1, pos_2, alt_1, alt_2) %>%
  summarise(
    mean_score = mean(score_norm, na.rm = TRUE),
    median_score = median(score_norm, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    n_barcodes = n_distinct(Barcode),
    n_variants = n_distinct(ID),
    .groups = "drop"
  ) %>%
  group_by(pair_label, terminus, pos_1, pos_2) %>%
  complete(
    alt_1 = factor(aa_order, levels = aa_order),
    alt_2 = factor(aa_order, levels = aa_order)
  ) %>%
  ungroup()

# ============================================================
# 2c. Explicit deletions
# ============================================================

deletion_summary <- score_table_norm_filtered %>%
  filter(str_detect(ID, "^p\\.Leu2del|^L2_del|^p\\.Leu24del|^L24_del")) %>%
  mutate(
    deletion_label = case_when(
      str_detect(ID, "^p\\.Leu2del|^L2_del") ~ "N-term Leu2del",
      str_detect(ID, "^p\\.Leu24del|^L24_del") ~ "C-term Leu24del",
      TRUE ~ "Deletion"
    )
  ) %>%
  group_by(deletion_label) %>%
  summarise(
    mean_score = mean(score_norm, na.rm = TRUE),
    median_score = median(score_norm, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    n_barcodes = n_distinct(Barcode),
    n_variants = n_distinct(ID),
    .groups = "drop"
  )

# ============================================================
# 3. Viridis plotting functions
# ============================================================

# ============================================================
# Shared diverging heatmap scale
# ============================================================

scale_fill_score_diverging <- function(
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1),
    na.value = "grey70",
    name = "Normalised\nscore"
) {
  plateau <- sort(plateau)
  plateau[1] <- max(plateau[1], limits[1])
  plateau[2] <- min(plateau[2], limits[2])
  eps <- diff(limits) * 1e-3
  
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
    na.value = na.value,
    name = name
  )
}

plot_2aa_insertion_heatmap <- function(
    insert_2aa_nterm,
    insert_2aa_cterm,
    aa_order,
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1)
) {
  bind_rows(
    insert_2aa_nterm$insert_summary_full %>%
      mutate(library = "Trp1_Leu2"),
    insert_2aa_cterm$insert_summary_full %>%
      mutate(library = "Leu24_Trp25")
  ) %>%
    mutate(
      library = factor(library, levels = c("Trp1_Leu2", "Leu24_Trp25")),
      ins_aa1 = factor(ins_aa1, levels = aa_order),
      ins_aa2 = factor(ins_aa2, levels = aa_order)
    ) %>%
    ggplot(aes(x = ins_aa2, y = ins_aa1, fill = mean_score)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(
      aes(label = if_else(is.na(n_barcodes_total), "", as.character(n_barcodes_total))),
      size = 1.8
    ) +
    facet_wrap(~ library, nrow = 1) +
    coord_equal() +
    scale_x_discrete(limits = rev(aa_order), position = "top") +
    scale_y_discrete(drop = FALSE) +
    scale_fill_score_diverging(limits = limits, plateau = plateau) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 0)
    ) +
    labs(
      x = "Second inserted amino acid",
      y = "First inserted amino acid",
      title = "Two-amino-acid insertion scores",
      subtitle = "Facets show insertion site; tile label = number of filtered barcodes"
    )
}

plot_1aa_insertion_heatmap <- function(
    insert_1aa_summary,
    aa_order,
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1)
) {
  insert_1aa_summary %>%
    mutate(
      terminus = factor(terminus, levels = c("N-term", "C-term")),
      ins_aa1 = factor(ins_aa1, levels = rev(aa_order))
    ) %>%
    ggplot(aes(x = 1, y = ins_aa1, fill = mean_score)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(
      aes(label = if_else(is.na(n_barcodes_total), "", as.character(n_barcodes_total))),
      size = 2.5
    ) +
    facet_wrap(~ terminus, nrow = 1) +
    scale_x_continuous(breaks = NULL) +
    scale_y_discrete(drop = FALSE) +
    scale_fill_score_diverging(limits = limits, plateau = plateau) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    ) +
    labs(
      y = "Inserted amino acid",
      title = "Single amino-acid insertion scores",
      subtitle = "Facets show insertion site; tile label = number of filtered barcodes"
    )
}

plot_dms_single_substitution_heatmap <- function(
    dms_single_substitution_scores,
    protein_pos_levels,
    residue_levels_3aa,
    title,
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1),
    show_y_title = TRUE
) {
  pos_labels <- dms_single_substitution_scores %>%
    filter(protein_pos %in% protein_pos_levels) %>%
    distinct(protein_pos, ref_aa3) %>%
    arrange(match(protein_pos, protein_pos_levels)) %>%
    mutate(protein_pos_label = paste0(ref_aa3, protein_pos))
  
  p <- dms_single_substitution_scores %>%
    filter(protein_pos %in% protein_pos_levels) %>%
    left_join(pos_labels, by = c("protein_pos", "ref_aa3")) %>%
    mutate(
      protein_pos_label = factor(
        protein_pos_label,
        levels = pos_labels$protein_pos_label
      ),
      alt_aa3 = factor(alt_aa3, levels = rev(residue_levels_3aa))
    ) %>%
    ggplot(aes(x = protein_pos_label, y = alt_aa3, fill = score_norm)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(aes(label = n_codon_variants), size = 2.4) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    scale_fill_score_diverging(limits = limits, plateau = plateau) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(
      x = "Protein position",
      y = "Substituted residue",
      title = title,
      subtitle = "Single amino-acid substitutions; tile label = number of filtered barcodes"
    )
  
  if (!show_y_title) {
    p <- p + theme(axis.title.y = element_blank())
  }
  
  p
}

plot_compound_substitution_pair_heatmaps <- function(
    compound_substitution_pair_summary,
    aa_order,
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1)
) {
  compound_substitution_pair_summary %>%
    mutate(
      alt_1 = factor(alt_1, levels = aa_order),
      alt_2 = factor(alt_2, levels = aa_order)
    ) %>%
    ggplot(aes(x = alt_2, y = alt_1, fill = mean_score)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(
      aes(label = if_else(is.na(n_variants), "", as.character(n_variants))),
      size = 1.8
    ) +
    facet_wrap(~ pair_label, nrow = 1) +
    coord_equal() +
    scale_fill_score_diverging(limits = limits, plateau = plateau) +
    scale_x_discrete(limits = rev(aa_order), position = "top") +
    scale_y_discrete(drop = FALSE) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 0)
    ) +
    labs(
      x = "Second substituted residue",
      y = "First substituted residue",
      title = "Compound substitution scores",
      subtitle = "Facets show substituted position pairs; tile label = number of variant IDs"
    )
}

plot_deletion_heatmap <- function(
    deletion_summary,
    limits = c(0.5, 1.5),
    plateau = c(0.9, 1.1)
) {
  deletion_summary %>%
    mutate(deletion_label = factor(deletion_label, levels = deletion_label)) %>%
    ggplot(aes(x = deletion_label, y = "Deletion", fill = mean_score)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = n_barcodes), size = 3) +
    scale_fill_score_diverging(limits = limits, plateau = plateau) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(
      x = NULL,
      title = "Explicit terminal deletion scores",
      subtitle = "Tile label = number of filtered barcodes"
    )
}

# ============================================================
# 4. Generate direct viridis heatmaps
# ============================================================

p_insert_2aa_nterm_cterm_heatmaps <- plot_2aa_insertion_heatmap(
  insert_2aa_nterm = insert_2aa_nterm,
  insert_2aa_cterm = insert_2aa_cterm,
  aa_order = aa_order,
  limits = c(0.5, 1.5)
)

p_insert_2aa_nterm_heatmap <- p_insert_2aa_nterm_cterm_heatmaps
p_insert_2aa_cterm_heatmap <- p_insert_2aa_nterm_cterm_heatmaps

p_insert_1aa_heatmap <- plot_1aa_insertion_heatmap(
  insert_1aa_summary = insert_1aa_summary,
  aa_order = aa_order,
  limits = c(0.5, 1.5)
)

p_substitution_nterm_heatmap <- plot_dms_single_substitution_heatmap(
  dms_single_substitution_scores = dms_single_substitution_scores,
  protein_pos_levels = c(1, 2, 3),
  residue_levels_3aa = residue_levels_3aa,
  title = "N-terminal DMS single-substitution scores",
  limits = c(0.5, 1.5),
  show_y_title = TRUE
)

p_substitution_cterm_heatmap <- plot_dms_single_substitution_heatmap(
  dms_single_substitution_scores = dms_single_substitution_scores,
  protein_pos_levels = c(23, 24, 25),
  residue_levels_3aa = residue_levels_3aa,
  title = "C-terminal DMS single-substitution scores",
  limits = c(0.5, 1.5),
  show_y_title = FALSE
)

p_substitution_nterm_cterm_heatmaps <-
  p_substitution_nterm_heatmap +
  p_substitution_cterm_heatmap +
  patchwork::plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "right")

p_compound_substitution_heatmaps <- plot_compound_substitution_pair_heatmaps(
  compound_substitution_pair_summary = compound_substitution_pair_summary,
  aa_order = aa_order,
  limits = c(0.5, 1.5)
)

p_deletion_heatmap <- plot_deletion_heatmap(
  deletion_summary = deletion_summary,
  limits = c(0.5, 1.5)
)

# ============================================================
# 5. Export direct-representation tables
# ============================================================

write_csv(insert_1aa_summary, "surface_1aa_insertion_summary.csv")

write_csv(insert_2aa_nterm$insert_by_biorep, "surface_nterm_2ins_scores_by_biorep.csv")
write_csv(insert_2aa_nterm$insert_summary, "surface_nterm_2ins_scores_summary.csv")
write_csv(insert_2aa_nterm$replication_check, "surface_nterm_2ins_internal_replication_check.csv")

write_csv(insert_2aa_cterm$insert_by_biorep, "surface_cterm_2ins_scores_by_biorep.csv")
write_csv(insert_2aa_cterm$insert_summary, "surface_cterm_2ins_scores_summary.csv")
write_csv(insert_2aa_cterm$replication_check, "surface_cterm_2ins_internal_replication_check.csv")

write_csv(substitution_long, "surface_substitutions_long.csv")
write_csv(dms_single_substitution_scores, "surface_dms_single_substitution_scores.csv")

write_csv(compound_substitution_pairs, "surface_compound_substitution_pairs.csv")
write_csv(compound_substitution_pair_summary, "surface_compound_substitution_pair_summary.csv")

write_csv(deletion_summary, "surface_terminal_deletion_summary.csv")

# ============================================================
# 6. Print direct heatmaps
# ============================================================

p_insert_2aa_nterm_cterm_heatmaps
p_compound_substitution_heatmaps

p_substitution_nterm_cterm_heatmaps
p_insert_1aa_heatmap

p_deletion_heatmap

