source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/01__surface_qc_and_scoring.R")
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/02_DMS_Plotting.R")
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/02_Plotting.R")


# ---- exploratory plot: top variants with barcode-level replicates + SY / Early STOP controls ----

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggbeeswarm)

n_top <- 12
score_col <- "score_norm"

# ---- top variants ----
top_variants <- score_table_norm_filtered %>%
  filter(!is.na(.data[[score_col]])) %>%
  arrange(desc(.data[[score_col]])) %>%
  slice_head(n = n_top) %>%
  mutate(ID_label = factor(ID, levels = rev(ID))) %>%
  select(ID, ID_label, top_score = all_of(score_col))

# ---- full library distribution (background violin) ----
library_distribution <- score_table_norm_filtered %>%
  filter(!is.na(.data[[score_col]])) %>%
  select(library_score = all_of(score_col)) %>%
  crossing(ID_label = levels(top_variants$ID_label)) %>%
  mutate(ID_label = factor(ID_label, levels = levels(top_variants$ID_label)))

# ---- barcode-level points for top variants ----
barcode_plot_df <- barcode_scores_norm_filtered %>%
  semi_join(top_variants, by = "ID") %>%
  left_join(top_variants, by = "ID") %>%
  mutate(
    bio_rep = factor(bio_rep),
    ID_label = factor(ID_label, levels = levels(top_variants$ID_label))
  )

# ---- join variant_class onto barcode table ----
barcode_with_class <- barcode_scores_norm_filtered %>%
  left_join(
    score_table_norm_filtered %>% select(ID, variant_class),
    by = "ID"
  )

# ---- barcode-level controls (SY + Early STOP), replicated across rows ----
control_plot_df <- barcode_with_class %>%
  filter(variant_class %in% c("SY", "Early STOP")) %>%
  mutate(
    control_class = factor(variant_class, levels = c("SY", "Early STOP"))
  ) %>%
  crossing(ID_label = levels(top_variants$ID_label)) %>%
  mutate(ID_label = factor(ID_label, levels = levels(top_variants$ID_label)))

# ---- plot ----
ggplot() +
  geom_violin(
    data = library_distribution,
    aes(x = library_score, y = ID_label),
    fill = "grey85",
    colour = "grey60",
    linewidth = 0.25,
    alpha = 0.7,
    scale = "width",
    trim = TRUE
  ) +
  ggbeeswarm::geom_quasirandom(
    data = barcode_plot_df,
    aes(x = .data[[score_col]], y = ID_label, colour = bio_rep),
    width = 0.18,
    size = 2.2,
    alpha = 0.85
  ) +
  ggbeeswarm::geom_quasirandom(
    data = control_plot_df,
    aes(x = .data[[score_col]], y = ID_label, fill = control_class),
    shape = 21,
    colour = "black",
    size = 2.0,
    stroke = 0.3,
    alpha = 0.8,
    width = 0.18
  ) +
  # geom_point(
  #   data = top_variants,
  #   aes(x = top_score, y = ID_label),
  #   shape = 21,
  #   fill = "white",
  #   colour = "black",
  #   size = 2.8,
  #   stroke = 0.6
  # ) +
  scale_fill_manual(
    values = c("SY" = "grey70", "Early STOP" = "#2C7FB8"),
    name = "Controls"
  ) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Normalised surface-expression score",
    y = NULL,
    colour = "BioRep",
    title = paste0("Top ", n_top, " variants: barcode distributions"),
    subtitle = "Grey violin = full library; coloured = bio reps; grey = SY; blue = early STOP"
  )



# ============================================================
# Single full-library violin with Early STOP, SY, and c-2 Arg overlaid
# Requires:
#   score_table_norm_filtered
#   core_collapsed_scores
# ============================================================

library(tidyverse)
library(ggbeeswarm)

# ---- 1. Full-library violin background ----

library_violin_df <- score_table_norm_filtered %>%
  mutate(plot_group = "Full library")

# ---- 2. Overlay points ----

early_stop_points <- score_table_norm_filtered %>%
  filter(variant_class == "Early STOP") %>%
  transmute(
    plot_group = "Full library",
    point_class = "Early STOP",
    ID,
    Barcode,
    score_norm
  )

sy_points <- score_table_norm_filtered %>%
  filter(variant_class == "SY") %>%
  transmute(
    plot_group = "Full library",
    point_class = "SY",
    ID,
    Barcode,
    score_norm
  )

cminus2_arg_points <- core_collapsed_scores %>%
  filter(
    core_pos == -2,
    residue == "R"
  ) %>%
  distinct(ID, Barcode, score_norm) %>%
  transmute(
    plot_group = "Full library",
    point_class = "c-2 Arg",
    ID,
    Barcode,
    score_norm
  )

overlay_points <- bind_rows(
  early_stop_points,
  sy_points,
  cminus2_arg_points
) %>%
  mutate(
    point_class = factor(
      point_class,
      levels = c("Early STOP", "SY", "c-2 Arg")
    )
  )

# ---- 3. Sanity check ----

overlay_points %>%
  group_by(point_class) %>%
  summarise(
    n_points = n(),
    n_variants = n_distinct(ID),
    n_barcodes = n_distinct(Barcode),
    mean_score_norm = mean(score_norm, na.rm = TRUE),
    median_score_norm = median(score_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = Inf)

# ---- 4. Plot ----

p_full_library_violin_cminus2_arg <- ggplot(
  library_violin_df,
  aes(x = plot_group, y = score_norm)
) +
  geom_violin(
    fill = "grey88",
    colour = "grey45",
    scale = "width",
    trim = TRUE,
    width = 0.75,
    na.rm = TRUE
  ) +
  ggbeeswarm::geom_quasirandom(
    data = overlay_points,
    aes(colour = point_class),
    width = 0.18,
    size = 1.5,
    alpha = 0.8,
    na.rm = TRUE
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 3,
    colour = "black",
    na.rm = TRUE
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "red"
  ) +
  scale_colour_manual(
    values = c(
      "Early STOP" = "blue",
      "SY" = "grey",
      "c-2 Arg" = "darkgreen"
    )
  ) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Normalised surface-expression score",
    colour = "Overlay",
    title = "c-2 Arg variants within the full library score distribution",
    subtitle = "Violin = full filtered library; dots = Early STOP, SY, and c-2 Arg"
  )

p_full_library_violin_cminus2_arg


# ============================================================
# Full-library violin repeated for each c-2 residue overlay
# Violin = full filtered library
# Dots = Early STOP, SY, and c-2 residue-specific variants
# ============================================================

library(tidyverse)
library(ggbeeswarm)
library(patchwork)

residue_levels_3aa <- c(
  "His", "Lys", "Arg",
  "Asp", "Glu",
  "Asn", "Gln",
  "Pro", "Gly",
  "Ser", "Thr",
  "Cys", "Met",
  "Ala", "Ile", "Val",
  "Phe", "Trp", "Tyr"
)

aa1_to_aa3 <- c(
  H = "His", K = "Lys", R = "Arg",
  D = "Asp", E = "Glu",
  N = "Asn", Q = "Gln",
  P = "Pro", G = "Gly",
  S = "Ser", T = "Thr",
  C = "Cys", M = "Met",
  A = "Ala", I = "Ile", L = "Leu", V = "Val",
  F = "Phe", W = "Trp", Y = "Tyr",
  "*" = "Stop"
)

library_violin_df <- score_table_norm_filtered %>%
  mutate(plot_group = "Full library")

control_points <- score_table_norm_filtered %>%
  filter(variant_class %in% c("Early STOP", "SY")) %>%
  transmute(
    plot_group = "Full library",
    point_class = variant_class,
    ID,
    Barcode,
    score_norm
  )

cminus2_residue_points <- core_collapsed_scores %>%
  filter(core_pos == -2) %>%
  mutate(
    residue_3aa = unname(aa1_to_aa3[residue])
  ) %>%
  filter(residue_3aa %in% residue_levels_3aa) %>%
  distinct(residue_3aa, ID, Barcode, score_norm) %>%
  transmute(
    plot_group = "Full library",
    residue_3aa = factor(residue_3aa, levels = residue_levels_3aa),
    point_class = paste0("c-2 ", residue_3aa),
    ID,
    Barcode,
    score_norm
  )

overlay_points_all <- bind_rows(
  control_points %>%
    crossing(residue_3aa = factor(residue_levels_3aa, levels = residue_levels_3aa)),
  cminus2_residue_points
) %>%
  mutate(
    point_class_grouped = case_when(
      point_class == "Early STOP" ~ "Early STOP",
      point_class == "SY" ~ "SY",
      TRUE ~ "c-2 residue"
    ),
    point_class_grouped = factor(
      point_class_grouped,
      levels = c("Early STOP", "SY", "c-2 residue")
    )
  )

overlay_points_all %>%
  group_by(residue_3aa, point_class_grouped) %>%
  summarise(
    n_points = n(),
    n_variants = n_distinct(ID),
    n_barcodes = n_distinct(Barcode),
    mean_score_norm = mean(score_norm, na.rm = TRUE),
    median_score_norm = median(score_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = Inf)

p_full_library_violin_cminus2_all_residues <- ggplot(
  library_violin_df %>%
    crossing(residue_3aa = factor(residue_levels_3aa, levels = residue_levels_3aa)),
  aes(x = plot_group, y = score_norm)
) +
  geom_violin(
    fill = "grey88",
    colour = "grey45",
    scale = "width",
    trim = TRUE,
    width = 0.75,
    na.rm = TRUE
  ) +
  ggbeeswarm::geom_quasirandom(
    data = overlay_points_all,
    aes(colour = point_class_grouped),
    width = 0.18,
    size = 1.2,
    alpha = 0.75,
    na.rm = TRUE
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 2.4,
    colour = "black",
    na.rm = TRUE
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "red"
  ) +
  facet_wrap(~ residue_3aa, nrow = 1) +
  scale_colour_manual(
    values = c(
      "Early STOP" = "blue",
      "SY" = "grey35",
      "c-2 residue" = "magenta"
    )
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 9),
    legend.position = "right"
  ) +
  labs(
    x = NULL,
    y = "Normalised surface-expression score",
    colour = "Overlay",
    title = "c-2 residue variants within the full library score distribution",
    subtitle = "Each panel: violin = full filtered library; dots = Early STOP, SY, and the indicated c-2 residue"
  )

p_full_library_violin_cminus2_all_residues




# ============================================================
# Full-library violin repeated for c-2 and c-1 residue overlays
# Violin = full filtered library
# Dots = Early STOP, SY, and position/residue-specific variants
# WT residues excluded:
#   c-2 = Leu
#   c-1 = Thr
# ============================================================

library(tidyverse)
library(ggbeeswarm)
library(patchwork)

residue_levels_3aa_all <- c(
  "His", "Lys", "Arg",
  "Asp", "Glu",
  "Asn", "Gln",
  "Pro", "Gly",
  "Ser", "Thr",
  "Cys", "Met",
  "Ala", "Ile", "Leu", "Val",
  "Phe", "Trp", "Tyr"
)

aa1_to_aa3 <- c(
  H = "His", K = "Lys", R = "Arg",
  D = "Asp", E = "Glu",
  N = "Asn", Q = "Gln",
  P = "Pro", G = "Gly",
  S = "Ser", T = "Thr",
  C = "Cys", M = "Met",
  A = "Ala", I = "Ile", L = "Leu", V = "Val",
  F = "Phe", W = "Trp", Y = "Tyr",
  "*" = "Stop"
)

position_specs <- tribble(
  ~core_pos, ~position_label, ~wt_residue_3aa, ~plot_all_residues,
  -3L,       "c-3",           "Trp",           TRUE,
  -2L,       "c-2",           "Leu",           FALSE,
  -1L,       "c-1",           "Thr",           FALSE
) %>%
  mutate(
    panel_row = factor(position_label, levels = c("c-3", "c-2", "c-1"))
  )

panel_grid <- position_specs %>%
  group_by(core_pos, position_label, wt_residue_3aa, plot_all_residues, panel_row) %>%
  summarise(
    residue_3aa = list(
      if (plot_all_residues) {
        residue_levels_3aa_all
      } else {
        setdiff(residue_levels_3aa_all, wt_residue_3aa)
      }
    ),
    .groups = "drop"
  ) %>%
  unnest(residue_3aa) %>%
  mutate(
    residue_3aa = factor(residue_3aa, levels = residue_levels_3aa_all)
  )



library_violin_df <- score_table_norm_filtered %>%
  mutate(plot_group = "Full library") %>%
  crossing(panel_grid)

control_points <- score_table_norm_filtered %>%
  filter(variant_class %in% c("Early STOP", "SY")) %>%
  transmute(
    plot_group = "Full library",
    point_class = variant_class,
    ID,
    Barcode,
    score_norm
  ) %>%
  crossing(panel_grid)

core_residue_points <- core_collapsed_scores %>%
  inner_join(position_specs, by = "core_pos") %>%
  mutate(
    residue_3aa = unname(aa1_to_aa3[residue])
  ) %>%
  filter(
    !is.na(residue_3aa),
    residue_3aa %in% residue_levels_3aa_all,
    plot_all_residues | residue_3aa != wt_residue_3aa
  ) %>%
  distinct(
    core_pos, position_label, wt_residue_3aa, panel_row,
    residue_3aa, ID, Barcode, score_norm
  ) %>%
  mutate(
    residue_3aa = factor(residue_3aa, levels = residue_levels_3aa_all)
  ) %>%
  transmute(
    plot_group = "Full library",
    core_pos,
    position_label,
    wt_residue_3aa,
    panel_row,
    residue_3aa,
    point_class = paste0(position_label, " ", residue_3aa),
    ID,
    Barcode,
    score_norm
  )

overlay_points_all <- bind_rows(
  control_points,
  core_residue_points
) %>%
  mutate(
    point_class_grouped = case_when(
      point_class == "Early STOP" ~ "Early STOP",
      point_class == "SY" ~ "SY",
      TRUE ~ "Position residue"
    ),
    point_class_grouped = factor(
      point_class_grouped,
      levels = c("Early STOP", "SY", "Position residue")
    )
  )

overlay_points_all %>%
  group_by(position_label, residue_3aa, point_class_grouped) %>%
  summarise(
    n_points = n(),
    n_variants = n_distinct(ID),
    n_barcodes = n_distinct(Barcode),
    mean_score_norm = mean(score_norm, na.rm = TRUE),
    median_score_norm = median(score_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = Inf)

p_full_library_violin_cminus2_cminus1 <- ggplot(
  library_violin_df,
  aes(x = plot_group, y = score_norm)
) +
  geom_violin(
    fill = "grey88",
    colour = "grey45",
    scale = "width",
    trim = TRUE,
    width = 0.75,
    na.rm = TRUE
  ) +
  ggbeeswarm::geom_quasirandom(
    data = overlay_points_all,
    aes(colour = point_class_grouped),
    width = 0.18,
    size = 1.1,
    alpha = 0.75,
    na.rm = TRUE
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 2.2,
    colour = "black",
    na.rm = TRUE
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "red"
  ) +
  facet_grid(
    rows = vars(panel_row),
    cols = vars(residue_3aa),
    scales = "fixed",
    drop = TRUE
  ) +
  scale_colour_manual(
    values = c(
      "Early STOP" = "blue",
      "SY" = "grey35",
      "Position residue" = "magenta"
    )
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text.x = element_text(size = 8),
    strip.text.y = element_text(size = 10, angle = 0),
    legend.position = "right"
  ) +
  labs(
    x = NULL,
    y = "Normalised surface-expression score",
    colour = "Overlay",
    title = "c-3, c-2 and c-1 residue variants within the full library score distribution",
    subtitle = "Each panel: violin = full filtered library; dots = Early STOP, SY, and the indicated position/residue"
  )

p_full_library_violin_cminus2_cminus1
