# ============================================================
# limma-voom model on protein-collapsed merged surface bins
# ============================================================

library(tidyverse)
library(edgeR)
library(limma)
library(plotly)

# ----------------------------
# Collapse DNA/barcode features to protein variant first
# ----------------------------

surface_protein_counts <- surface_merged_counts %>%
  mutate(
    protein_variant = str_trim(str_remove(ID, "\\|.*$"))
  ) %>%
  group_by(protein_variant) %>%
  summarise(
    across(
      starts_with("ProCAR2_"),
      ~ sum(.x, na.rm = TRUE)
    ),
    n_features = n(),
    n_barcodes = n_distinct(Barcode),
    .groups = "drop"
  )

# ----------------------------
# Build protein-level count matrix
# ----------------------------

count_mat_protein <- surface_protein_counts %>%
  select(starts_with("ProCAR2_")) %>%
  as.matrix()

rownames(count_mat_protein) <- surface_protein_counts$protein_variant

keep_protein <- rowSums(count_mat_protein) >= min_total_count
count_mat_protein_filt <- count_mat_protein[keep_protein, ]

surface_protein_counts_filt <- surface_protein_counts %>%
  filter(protein_variant %in% rownames(count_mat_protein_filt))

y_protein <- DGEList(counts = count_mat_protein_filt)
y_protein <- calcNormFactors(y_protein)

# ----------------------------
# Sample metadata
# ----------------------------

sample_meta_protein <- tibble(sample = colnames(count_mat_protein_filt)) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2],
    population = factor(population, levels = c("LowNeg", "Mid", "High", "Unstained")),
    bio_rep = factor(bio_rep)
  )

design_protein <- model.matrix(~ 0 + population + bio_rep, data = sample_meta_protein)
colnames(design_protein) <- make.names(colnames(design_protein))

# ----------------------------
# voom + limma
# ----------------------------

v_protein <- voom(y_protein, design_protein, plot = TRUE)

fit_protein <- lmFit(v_protein, design_protein)

contrast_matrix_protein <- makeContrasts(
  High_vs_Mid    = populationHigh - populationMid,
  High_vs_LowNeg = populationHigh - populationLowNeg,
  Mid_vs_LowNeg  = populationMid - populationLowNeg,
  levels = design_protein
)

fit2_protein <- contrasts.fit(fit_protein, contrast_matrix_protein)
fit2_protein <- eBayes(fit2_protein)

# ----------------------------
# Extract High vs Mid result
# ----------------------------

high_vs_mid_protein <- topTable(
  fit2_protein,
  coef = "High_vs_Mid",
  number = Inf
) %>%
  rownames_to_column("protein_variant") %>%
  left_join(
    surface_protein_counts_filt %>%
      select(protein_variant, n_features, n_barcodes),
    by = "protein_variant"
  )

write_csv(high_vs_mid_protein, "limma_voom_High_vs_Mid_protein_collapsed.csv")

# ============================================================
# Volcano plot: protein-collapsed High vs Mid
# ============================================================

protein_score_table_norm <- score_table_norm %>%
  mutate(
    protein_variant = str_trim(str_remove(ID, "\\|.*$"))
  ) %>%
  group_by(protein_variant) %>%
  summarise(
    score_norm = mean(score_norm, na.rm = TRUE),
    variant_class = case_when(
      any(variant_class == "Early STOP") ~ "Early STOP",
      any(variant_class == "SY") ~ "SY",
      TRUE ~ "Other"
    ),
    .groups = "drop"
  )

volcano_df_protein <- high_vs_mid_protein %>%
  left_join(protein_score_table_norm, by = "protein_variant") %>%
  mutate(
    neg_log10_p = -log10(P.Value),
    label = paste0(
      "Protein variant: ", protein_variant,
      "<br>logFC High vs Mid: ", round(logFC, 3),
      "<br>P: ", signif(P.Value, 3),
      "<br>FDR: ", signif(adj.P.Val, 3),
      "<br>Score: ", round(score_norm, 3),
      "<br>Class: ", variant_class,
      "<br>Features collapsed: ", n_features,
      "<br>Barcodes collapsed: ", n_barcodes
    ),
    sig_class = case_when(
      adj.P.Val < 0.05 & logFC > 0 ~ "High-enriched",
      adj.P.Val < 0.05 & logFC < 0 ~ "Mid-enriched",
      TRUE ~ "Not significant"
    )
  )

p_volcano_protein <- ggplot(
  volcano_df_protein,
  aes(
    x = logFC,
    y = neg_log10_p,
    colour = score_norm,
    text = label
  )
) +
  geom_point(alpha = 0.7, size = 1.4) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_colour_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.75, 1.25),
    oob = scales::squish,
    na.value = "grey70",
    name = "Surface\nscore"
  ) +
  theme_bw() +
  labs(
    x = "logFC High vs Mid",
    y = "-log10(P value)",
    title = "High vs Mid enrichment volcano plot",
    subtitle = "Protein-collapsed counts; points coloured by normalised surface score"
  )

ggplotly(p_volcano_protein, tooltip = "text")


# ============================================================
# Volcano plot using FDR
# ============================================================

volcano_df_protein <- high_vs_mid_protein %>%
  left_join(protein_score_table_norm, by = "protein_variant") %>%
  mutate(
    neg_log10_fdr = -log10(pmax(adj.P.Val, 1e-300)),  # avoid Inf
    label = paste0(
      "Protein variant: ", protein_variant,
      "<br>logFC: ", round(logFC, 3),
      "<br>FDR: ", signif(adj.P.Val, 3),
      "<br>Score: ", round(score_norm, 3),
      "<br>Features: ", n_features
    )
  )

p_volcano_fdr <- ggplot(
  volcano_df_protein,
  aes(
    x = logFC,
    y = neg_log10_fdr,
    colour = score_norm,
    text = label
  )
) +
  geom_point(alpha = 0.7, size = 1.4) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
  scale_colour_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.75, 1.25),
    oob = scales::squish,
    name = "Surface\nscore"
  ) +
  theme_bw() +
  labs(
    x = "logFC High vs Mid",
    y = "-log10(FDR)",
    title = "High vs Mid enrichment (FDR volcano)",
    subtitle = "Protein-collapsed counts; coloured by surface score"
  )

ggplotly(p_volcano_fdr, tooltip = "text")
