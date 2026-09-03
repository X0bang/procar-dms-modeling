# ============================================================
# 15. limma-voom model on merged surface bins (granular features)
# ============================================================

# ----------------------------
# Build feature-level mapping
# ----------------------------

feature_map <- surface_merged_counts %>%
  mutate(
    protein_variant = str_trim(str_remove(ID, "\\|.*$")),
    dna_variant = str_trim(str_remove(ID, "^.*\\|")),
    feature_id = paste(ID, Barcode, sep = "___")
  ) %>%
  select(feature_id, ID, Barcode, protein_variant, dna_variant)

count_mat <- surface_merged_counts %>%
  mutate(feature_id = paste(ID, Barcode, sep = "___")) %>%
  select(-ID, -Barcode) %>%
  column_to_rownames("feature_id") %>%
  as.matrix()

keep <- rowSums(count_mat) >= min_total_count
count_mat_filt <- count_mat[keep, ]

feature_map_filt <- feature_map %>%
  filter(feature_id %in% rownames(count_mat_filt))

y <- DGEList(counts = count_mat_filt)
y <- calcNormFactors(y)

# ----------------------------
# Sample metadata
# ----------------------------

sample_meta <- tibble(sample = colnames(count_mat_filt)) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2],
    population = factor(population, levels = c("LowNeg", "Mid", "High", "Unstained")),
    bio_rep = factor(bio_rep)
  )

design <- model.matrix(~ 0 + population + bio_rep, data = sample_meta)
colnames(design) <- make.names(colnames(design))

# ----------------------------
# voom + limma
# ----------------------------

v <- voom(y, design, plot = TRUE)

fit <- lmFit(v, design)

contrast_matrix <- makeContrasts(
  High_vs_Mid    = populationHigh - populationMid,
  High_vs_LowNeg = populationHigh - populationLowNeg,
  Mid_vs_LowNeg  = populationMid - populationLowNeg,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# ----------------------------
# Granular results
# ----------------------------

high_vs_mid_granular <- topTable(fit2, coef = "High_vs_Mid", number = Inf) %>%
  rownames_to_column("feature_id") %>%
  left_join(feature_map_filt, by = "feature_id")

write_csv(high_vs_mid_granular, "limma_voom_High_vs_Mid_granular.csv")

# ============================================================
# 16. Protein-level meta-analysis (uses DNA-level variance)
# ============================================================

protein_meta_high_vs_mid <- high_vs_mid_granular %>%
  mutate(
    se_logFC = abs(logFC / t),
    weight = 1 / (se_logFC^2)
  ) %>%
  filter(is.finite(weight), weight > 0) %>%
  group_by(protein_variant) %>%
  summarise(
    meta_logFC = sum(weight * logFC) / sum(weight),
    meta_se = sqrt(1 / sum(weight)),
    meta_t = meta_logFC / meta_se,
    n_dna_variants = n_distinct(dna_variant),
    n_barcodes = n_distinct(Barcode),
    dna_logFC_sd = sd(logFC, na.rm = TRUE),
    Q = sum(weight * (logFC - meta_logFC)^2),
    df_Q = n() - 1,
    heterogeneity_p = if_else(df_Q > 0, pchisq(Q, df = df_Q, lower.tail = FALSE), NA_real_),
    I2 = if_else(df_Q > 0, pmax(0, (Q - df_Q) / Q), NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    df = n_dna_variants - 1,
    df_for_pt = if_else(df > 0, df, NA_real_),
    p_value = 2 * pt(-abs(meta_t), df = df_for_pt),
    adj_p_value = p.adjust(p_value, method = "BH"),
    has_replication = n_dna_variants > 1
  ) %>%
  select(-df_for_pt)


write_csv(protein_meta_high_vs_mid, "limma_voom_High_vs_Mid_protein_meta.csv")

# ============================================================
# 17. Volcano plot (protein-level, interactive)
# ============================================================

library(plotly)

volcano_df <- protein_meta_high_vs_mid %>%
  left_join(
    score_table_norm %>%
      mutate(protein_variant = str_trim(str_remove(ID, "\\|.*$"))) %>%
      group_by(protein_variant) %>%
      summarise(
        score_norm = mean(score_norm, na.rm = TRUE),
        variant_class = first(variant_class),
        .groups = "drop"
      ),
    by = "protein_variant"
  ) %>%
  mutate(
    neg_log10_p = -log10(p_value),
    label = paste0(
      "Protein: ", protein_variant,
      "<br>logFC: ", round(meta_logFC, 3),
      "<br>P: ", signif(p_value, 3),
      "<br>FDR: ", signif(adj_p_value, 3),
      "<br>Score: ", round(score_norm, 3),
      "<br>DNA variants: ", n_dna_variants,
      "<br>I2: ", round(I2, 2)
    )
  )

p_volcano <- ggplot(
  volcano_df,
  aes(
    x = meta_logFC,
    y = neg_log10_p,
    colour = score_norm,
    text = label
  )
) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_colour_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.75, 1.24),
    oob = scales::squish
  ) +
  theme_bw() +
  labs(
    x = "logFC High vs Mid (protein-level)",
    y = "-log10(P value)",
    title = "Protein-level volcano plot (meta-analysed)",
    subtitle = "Combines DNA-level measurements; coloured by surface score"
  )

ggplotly(p_volcano, tooltip = "text")
