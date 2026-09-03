#install.packages("plotly")

# ----------------------------
# limma-voom model on merged surface bins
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

high_vs_mid <- topTable(fit2, coef = "High_vs_Mid", number = Inf) %>%
  rownames_to_column("ID") %>%
  left_join(surface_merged_counts %>% select(ID, Barcode), by = "ID")

write_csv(high_vs_mid, "limma_voom_High_vs_Mid.csv")

# ============================================================
# Volcano plot: High vs Mid with hoverable variant labels
# ============================================================

library(tidyverse)
library(plotly)

# high_vs_mid should be your topTable output from limma/voom
# Expected columns: ID, logFC, P.Value, adj.P.Val

volcano_df <- high_vs_mid %>%
  left_join(score_table_norm %>% select(ID, Barcode, score_norm, variant_class), by = "ID") %>%
  mutate(
    neg_log10_p = -log10(P.Value),
    label = paste0(
      "ID: ", ID,
      "<br>logFC High vs Mid: ", round(logFC, 3),
      "<br>P: ", signif(P.Value, 3),
      "<br>FDR: ", signif(adj.P.Val, 3),
      "<br>Score: ", round(score_norm, 3),
      "<br>Class: ", variant_class
    ),
    sig_class = case_when(
      adj.P.Val < 0.05 & logFC > 0 ~ "High-enriched",
      adj.P.Val < 0.05 & logFC < 0 ~ "Mid-enriched",
      TRUE ~ "Not significant"
    )
  )

p_volcano <- ggplot(
  volcano_df,
  aes(
    x = logFC,
    y = neg_log10_p,
    colour = score_norm,
    text = label
  )
) +
  geom_point(alpha = 0.65, size = 1.2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_bw() +
  labs(
    x = "logFC High vs Mid",
    y = "-log10(P value)",
    colour = NULL,
    title = "High vs Mid enrichment volcano plot"
  )

ggplotly(p_volcano, tooltip = "text")
