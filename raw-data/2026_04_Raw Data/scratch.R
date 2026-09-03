library(tidyverse)

# ----------------------------
# Load count table
# ----------------------------

# ----------------------------
# Make long table and total counts per sample
# ----------------------------

counts <- read_csv("barcode_count_table.csv", show_col_types = FALSE)

sample_counts <- counts %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  group_by(sample) %>%
  summarise(
    total_counts = sum(count),
    n_barcodes_detected = sum(count > 0),
    .groups = "drop"
  )



# ----------------------------
# Define plotting order / groups
# ----------------------------
sample_layout <- tribble(
  ~sample, ~plot_group, ~plot_order,
  
  "ProCAR2_A_1_A_final", "Biological Replicate 1 Surface", 1,
  "ProCAR2_A_1_B_final", "Biological Replicate 1 Surface", 2,
  "ProCAR2_A_1_C_final", "Biological Replicate 1 Surface", 3,
  "ProCAR2_B_1_A_final", "Biological Replicate 1 Surface", 4,
  "ProCAR2_B_1_B_final", "Biological Replicate 1 Surface", 5,
  "ProCAR2_B_1_C_final", "Biological Replicate 1 Surface", 6,
  "ProCAR2_C_1_A_final", "Biological Replicate 1 Surface", 7,
  "ProCAR2_C_1_B_final", "Biological Replicate 1 Surface", 8,
  "ProCAR2_C_1_C_final", "Biological Replicate 1 Surface", 9,
  "ProCAR2_D_1_A_final", "Biological Replicate 1 Surface", 10,
  "ProCAR2_D_1_B_final", "Biological Replicate 1 Surface", 11,
  "ProCAR2_D_1_C_final", "Biological Replicate 1 Surface", 12,
  "ProCAR2_US_1_A_final", "Biological Replicate 1 Surface", 13,
  "ProCAR2_US_1_B_final", "Biological Replicate 1 Surface", 14,
  "ProCAR2_US_1_C_final", "Biological Replicate 1 Surface", 15,
  
  "ProCAR2_A_2_A_final", "Biological Replicate 2 Surface", 1,
  "ProCAR2_A_2_B_final", "Biological Replicate 2 Surface", 2,
  "ProCAR2_A_2_C_final", "Biological Replicate 2 Surface", 3,
  "ProCAR2_B_2_A_final", "Biological Replicate 2 Surface", 4,
  "ProCAR2_B_2_B_final", "Biological Replicate 2 Surface", 5,
  "ProCAR2_B_2_C_final", "Biological Replicate 2 Surface", 6,
  "ProCAR2_C_2_A_final", "Biological Replicate 2 Surface", 7,
  "ProCAR2_C_2_B_final", "Biological Replicate 2 Surface", 8,
  "ProCAR2_C_2_C_final", "Biological Replicate 2 Surface", 9,
  "ProCAR2_D_2_A_final", "Biological Replicate 2 Surface", 10,
  "ProCAR2_D_2_B_final", "Biological Replicate 2 Surface", 11,
  "ProCAR2_D_2_C_final", "Biological Replicate 2 Surface", 12,
  "ProCAR2_US_2_A_final", "Biological Replicate 2 Surface", 13,
  "ProCAR2_US_2_B_final", "Biological Replicate 2 Surface", 14,
  "ProCAR2_US_2_C_final", "Biological Replicate 2 Surface", 15,
  
  "ProCAR2_A_3_A_final", "Biological Replicate 3 Surface", 1,
  "ProCAR2_A_3_B_final", "Biological Replicate 3 Surface", 2,
  "ProCAR2_A_3_C_final", "Biological Replicate 3 Surface", 3,
  "ProCAR2_B_3_A_final", "Biological Replicate 3 Surface", 4,
  "ProCAR2_B_3_B_final", "Biological Replicate 3 Surface", 5,
  "ProCAR2_B_3_C_final", "Biological Replicate 3 Surface", 6,
  "ProCAR2_C_3_A_final", "Biological Replicate 3 Surface", 7,
  "ProCAR2_C_3_B_final", "Biological Replicate 3 Surface", 8,
  "ProCAR2_C_3_C_final", "Biological Replicate 3 Surface", 9,
  "ProCAR2_D_3_A_final", "Biological Replicate 3 Surface", 10,
  "ProCAR2_D_3_B_final", "Biological Replicate 3 Surface", 11,
  "ProCAR2_D_3_C_final", "Biological Replicate 3 Surface", 12,
  "ProCAR2_US_3_A_final", "Biological Replicate 3 Surface", 13,
  "ProCAR2_US_3_B_final", "Biological Replicate 3 Surface", 14,
  "ProCAR2_US_3_C_final", "Biological Replicate 3 Surface", 15,
  
  "ProCAR2_High_4_A_final", "Biological Replicate 4 Degran", 1,
  "ProCAR2_High_4_B_final", "Biological Replicate 4 Degran", 2,
  "ProCAR2_High_4_C_final", "Biological Replicate 4 Degran", 3,
  "ProCAR2_Low_4_A_final", "Biological Replicate 4 Degran", 4,
  "ProCAR2_Low_4_B_final", "Biological Replicate 4 Degran", 5,
  "ProCAR2_Low_4_C_final", "Biological Replicate 4 Degran", 6,
  "ProCAR2_Mid_4_A_final", "Biological Replicate 4 Degran", 7,
  "ProCAR2_Mid_4_B_final", "Biological Replicate 4 Degran", 8,
  "ProCAR2_Mid_4_C_final", "Biological Replicate 4 Degran", 9,
  "ProCAR2_US_4_A_final", "Biological Replicate 4 Degran", 10,
  "ProCAR2_US_4_B_final", "Biological Replicate 4 Degran", 11,
  "ProCAR2_US_4_C_final", "Biological Replicate 4 Degran", 12,
  
  "ProCAR2_DMS149_A_final", "Library and Negative", 1,
  "ProCAR2_DMS149_B_final", "Library and Negative", 2,
  "ProCAR2_DMS149_C_final", "Library and Negative", 3,
  "ProCAR2-Neg_A_final", "Library and Negative", 4,
  "ProCAR2-Neg_B_final", "Library and Negative", 5,
  "ProCAR2-Neg_C_final", "Library and Negative", 6
)

# ----------------------------
# Join and plot
# ----------------------------
plot_df <- sample_counts %>%
  left_join(sample_layout, by = "sample") %>%
  mutate(
    plot_group = factor(
      plot_group,
      levels = c(
        "Biological Replicate 1 Surface",
        "Biological Replicate 2 Surface",
        "Biological Replicate 3 Surface",
        "Biological Replicate 4 Degran",
        "Library and Negative"
      )
    ),
    sample = fct_reorder(sample, plot_order)
  )

p1 <- ggplot(plot_df, aes(x = sample, y = total_counts)) +
  geom_col() +
  facet_wrap(~ plot_group, scales = "free_x", nrow = 1) +
  scale_y_log10(labels = scales::comma) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    x = NULL,
    y = "Total matched barcode counts",
    title = "Total barcode counts per FASTQ"
  )

long <- counts %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    sample_clean = str_remove(sample, "_final$"),

    # Extract components
    pop = str_match(sample_clean, "^ProCAR2_([A-Z]+)_")[,2],
    bio = str_match(sample_clean, "^ProCAR2_[A-Z]+_([0-9]+)_")[,2],
    seq = str_match(sample_clean, "_([A-C])$")[,2],
    
    # Drop controls for this analysis
    valid = str_detect(sample_clean, "^ProCAR2_(A|B|C|D|US)_[1-4]_[A-C]$")
  ) %>%
  filter(valid)

long <- long %>%
  mutate(condition = paste(pop, bio, sep = "_"))
long <- long %>%
  filter(bio_rep %in% c("1","2","3"))



wide <- long %>%
  select(Barcode, condition, seq, count) %>%
  pivot_wider(names_from = seq, values_from = count, values_fill = 0)

cor_df <- wide %>%
  group_by(condition) %>%
  summarise(
    cor_AB = cor(log10(A + 1), log10(B + 1)),
    cor_AC = cor(log10(A + 1), log10(C + 1)),
    cor_BC = cor(log10(B + 1), log10(C + 1)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = starts_with("cor_"),
    names_to = "pair",
    values_to = "correlation"
  )

ggplot(cor_df, aes(x = condition, y = correlation, fill = pair)) +
  geom_col(position = "dodge") +
  coord_flip() +
  theme_bw() +
  labs(
    x = NULL,
    y = "Correlation (log10 counts)",
    title = "Sequencing replicate concordance (A/B/C)"
  )

example <- wide %>% filter(condition == "A_1")

ggplot(example, aes(x = log10(A + 1), y = log10(B + 1))) +
  geom_point(alpha = 0.3) +
  geom_abline(slope = 1, intercept = 0, colour = "red") +
  theme_bw() +
  labs(
    x = "Replicate A (log10)",
    y = "Replicate B (log10)",
    title = "A vs B concordance"
  )


library(tidyverse)
library(patchwork)

counts <- read_csv("barcode_count_table.csv", show_col_types = FALSE)

# ----------------------------
# Long format, excluding _wt
# ----------------------------
long <- counts %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    sample_clean = str_remove(sample, "_final$"),
    valid = str_detect(sample_clean, "^ProCAR2_(A|B|C|D|US)_[1-3]_[A-C]$") |
      str_detect(sample_clean, "^ProCAR2_(High|Mid|Low|US)_4_[A-C]$")
  ) %>%
  filter(valid) %>%
  mutate(
    population = case_when(
      str_detect(sample_clean, "^ProCAR2_A_") ~ "High",
      str_detect(sample_clean, "^ProCAR2_B_") ~ "Mid",
      str_detect(sample_clean, "^ProCAR2_C_") ~ "Low",
      str_detect(sample_clean, "^ProCAR2_D_") ~ "Neg",
      str_detect(sample_clean, "^ProCAR2_US_") ~ "Unstained",
      str_detect(sample_clean, "^ProCAR2_High_") ~ "High",
      str_detect(sample_clean, "^ProCAR2_Mid_") ~ "Mid",
      str_detect(sample_clean, "^ProCAR2_Low_") ~ "Low",
      TRUE ~ NA_character_
    ),
    bio_rep = str_match(sample_clean, "_([1-4])_")[,2],
    seq_rep = str_match(sample_clean, "_([A-C])$")[,2],
    assay = if_else(bio_rep == "4", "Degran", "Surface"),
    condition = paste0("BR", bio_rep, " ", assay, " - ", population)
  )

long <- long %>%
  filter(bio_rep %in% c("1","2","3"))
# ----------------------------
# Wide table: A/B/C counts per barcode per condition
# ----------------------------
wide <- long %>%
  select(ID, Barcode, assay, bio_rep, population, condition, seq_rep, count) %>%
  pivot_wider(
    names_from = seq_rep,
    values_from = count,
    values_fill = 0
  )

# ----------------------------
# Helper for pairwise scatter plots
# ----------------------------
plot_seq_pair <- function(df, xrep, yrep) {
  ggplot(df, aes(x = log10(.data[[xrep]] + 1), y = log10(.data[[yrep]] + 1))) +
    geom_point(alpha = 0.25, size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ condition, ncol = 4) +
    theme_bw() +
    labs(
      x = paste0("Seq rep ", xrep, " log10(count + 1)"),
      y = paste0("Seq rep ", yrep, " log10(count + 1)"),
      title = paste0("Barcode concordance: ", xrep, " vs ", yrep, " excluding _wt")
    )
}

p_AB <- plot_seq_pair(wide, "A", "B")
p_AC <- plot_seq_pair(wide, "A", "C")
p_BC <- plot_seq_pair(wide, "B", "C")

p_AB
p_AC
p_BC


library(tidyverse)

counts <- read_csv("barcode_count_table.csv", show_col_types = FALSE)

# ----------------------------
# Long format + parse sample info
# ----------------------------
long <- counts %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    sample_clean = str_remove(sample, "_final$"),
    
    # Identify structured samples only
    valid = str_detect(sample_clean, "^ProCAR2_(A|B|C|D|US)_[1-4]_[A-C]$") |
      str_detect(sample_clean, "^ProCAR2_(High|Mid|Low|US)_4_[A-C]$")
  ) %>%
  filter(valid) %>%
  mutate(
    # Population
    pop = case_when(
      str_detect(sample_clean, "^ProCAR2_A_") ~ "A",
      str_detect(sample_clean, "^ProCAR2_B_") ~ "B",
      str_detect(sample_clean, "^ProCAR2_C_") ~ "C",
      str_detect(sample_clean, "^ProCAR2_D_") ~ "D",
      str_detect(sample_clean, "^ProCAR2_US_") ~ "US",
      str_detect(sample_clean, "^ProCAR2_High_") ~ "High",
      str_detect(sample_clean, "^ProCAR2_Mid_") ~ "Mid",
      str_detect(sample_clean, "^ProCAR2_Low_") ~ "Low"
    ),
    
    bio = str_match(sample_clean, "_([1-4])_")[,2],
    
    # New combined sample name
    combined_sample = paste0("ProCAR2_", pop, "_", bio)
  )
long <- long %>%
  filter(bio_rep %in% c("1","2","3"))
# ----------------------------
# Sum across sequencing replicates
# ----------------------------
combined <- long %>%
  group_by(ID, Barcode, combined_sample) %>%
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = combined_sample,
    values_from = count,
    values_fill = 0
  )

# ----------------------------
# Save
# ----------------------------
write_csv(combined, "barcode_count_table_combined.csv")

colSums(combined[,-c(1,2)])

library(tidyverse)

# combined = barcode_count_table_combined.csv already loaded or created
combined <- read_csv("barcode_count_table_combined.csv", show_col_types = FALSE)

# Drop _wt so it doesn't dominate
long_bio <- combined %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    pop = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample, "_([1-4])$")[,2],
    population = recode(
      pop,
      A = "High",
      B = "Mid",
      C = "Low",
      D = "Neg",
      US = "Unstained",
      High = "High",
      Mid = "Mid",
      Low = "Low"
    )
  ) %>%
  filter(population %in% c("High", "Mid", "Low", "Neg", "Unstained"))

wide_bio <- long_bio %>%
  select(ID, Barcode, population, bio_rep, count) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

bio_cor_df <- wide_bio %>%
  group_by(population) %>%
  summarise(
    cor_1_2 = cor(log10(`1` + 1), log10(`2` + 1)),
    cor_1_3 = cor(log10(`1` + 1), log10(`3` + 1)),
    cor_2_3 = cor(log10(`2` + 1), log10(`3` + 1)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = starts_with("cor_"),
    names_to = "pair",
    values_to = "correlation"
  )

ggplot(bio_cor_df, aes(x = population, y = correlation, fill = pair)) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = NULL,
    y = "Pearson correlation of log10(count + 1)",
    title = "Biological replicate concordance by sorted population"
  )


plot_bio_pair <- function(df, xrep, yrep) {
  ggplot(df, aes(x = log10(.data[[xrep]] + 1), y = log10(.data[[yrep]] + 1))) +
    geom_point(alpha = 0.25, size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ population, ncol = 3) +
    theme_bw() +
    labs(
      x = paste0("Bio rep ", xrep, " log10(count + 1)"),
      y = paste0("Bio rep ", yrep, " log10(count + 1)"),
      title = paste0("Biological replicate concordance: ", xrep, " vs ", yrep, " excluding _wt")
    )
}

p_bio_12 <- plot_bio_pair(wide_bio, "1", "2")
p_bio_13 <- plot_bio_pair(wide_bio, "1", "3")
p_bio_23 <- plot_bio_pair(wide_bio, "2", "3")

p_bio_12
p_bio_13
p_bio_23

# ----------------------------
# Merge Low and Neg bins after sequencing replicate collapse
# ----------------------------

combined <- read_csv("barcode_count_table_combined.csv", show_col_types = FALSE)

combined_long <- combined %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    pop = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-4])$")[, 2],
    
    population = recode(
      pop,
      A = "High",
      B = "Mid",
      C = "Low",
      D = "Neg",
      US = "Unstained",
      High = "High",
      Mid = "Mid",
      Low = "Low"
    ),
    
    population_merged = case_when(
      population %in% c("Low", "Neg") ~ "LowNeg",
      TRUE ~ population
    ),
    
    merged_sample = paste0("ProCAR2_", population_merged, "_", bio_rep)
  )

# ----------------------------
# Sum raw counts for merged bins
# ----------------------------

merged_counts <- combined_long %>%
  group_by(ID, Barcode, merged_sample) %>%
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = merged_sample,
    values_from = count,
    values_fill = 0
  )

# ----------------------------
# Save merged count table
# ----------------------------

write_csv(merged_counts, "barcode_count_table_LowNeg_merged.csv")

# ----------------------------
# Check total counts after merging
# ----------------------------

merged_totals <- colSums(merged_counts[, -c(1, 2)])

merged_totals

# ----------------------------
# Biological replicate concordance after LowNeg merge
# ----------------------------

merged_long_bio <- merged_counts %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-4])$")[, 2]
  ) %>%
  filter(population %in% c("High", "Mid", "LowNeg", "Unstained"))

merged_wide_bio <- merged_long_bio %>%
  select(ID, Barcode, population, bio_rep, count) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

merged_bio_cor_df <- merged_wide_bio %>%
  filter(population != "Unstained") %>%
  group_by(population) %>%
  summarise(
    cor_1_2 = cor(log10(`1` + 1), log10(`2` + 1)),
    cor_1_3 = cor(log10(`1` + 1), log10(`3` + 1)),
    cor_2_3 = cor(log10(`2` + 1), log10(`3` + 1)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = starts_with("cor_"),
    names_to = "pair",
    values_to = "correlation"
  )

p_merged_bio_cor <- ggplot(
  merged_bio_cor_df,
  aes(x = population, y = correlation, fill = pair)
) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = NULL,
    y = "Pearson correlation of log10(count + 1)",
    title = "Biological replicate concordance after merging Low + Neg"
  )

p_merged_bio_cor

# ----------------------------
# Scatter plots after LowNeg merge
# ----------------------------

plot_merged_bio_pair <- function(df, xrep, yrep) {
  ggplot(df, aes(x = log10(.data[[xrep]] + 1), y = log10(.data[[yrep]] + 1))) +
    geom_point(alpha = 0.25, size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ population, ncol = 2) +
    theme_bw() +
    labs(
      x = paste0("Bio rep ", xrep, " log10(count + 1)"),
      y = paste0("Bio rep ", yrep, " log10(count + 1)"),
      title = paste0(
        "Biological replicate concordance after LowNeg merge: ",
        xrep, " vs ", yrep,
        " excluding _wt"
      )
    )
}

p_merged_bio_12 <- plot_merged_bio_pair(merged_wide_bio, "1", "2")
p_merged_bio_13 <- plot_merged_bio_pair(merged_wide_bio, "1", "3")
p_merged_bio_23 <- plot_merged_bio_pair(merged_wide_bio, "2", "3")

p_merged_bio_12
p_merged_bio_13
p_merged_bio_23

# ----------------------------
# BEFORE: biological replicate correlations (Low + Neg separate)
# ----------------------------

combined <- read_csv("barcode_count_table_combined.csv", show_col_types = FALSE)

before_long <- combined %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    pop = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample, "_([1-4])$")[,2],
    population = recode(
      pop,
      A = "High",
      B = "Mid",
      C = "Low",
      D = "Neg",
      US = "Unstained",
      High = "High",
      Mid = "Mid",
      Low = "Low"
    )
  ) %>%
  filter(population %in% c("High","Mid","Low","Neg","Unstained"))

before_wide <- before_long %>%
  select(ID, Barcode, population, bio_rep, count) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

before_cor <- before_wide %>%
  group_by(population) %>%
  summarise(
    cor_1_2 = cor(log10(`1` + 1), log10(`2` + 1)),
    cor_1_3 = cor(log10(`1` + 1), log10(`3` + 1)),
    cor_2_3 = cor(log10(`2` + 1), log10(`3` + 1)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = starts_with("cor_"),
    names_to = "pair",
    values_to = "correlation"
  ) %>%
  mutate(stage = "before_merge")

write_csv(before_cor, "bio_replicate_correlations_before_merge.csv")


# ----------------------------
# AFTER: biological replicate correlations (LowNeg merged)
# ----------------------------

after_long <- combined %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    pop = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample, "_([1-4])$")[,2],
    population = recode(
      pop,
      A = "High",
      B = "Mid",
      C = "Low",
      D = "Neg",
      US = "Unstained",
      High = "High",
      Mid = "Mid",
      Low = "Low"
    ),
    population_merged = case_when(
      population %in% c("Low","Neg") ~ "LowNeg",
      TRUE ~ population
    )
  ) %>%
  filter(population_merged %in% c("High","Mid","LowNeg","Unstained"))

after_wide <- after_long %>%
  group_by(ID, Barcode, population_merged, bio_rep) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

after_cor <- after_wide %>%
  group_by(population_merged) %>%
  summarise(
    cor_1_2 = cor(log10(`1` + 1), log10(`2` + 1)),
    cor_1_3 = cor(log10(`1` + 1), log10(`3` + 1)),
    cor_2_3 = cor(log10(`2` + 1), log10(`3` + 1)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = starts_with("cor_"),
    names_to = "pair",
    values_to = "correlation"
  ) %>%
  rename(population = population_merged) %>%
  mutate(stage = "after_merge")

write_csv(after_cor, "bio_replicate_correlations_after_merge.csv")


# ----------------------------
# COMBINED COMPARISON TABLE
# ----------------------------

cor_comparison <- bind_rows(before_cor, after_cor)

write_csv(cor_comparison, "bio_replicate_correlations_comparison.csv")

cor_comparison



library(edgeR)

count_mat <- merged_counts %>%
  select(-ID, -Barcode) %>%
  as.matrix()
keep <- rowSums(count_mat) >= 10
count_mat_filt <- count_mat[keep, ]

y <- DGEList(counts = count_mat_filt)
y <- calcNormFactors(y)
logCPM <- cpm(y, log = TRUE, prior.count = 1)


# ----------------------------
# Build logCPM dataframe
# ----------------------------
logCPM_df <- as.data.frame(logCPM) %>%
  rownames_to_column("ID") %>%
  left_join(merged_counts %>% select(ID, Barcode), by = "ID")

# ----------------------------
# Long format
# ----------------------------
log_long <- logCPM_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "logCPM"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample, "_([1-4])$")[,2]
  ) %>%
  filter(ID != "_wt")

# ----------------------------
# Wide for replicate comparison
# ----------------------------
log_wide <- log_long %>%
  select(ID, population, bio_rep, logCPM) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = logCPM
  )

# ----------------------------
# Plot 2 vs 3 (example)
# ----------------------------
ggplot(log_wide, aes(x = `2`, y = `3`)) +
  geom_point(alpha = 0.3, size = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~ population, ncol = 2) +
  theme_bw() +
  labs(
    x = "Bio rep 2 logCPM",
    y = "Bio rep 3 logCPM",
    title = "Biological replicate concordance (logCPM, TMM-normalised)"
  )

y$samples

library(tidyverse)

df <- y$samples %>%
  as.data.frame() %>%
  rownames_to_column("sample")

ggplot(df, aes(x = reorder(sample, norm.factors), y = norm.factors)) +
  geom_col(fill = "grey70") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
  coord_flip() +
  theme_bw() +
  labs(
    x = NULL,
    y = "TMM norm factor",
    title = "TMM normalisation factors by sample"
  )

nf <- y$samples$norm.factors
labs <- rownames(y$samples)

barplot(
  nf,
  names.arg = labs,
  las = 2,            # vertical labels
  cex.names = 0.7,    # shrink text a bit
  col = "grey70",
  border = NA,
  ylab = "TMM norm factor",
  main = "TMM normalisation factors"
)

abline(h = 1, col = "red", lty = 2)


# ----------------------------
# Calculate surface-expression scores from TMM-normalised logCPM
# Uses High, Mid and LowNeg bins
# LowNeg contributes to the denominator and pulls score down
# ----------------------------

library(tidyverse)
library(edgeR)

# ----------------------------
# Inputs
# ----------------------------

# merged_counts should already exist, but reload if needed
merged_counts <- read_csv("barcode_count_table_LowNeg_merged.csv", show_col_types = FALSE)

# Cell yields from the sort
# Replace these with replicate-specific cell yields if you have them
cell_yields <- tribble(
  ~population, ~cells_sorted,
  "High",       425000,
  "Mid",        456000,
  "LowNeg",     60000 + 75000
)

# ----------------------------
# TMM normalisation and logCPM
# ----------------------------

count_mat <- merged_counts %>%
  select(-ID, -Barcode) %>%
  as.matrix()

rownames(count_mat) <- merged_counts$ID

y <- DGEList(counts = count_mat)
y <- calcNormFactors(y)

logCPM <- cpm(y, log = TRUE, prior.count = 1)

# ----------------------------
# Convert logCPM to linear CPM
# ----------------------------

cpm_df <- as.data.frame(2^logCPM) %>%
  rownames_to_column("ID") %>%
  left_join(
    merged_counts %>% select(ID, Barcode),
    by = "ID"
  ) %>%
  relocate(ID, Barcode)

# ----------------------------
# Long format and parse sample names
# ----------------------------

score_long <- cpm_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "linear_cpm"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-4])$")[, 2]
  ) %>%
  filter(population %in% c("High", "Mid", "LowNeg")) %>%
  left_join(cell_yields, by = "population") %>%
  mutate(
    cell_adjusted_abundance = linear_cpm * cells_sorted,
    bin_value = case_when(
      population == "LowNeg" ~ 0,
      population == "Mid"    ~ 1,
      population == "High"   ~ 2
    )
  )

# ----------------------------
# Calculate per-barcode, per-biological-replicate scores
# ----------------------------

barcode_scores_by_rep <- score_long %>%
  group_by(ID, Barcode, bio_rep) %>%
  mutate(
    total_adjusted_abundance = sum(cell_adjusted_abundance),
    bin_fraction = cell_adjusted_abundance / total_adjusted_abundance
  ) %>%
  summarise(
    surface_score = sum(bin_fraction * bin_value),
    high_fraction = sum(bin_fraction[population == "High"]),
    mid_fraction = sum(bin_fraction[population == "Mid"]),
    lowneg_fraction = sum(bin_fraction[population == "LowNeg"]),
    total_adjusted_abundance = first(total_adjusted_abundance),
    .groups = "drop"
  )

# ----------------------------
# Summarise across biological replicates
# ----------------------------

barcode_scores_summary <- barcode_scores_by_rep %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_surface_score = mean(surface_score, na.rm = TRUE),
    sd_surface_score = sd(surface_score, na.rm = TRUE),
    mean_high_fraction = mean(high_fraction, na.rm = TRUE),
    mean_mid_fraction = mean(mid_fraction, na.rm = TRUE),
    mean_lowneg_fraction = mean(lowneg_fraction, na.rm = TRUE),
    mean_total_adjusted_abundance = mean(total_adjusted_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_surface_score)

# ----------------------------
# Save outputs
# ----------------------------

write_csv(barcode_scores_by_rep, "barcode_surface_scores_by_biorep.csv")
write_csv(barcode_scores_summary, "barcode_surface_scores_summary.csv")

# ----------------------------
# Quick plots
# ----------------------------

ggplot(barcode_scores_summary, aes(x = mean_surface_score)) +
  geom_histogram(bins = 60) +
  theme_bw() +
  labs(
    x = "Mean surface-expression score",
    y = "Number of barcodes",
    title = "Distribution of barcode surface-expression scores"
  )

ggplot(barcode_scores_summary, aes(x = mean_lowneg_fraction, y = mean_surface_score)) +
  geom_point(alpha = 0.3, size = 0.7) +
  theme_bw() +
  labs(
    x = "Mean LowNeg fraction",
    y = "Mean surface-expression score",
    title = "LowNeg enrichment versus surface-expression score"
  )


# ----------------------------
# Add variant classes
# ----------------------------

plot_df <- barcode_scores_summary %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "Stop") ~ "STOP",
      str_detect(ID, "_sy")  ~ "SY",
      TRUE ~ "Other"
    )
  )

# ----------------------------
# Plot with density overlays
# ----------------------------

ggplot(plot_df, aes(x = mean_lowneg_fraction, y = mean_surface_score)) +
  
  # Base cloud
  geom_point(alpha = 0.2, size = 0.6, colour = "grey60") +
  
  # STOP density (blue)
  stat_density_2d(
    data = filter(plot_df, variant_class == "STOP"),
    aes(colour = "STOP"),
    linewidth = 1
  ) +
  
  # _sy density (red)
  stat_density_2d(
    data = filter(plot_df, variant_class == "SY"),
    aes(colour = "SY"),
    linewidth = 1
  ) +
  
  scale_colour_manual(
    values = c(
      "STOP" = "blue",
      "SY"   = "red"
    ),
    name = "Variant class"
  ) +
  
  theme_bw() +
  labs(
    x = "Mean LowNeg fraction",
    y = "Mean surface-expression score",
    title = "LowNeg enrichment vs surface score with variant overlays"
  )

plot_df <- barcode_scores_summary %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "p\\.(Trp1|Leu2|Thr3).*Stop") ~ "Early STOP",
      str_detect(ID, "_sy") ~ "SY",
      TRUE ~ "Other"
    )
  )

ggplot(plot_df, aes(x = mean_lowneg_fraction, y = mean_surface_score)) +
  geom_point(alpha = 0.2, size = 0.6, colour = "grey60") +
  
  geom_point(
    data = filter(plot_df, variant_class == "Early STOP"),
    aes(colour = variant_class),
    alpha = 0.8,
    size = 1.2
  ) +
  
  geom_point(
    data = filter(plot_df, variant_class == "SY"),
    aes(colour = variant_class),
    alpha = 0.8,
    size = 1.2
  ) +
  
  scale_colour_manual(
    values = c(
      "Early STOP" = "blue",
      "SY" = "red"
    ),
    name = "Variant class"
  ) +
  theme_bw() +
  labs(
    x = "Mean LowNeg fraction",
    y = "Mean surface-expression score",
    title = "LowNeg enrichment versus surface-expression score"
  )


diagnostics <- barcode_scores_by_rep %>%
  left_join(
    merged_counts %>%
      pivot_longer(
        cols = -c(ID, Barcode),
        names_to = "sample",
        values_to = "raw_count"
      ) %>%
      mutate(
        population = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
        bio_rep = str_match(sample, "_([1-4])$")[,2]
      ),
    by = c("ID", "Barcode", "bio_rep")
  ) %>%
  group_by(ID, Barcode, bio_rep) %>%
  summarise(
    total_raw = sum(raw_count),
    high_raw  = sum(raw_count[population == "High"]),
    mid_raw   = sum(raw_count[population == "Mid"]),
    lowneg_raw = sum(raw_count[population == "LowNeg"]),
    .groups = "drop"
  )

diagnostics_summary <- diagnostics %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_total_raw = mean(total_raw),
    sd_total_raw   = sd(total_raw),
    mean_high_raw  = mean(high_raw),
    mean_mid_raw   = mean(mid_raw),
    mean_lowneg_raw = mean(lowneg_raw),
    .groups = "drop"
  )

plot_df <- barcode_scores_summary %>%
  left_join(diagnostics_summary, by = c("ID", "Barcode")) %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "p\\.(Trp1|Leu2|Thr3).*Stop") ~ "Early STOP",
      str_detect(ID, "_sy") ~ "SY",
      TRUE ~ "Other"
    )
  )

plot_df %>%
  group_by(variant_class) %>%
  summarise(
    median_counts = median(mean_total_raw, na.rm = TRUE),
    mean_counts   = mean(mean_total_raw, na.rm = TRUE)
  )

ggplot(plot_df, aes(x = log10(mean_total_raw + 1), y = mean_surface_score)) +
  geom_point(alpha = 0.2, colour = "grey60") +
  geom_point(
    data = filter(plot_df, variant_class == "Early STOP"),
    colour = "blue",
    alpha = 0.7
  ) +
  theme_bw() +
  labs(
    x = "log10 total counts",
    y = "surface score",
    title = "Score vs sequencing depth"
  )

ggplot(plot_df, aes(x = log10(mean_total_raw + 1), y = mean_lowneg_fraction)) +
  geom_point(alpha = 0.2, colour = "grey60") +
  geom_point(
    data = filter(plot_df, variant_class == "Early STOP"),
    colour = "blue",
    alpha = 0.7
  ) +
  theme_bw()

ggplot(plot_df, aes(x = mean_high_raw, y = mean_lowneg_raw)) +
  geom_point(alpha = 0.2) +
  geom_point(
    data = filter(plot_df, variant_class == "Early STOP"),
    colour = "blue"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  theme_bw()

early_stop_inspect <- plot_df %>%
  filter(variant_class == "Early STOP") %>%
  mutate(
    stop_subclass = case_when(
      str_detect(ID, "ins.*Stop") ~ "insertion_stop",
      str_detect(ID, "p\\.Trp1Stop") ~ "Trp1Stop",
      str_detect(ID, "p\\.Leu2Stop") ~ "Leu2Stop",
      str_detect(ID, "p\\.Thr3Stop") ~ "Thr3Stop",
      TRUE ~ "other_early_stop"
    )
  ) %>%
  arrange(desc(mean_surface_score)) %>%
  select(
    ID, Barcode, stop_subclass,
    mean_surface_score, sd_surface_score,
    mean_lowneg_fraction,
    mean_total_raw,
    mean_high_raw, mean_mid_raw, mean_lowneg_raw
  )

early_stop_inspect


early_stop_inspect %>%
  group_by(stop_subclass) %>%
  summarise(
    n = n(),
    median_score = median(mean_surface_score, na.rm = TRUE),
    median_lowneg_fraction = median(mean_lowneg_fraction, na.rm = TRUE),
    median_total_raw = median(mean_total_raw, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(plot_df, aes(x = mean_high_raw + 1, y = mean_lowneg_raw + 1)) +
  geom_point(alpha = 0.2, colour = "grey60") +
  geom_point(
    data = filter(plot_df, variant_class == "Early STOP"),
    colour = "blue"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  theme_bw() +
  labs(
    x = "Mean High raw count + 1",
    y = "Mean LowNeg raw count + 1"
  )



#### start again with filtering stops correctly ####

library(tidyverse)
library(edgeR)

# ----------------------------
# 1. LOAD DATA
# ----------------------------
counts <- read_csv("barcode_count_table.csv", show_col_types = FALSE)

# ----------------------------
# 2. PARSE SAMPLE STRUCTURE ONCE
# ----------------------------
long <- counts %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    sample_clean = str_remove(sample, "_final$"),
    
    pop = str_match(sample_clean, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample_clean, "_([1-4])_")[,2],
    seq_rep = str_match(sample_clean, "_([A-C])$")[,2],
    
    population = recode(
      pop,
      A = "High",
      B = "Mid",
      C = "Low",
      D = "Neg",
      US = "Unstained",
      High = "High",
      Mid = "Mid",
      Low = "Low"
    )
  ) %>%
  filter(!is.na(population))

# ----------------------------
# 3. COLLAPSE SEQUENCING REPLICATES
# ----------------------------
combined <- long %>%
  group_by(ID, Barcode, population, bio_rep) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  mutate(sample = paste0("ProCAR2_", population, "_", bio_rep)) %>%
  select(ID, Barcode, sample, count) %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0)

# ----------------------------
# 4. MERGE LOW + NEG
# ----------------------------
combined_long <- combined %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample, "_([1-4])$")[,2],
    
    population_merged = case_when(
      population %in% c("Low", "Neg") ~ "LowNeg",
      TRUE ~ population
    ),
    
    merged_sample = paste0("ProCAR2_", population_merged, "_", bio_rep)
  )

merged_counts <- combined_long %>%
  group_by(ID, Barcode, merged_sample) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  pivot_wider(names_from = merged_sample, values_from = count, values_fill = 0)

# ----------------------------
# 5. NORMALISATION (edgeR)
# ----------------------------
count_mat <- merged_counts %>%
  select(-ID, -Barcode) %>%
  as.matrix()

rownames(count_mat) <- merged_counts$ID

keep <- rowSums(count_mat) >= 10
count_mat <- count_mat[keep, ]

y <- DGEList(counts = count_mat)
y <- calcNormFactors(y)

logCPM <- cpm(y, log = TRUE, prior.count = 1)

# ----------------------------
# 6. SCORE CALCULATION
# ----------------------------

cell_yields <- tribble(
  ~population, ~cells_sorted,
  "High",   425000,
  "Mid",    456000,
  "LowNeg", 60000 + 75000
)

cpm_df <- as.data.frame(2^logCPM) %>%
  rownames_to_column("ID") %>%
  left_join(merged_counts %>% select(ID, Barcode), by = "ID")

score_long <- cpm_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "cpm"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[,2],
    bio_rep = str_match(sample, "_([1-4])$")[,2]
  ) %>%
  filter(population %in% c("High","Mid","LowNeg")) %>%
  left_join(cell_yields, by = "population") %>%
  mutate(
    abundance = cpm * cells_sorted,
    bin_value = case_when(
      population == "LowNeg" ~ 0,
      population == "Mid"    ~ 1,
      population == "High"   ~ 2
    )
  )

barcode_scores <- score_long %>%
  group_by(ID, Barcode, bio_rep) %>%
  summarise(
    total = sum(abundance),
    score = sum((abundance / total) * bin_value),
    lowneg_fraction = sum(abundance[population=="LowNeg"]) / total,
    .groups = "drop"
  )

barcode_summary <- barcode_scores %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_score = mean(score),
    sd_score = sd(score),
    mean_lowneg = mean(lowneg_fraction),
    .groups = "drop"
  )

# ----------------------------
# 7. VARIANT CLASSIFICATION (FIXED)
# ----------------------------
barcode_summary <- barcode_summary %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "p\\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop") ~ "Early STOP",
      str_detect(ID, "_sy") ~ "SY",
      TRUE ~ "Other"
    )
  )

# ----------------------------
# 8. FINAL PLOT
# ----------------------------
ggplot(barcode_summary, aes(x = mean_lowneg, y = mean_score)) +
  geom_point(alpha = 0.2, colour = "grey60") +
  geom_point(data = filter(barcode_summary, variant_class=="Early STOP"),
             colour = "blue", alpha = 0.7) +
  geom_point(data = filter(barcode_summary, variant_class=="SY"),
             colour = "red", alpha = 0.7) +
  theme_bw()



### back to scratch ###

cor(barcode_summary$mean_lowneg, barcode_summary$mean_score)


barcode_scores <- score_long %>%
  group_by(ID, Barcode, bio_rep) %>%
  summarise(
    total = sum(abundance),
    score = sum((abundance / total) * bin_value),
    high_fraction = sum(abundance[population == "High"]) / total,
    mid_fraction = sum(abundance[population == "Mid"]) / total,
    lowneg_fraction = sum(abundance[population == "LowNeg"]) / total,
    .groups = "drop"
  )

barcode_summary <- barcode_scores %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_score = mean(score),
    sd_score = sd(score),
    mean_high = mean(high_fraction),
    mean_mid = mean(mid_fraction),
    mean_lowneg = mean(lowneg_fraction),
    .groups = "drop"
  ) %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "p\\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop") ~ "Early STOP",
      str_detect(ID, "_sy") ~ "SY",
      TRUE ~ "Other"
    )
  )

barcode_summary %>%
  summarise(
    cor_lowneg_score = cor(mean_lowneg, mean_score),
    cor_high_score   = cor(mean_high, mean_score),
    cor_mid_score    = cor(mean_mid, mean_score),
    cor_score_1_minus_lowneg = cor(mean_score, 1 - mean_lowneg)
  )

# ----------------------------
# Normalise scores using controls
# _sy mean = 1
# Early STOP mean = 0
# ----------------------------

score_table <- barcode_summary %>%
  select(ID, Barcode, mean_score, sd_score, mean_high, mean_mid, mean_lowneg, variant_class)

control_means <- score_table %>%
  summarise(
    sy_mean = mean(mean_score[variant_class == "SY"], na.rm = TRUE),
    early_stop_mean = mean(mean_score[variant_class == "Early STOP"], na.rm = TRUE)
  )

control_means

sy_mean <- control_means$sy_mean
early_stop_mean <- control_means$early_stop_mean

score_table_norm <- score_table %>%
  mutate(
    score_norm = (mean_score - early_stop_mean) / (sy_mean - early_stop_mean)
  ) %>%
  arrange(score_norm)

# ----------------------------
# Save score table
# ----------------------------

write_csv(score_table_norm, "barcode_surface_scores_normalised.csv")

# ----------------------------
# Quick checks
# ----------------------------

score_table_norm %>%
  group_by(variant_class) %>%
  summarise(
    n = n(),
    mean_raw_score = mean(mean_score, na.rm = TRUE),
    mean_norm_score = mean(score_norm, na.rm = TRUE),
    median_norm_score = median(score_norm, na.rm = TRUE),
    .groups = "drop"
  )


# ----------------------------
# Overlaid density-normalised histograms
# Each group gets its own height using after_stat(density)
# ----------------------------

hist_df <- score_table_norm %>%
  mutate(
    plot_class = case_when(
      variant_class == "Early STOP" ~ "Early STOP",
      variant_class == "SY" ~ "_sy",
      TRUE ~ "All variants"
    )
  )

ggplot() +
  geom_histogram(
    data = hist_df,
    aes(x = score_norm, y = after_stat(density)),
    bins = 60,
    fill = "grey70",
    colour = "grey40",
    alpha = 0.35
  ) +
  geom_histogram(
    data = filter(hist_df, plot_class == "Early STOP"),
    aes(x = score_norm, y = after_stat(density)),
    bins = 30,
    fill = "blue",
    alpha = 0.45
  ) +
  geom_histogram(
    data = filter(hist_df, plot_class == "_sy"),
    aes(x = score_norm, y = after_stat(density)),
    bins = 30,
    fill = "red",
    alpha = 0.45
  ) +
  theme_bw() +
  labs(
    x = "Normalised surface-expression score",
    y = "Density",
    title = "Distribution of normalised barcode scores",
    subtitle = "Early STOP mean = 0; _sy mean = 1"
  )


# ----------------------------
# Calculate SSMD (_sy vs Early STOP)
# ----------------------------

ssmd_stats <- score_table_norm %>%
  filter(variant_class %in% c("SY", "Early STOP")) %>%
  group_by(variant_class) %>%
  summarise(
    mean_score = mean(score_norm, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

ssmd_stats

# Extract values
mu_sy <- ssmd_stats$mean_score[ssmd_stats$variant_class == "SY"]
sd_sy <- ssmd_stats$sd_score[ssmd_stats$variant_class == "SY"]

mu_stop <- ssmd_stats$mean_score[ssmd_stats$variant_class == "Early STOP"]
sd_stop <- ssmd_stats$sd_score[ssmd_stats$variant_class == "Early STOP"]

# SSMD
ssmd <- (mu_sy - mu_stop) / sqrt(sd_sy^2 + sd_stop^2)

ssmd

# sanity check on raw scores
ssmd_raw <- barcode_summary %>%
  filter(variant_class %in% c("SY", "Early STOP")) %>%
  group_by(variant_class) %>%
  summarise(
    mean_score = mean(mean_score),
    sd_score = sd(mean_score),
    .groups = "drop"
  )

(mu_sy - mu_stop) / sqrt(sd_sy^2 + sd_stop^2)

# ----------------------------
# Amino-acid insertion heatmap: p.Trp1_Leu2insXxxYyy
# Collapse internal barcode/codon replicates carefully
# ----------------------------

library(tidyverse)

# ----------------------------
# Define amino-acid parsing pattern
# ----------------------------

aa_order <- c(
  "Stop",
  "Asp", "Glu",
  "Lys", "Arg", "His",
  "Asn", "Gln",
  "Ser", "Thr", "Cys",
  "Gly", "Ala", "Val",
  "Leu", "Ile", "Met",
  "Phe", "Tyr", "Trp", "Pro"
)

aa_alt <- paste(aa_order, collapse = "|")

ins_pattern <- paste0(
  "^p\\.Trp1_Leu2ins(",
  aa_alt,
  ")(",
  aa_alt,
  ")"
)

# ----------------------------
# Make control-normalised scores
# Early STOP mean = 0, _sy mean = 1
# ----------------------------

control_means <- barcode_summary %>%
  summarise(
    sy_mean = mean(mean_score[variant_class == "SY"], na.rm = TRUE),
    early_stop_mean = mean(mean_score[variant_class == "Early STOP"], na.rm = TRUE)
  )

sy_mean <- control_means$sy_mean
early_stop_mean <- control_means$early_stop_mean

barcode_scores_norm <- barcode_scores %>%
  mutate(
    score_norm = (score - early_stop_mean) / (sy_mean - early_stop_mean)
  )

# ----------------------------
# Parse insertion variants from ID
# ----------------------------

insert_scores <- barcode_scores_norm %>%
  mutate(
    ins_aa1 = str_match(ID, ins_pattern)[, 2],
    ins_aa2 = str_match(ID, ins_pattern)[, 3]
  ) %>%
  filter(!is.na(ins_aa1), !is.na(ins_aa2)) %>%
  mutate(
    ins_aa1 = factor(ins_aa1, levels = aa_order),
    ins_aa2 = factor(ins_aa2, levels = aa_order)
  )

# ----------------------------
# Collapse internal barcode/codon replicates within each biological replicate
# This avoids treating synonymous barcode/codon replicates as independent biological replicates
# ----------------------------

insert_by_biorep <- insert_scores %>%
  group_by(ins_aa1, ins_aa2, bio_rep) %>%
  summarise(
    score_norm = mean(score_norm, na.rm = TRUE),
    n_barcodes_this_biorep = n_distinct(Barcode),
    internal_barcode_sd = sd(score_norm, na.rm = TRUE),
    .groups = "drop"
  )

# ----------------------------
# Summarise across biological replicates
# This is the main heatmap table
# ----------------------------

insert_summary <- insert_by_biorep %>%
  group_by(ins_aa1, ins_aa2) %>%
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
# Add total number of independent barcodes/codons per amino-acid insertion
# ----------------------------

barcode_replication <- insert_scores %>%
  group_by(ins_aa1, ins_aa2) %>%
  summarise(
    n_barcodes_total = n_distinct(Barcode),
    .groups = "drop"
  )

insert_summary <- insert_summary %>%
  left_join(barcode_replication, by = c("ins_aa1", "ins_aa2"))

# ----------------------------
# Save tables
# ----------------------------

write_csv(insert_by_biorep, "insertion_scores_by_biorep.csv")
write_csv(insert_summary, "insertion_scores_summary.csv")

# ----------------------------
# Heatmap of mean normalised surface-expression score
# ----------------------------

p_insert_heatmap <- ggplot(
  insert_summary,
  aes(x = ins_aa1, y = ins_aa2, fill = mean_score_norm)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    x = "First inserted amino acid",
    y = "Second inserted amino acid",
    fill = "Normalised\nscore",
    title = "Surface-expression scores for Trp1_Leu2 two-amino-acid insertions",
    subtitle = "_sy mean = 1; early STOP mean = 0"
  )

p_insert_heatmap

# ----------------------------
# Optional: heatmap of uncertainty across biological replicates
# ----------------------------

p_insert_error <- ggplot(
  insert_summary,
  aes(x = ins_aa1, y = ins_aa2, fill = sem_biorep)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    x = "First inserted amino acid",
    y = "Second inserted amino acid",
    fill = "SEM",
    title = "Biological replicate uncertainty for insertion scores"
  )

p_insert_error

# ----------------------------
# Quick check of internal replication
# ----------------------------

insert_summary %>%
  arrange(desc(n_barcodes_total)) %>%
  select(
    ins_aa1, ins_aa2,
    mean_score_norm,
    sd_biorep,
    sem_biorep,
    n_bioreps,
    n_barcodes_total,
    mean_n_barcodes_per_biorep
  )
