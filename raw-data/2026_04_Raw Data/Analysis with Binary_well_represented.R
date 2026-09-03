# ============================================================
# ProCAR2 barcode DMS: surface-sort analysis only
# Bio reps 1–3 only
# Excludes degran replicate 4 from analysis
# ============================================================
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Analysis with Binary.R")
source("~/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data/Post_QC.R")
library(tidyverse)
library(edgeR)

# ----------------------------
# Settings
# ----------------------------

count_file <- "barcode_count_table.csv"
min_total_count <- 10

cell_yields <- tribble(
  ~population, ~cells_sorted,
  "High",   425000,
  "Mid",    456000,
  "LowNeg", 60000 + 75000
)

cell_yields_binary <- tribble(
  ~population_binary, ~cells_sorted,
  "High",    425000,
  "NotHigh", 456000 + 60000 + 75000
)

aa_order <- c(
  "Stop",
  "Tyr", "Trp",
  "Phe", "Val", "Leu",
  "Ile", "Ala",
  "Met", "Cys", "Thr",
  "Ser", "Gly", "Pro",
  "Gln", "Asn", "Glu",
  "Asp", "Arg", "Lys", "His"
)

aa_alt <- paste(aa_order, collapse = "|")

ins_pattern <- paste0(
  "^p\\.Trp1_Leu2ins(",
  aa_alt,
  ")(",
  aa_alt,
  ")"
)

# ============================================================
# 1. Load data
# ============================================================

counts <- read_csv(count_file, show_col_types = FALSE)

# ============================================================
# 2. Parse samples once
# ============================================================

long_all <- counts %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    sample_clean = str_remove(sample, "_final$"),
    
    sample_type = case_when(
      str_detect(sample_clean, "^ProCAR2_DMS149_") ~ "DMS149",
      str_detect(sample_clean, "^ProCAR2-Neg_") ~ "Negative_control",
      str_detect(sample_clean, "^ProCAR2_(A|B|C|D|US)_[1-3]_[A-C]$") ~ "Surface_sort",
      str_detect(sample_clean, "^ProCAR2_(High|Mid|Low|US)_4_[A-C]$") ~ "Degran_sort",
      TRUE ~ "Other"
    ),
    
    pop_raw = case_when(
      sample_type == "Surface_sort" ~ str_match(sample_clean, "^ProCAR2_([^_]+)_")[, 2],
      sample_type == "Degran_sort" ~ str_match(sample_clean, "^ProCAR2_([^_]+)_")[, 2],
      TRUE ~ NA_character_
    ),
    
    bio_rep = case_when(
      sample_type %in% c("Surface_sort", "Degran_sort") ~ str_match(sample_clean, "_([1-4])_")[, 2],
      TRUE ~ NA_character_
    ),
    
    seq_rep = case_when(
      sample_type %in% c("Surface_sort", "Degran_sort") ~ str_match(sample_clean, "_([A-C])$")[, 2],
      sample_type == "DMS149" ~ str_match(sample_clean, "^ProCAR2_DMS149_([A-C])$")[, 2],
      sample_type == "Negative_control" ~ str_match(sample_clean, "^ProCAR2-Neg_([A-C])$")[, 2],
      TRUE ~ NA_character_
    ),
    
    population = recode(
      pop_raw,
      A = "High",
      B = "Mid",
      C = "Low",
      D = "Neg",
      US = "Unstained",
      High = "High",
      Mid = "Mid",
      Low = "Low",
      .default = NA_character_
    )
  )

# ----------------------------
# Sanity check: sample parsing
# ----------------------------

sample_parse_check <- long_all %>%
  distinct(sample, sample_type, population, bio_rep, seq_rep) %>%
  arrange(sample_type, bio_rep, population, seq_rep)

sample_parse_check %>% count(sample_type, bio_rep, population)

# ============================================================
# 3. Total-count QC for all files
# ============================================================

sample_counts <- long_all %>%
  group_by(sample, sample_type, population, bio_rep, seq_rep) %>%
  summarise(
    total_counts = sum(count),
    n_barcodes_detected = sum(count > 0),
    .groups = "drop"
  )

p_total_counts <- sample_counts %>%
  mutate(
    plot_group = case_when(
      sample_type == "Surface_sort" ~ paste0("BioRep ", bio_rep, " Surface"),
      sample_type == "Degran_sort" ~ "BioRep 4 Degran",
      sample_type %in% c("DMS149", "Negative_control") ~ "Library and Negative",
      TRUE ~ "Other"
    ),
    plot_group = factor(
      plot_group,
      levels = c(
        "BioRep 1 Surface",
        "BioRep 2 Surface",
        "BioRep 3 Surface",
        "BioRep 4 Degran",
        "Library and Negative",
        "Other"
      )
    )
  ) %>%
  ggplot(aes(x = sample, y = total_counts)) +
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

p_total_counts

# ============================================================
# 4. Surface-only data: bio reps 1–3
# ============================================================

surface_long <- long_all %>%
  filter(sample_type == "Surface_sort") %>%
  filter(bio_rep %in% c("1", "2", "3"))

stopifnot(!"4" %in% surface_long$bio_rep)

surface_long %>% count(population, bio_rep, seq_rep)

# ============================================================
# 5. Sequencing-replicate concordance A/B/C
# ============================================================

seq_wide <- surface_long %>%
  filter(ID != "_wt") %>%
  mutate(
    condition = paste0("BR", bio_rep, " - ", population)
  ) %>%
  select(ID, Barcode, condition, seq_rep, count) %>%
  pivot_wider(
    names_from = seq_rep,
    values_from = count,
    values_fill = 0
  )

seq_cor <- seq_wide %>%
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

p_seq_cor <- ggplot(seq_cor, aes(x = condition, y = correlation, fill = pair)) +
  geom_col(position = "dodge") +
  coord_flip() +
  theme_bw() +
  labs(
    x = NULL,
    y = "Pearson correlation of log10(count + 1)",
    title = "Sequencing replicate concordance: A/B/C",
    fill = "Pair"
  )

p_seq_cor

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

p_seq_AB <- plot_seq_pair(seq_wide, "A", "B")
p_seq_AC <- plot_seq_pair(seq_wide, "A", "C")
p_seq_BC <- plot_seq_pair(seq_wide, "B", "C")

p_seq_AB
p_seq_AC
p_seq_BC

# ============================================================
# 6. Collapse sequencing replicates within each surface sample
# ============================================================

surface_combined <- surface_long %>%
  group_by(ID, Barcode, population, bio_rep) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  mutate(sample = paste0("ProCAR2_", population, "_", bio_rep)) %>%
  select(ID, Barcode, sample, count) %>%
  pivot_wider(
    names_from = sample,
    values_from = count,
    values_fill = 0
  )

write_csv(surface_combined, "surface_counts_seqreps_collapsed.csv")

surface_totals <- colSums(surface_combined[, -c(1, 2)])
surface_totals

# ============================================================
# 7. Biological replicate concordance before LowNeg merge
# ============================================================

bio_long_before <- surface_combined %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  )

bio_wide_before <- bio_long_before %>%
  select(ID, Barcode, population, bio_rep, count) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

bio_cor_before <- bio_wide_before %>%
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
  mutate(stage = "Before LowNeg merge")

p_bio_cor_before <- ggplot(bio_cor_before, aes(x = population, y = correlation, fill = pair)) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = NULL,
    y = "Pearson correlation of log10(count + 1)",
    title = "Biological replicate concordance before LowNeg merge",
    fill = "Pair"
  )

p_bio_cor_before

plot_bio_pair <- function(df, xrep, yrep, title_prefix) {
  ggplot(df, aes(x = log10(.data[[xrep]] + 1), y = log10(.data[[yrep]] + 1))) +
    geom_point(alpha = 0.25, size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ population, ncol = 3) +
    theme_bw() +
    labs(
      x = paste0("Bio rep ", xrep, " log10(count + 1)"),
      y = paste0("Bio rep ", yrep, " log10(count + 1)"),
      title = paste0(title_prefix, ": ", xrep, " vs ", yrep, " excluding _wt")
    )
}

p_bio_before_12 <- plot_bio_pair(bio_wide_before, "1", "2", "Before LowNeg merge")
p_bio_before_13 <- plot_bio_pair(bio_wide_before, "1", "3", "Before LowNeg merge")
p_bio_before_23 <- plot_bio_pair(bio_wide_before, "2", "3", "Before LowNeg merge")

p_bio_before_12
p_bio_before_13
p_bio_before_23

# ============================================================
# 8. Merge Low + Neg into LowNeg
# ============================================================

surface_merged_long <- surface_combined %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2],
    population_merged = case_when(
      population %in% c("Low", "Neg") ~ "LowNeg",
      TRUE ~ population
    ),
    merged_sample = paste0("ProCAR2_", population_merged, "_", bio_rep)
  )

surface_merged_counts <- surface_merged_long %>%
  group_by(ID, Barcode, merged_sample) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  pivot_wider(
    names_from = merged_sample,
    values_from = count,
    values_fill = 0
  )

write_csv(surface_merged_counts, "surface_counts_LowNeg_merged.csv")

merged_totals <- colSums(surface_merged_counts[, -c(1, 2)])
merged_totals

# ============================================================
# 9. Biological replicate concordance after LowNeg merge
# ============================================================

bio_long_after <- surface_merged_counts %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  ) %>%
  filter(population %in% c("High", "Mid", "LowNeg", "Unstained"))

bio_wide_after <- bio_long_after %>%
  select(ID, Barcode, population, bio_rep, count) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

bio_cor_after <- bio_wide_after %>%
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
  mutate(stage = "After LowNeg merge")

p_bio_cor_after <- ggplot(bio_cor_after, aes(x = population, y = correlation, fill = pair)) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = NULL,
    y = "Pearson correlation of log10(count + 1)",
    title = "Biological replicate concordance after LowNeg merge",
    fill = "Pair"
  )

p_bio_cor_after

p_bio_after_12 <- plot_bio_pair(bio_wide_after, "1", "2", "After LowNeg merge")
p_bio_after_13 <- plot_bio_pair(bio_wide_after, "1", "3", "After LowNeg merge")
p_bio_after_23 <- plot_bio_pair(bio_wide_after, "2", "3", "After LowNeg merge")

p_bio_after_12
p_bio_after_13
p_bio_after_23

cor_comparison <- bind_rows(bio_cor_before, bio_cor_after)

write_csv(cor_comparison, "surface_bio_replicate_correlations_before_after_LowNeg.csv")

cor_comparison

# ============================================================
# 10. edgeR TMM normalisation on surface-only merged counts
# ============================================================

count_mat <- surface_merged_counts %>%
  select(-ID, -Barcode) %>%
  as.matrix()

rownames(count_mat) <- surface_merged_counts$ID

keep <- rowSums(count_mat) >= min_total_count
count_mat_filt <- count_mat[keep, ]

surface_merged_counts_filt <- surface_merged_counts %>%
  filter(ID %in% rownames(count_mat_filt))

y <- DGEList(counts = count_mat_filt)
y <- calcNormFactors(y)

logCPM <- cpm(y, log = TRUE, prior.count = 1)

y$samples

tmm_df <- y$samples %>%
  as.data.frame() %>%
  rownames_to_column("sample")

p_tmm <- ggplot(tmm_df, aes(x = reorder(sample, norm.factors), y = norm.factors)) +
  geom_col(fill = "grey70") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
  coord_flip() +
  theme_bw() +
  labs(
    x = NULL,
    y = "TMM norm factor",
    title = "TMM normalisation factors: surface-only samples"
  )

p_tmm

# ----------------------------
# logCPM replicate concordance
# ----------------------------

logCPM_df <- as.data.frame(logCPM) %>%
  rownames_to_column("ID") %>%
  left_join(
    surface_merged_counts %>% select(ID, Barcode),
    by = "ID"
  )

log_wide <- logCPM_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "logCPM"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  ) %>%
  filter(ID != "_wt") %>%
  select(ID, Barcode, population, bio_rep, logCPM) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = logCPM
  )

p_logCPM_12 <- plot_bio_pair(log_wide, "1", "2", "TMM logCPM")
p_logCPM_13 <- plot_bio_pair(log_wide, "1", "3", "TMM logCPM")
p_logCPM_23 <- plot_bio_pair(log_wide, "2", "3", "TMM logCPM")

p_logCPM_12
p_logCPM_13
p_logCPM_23


# ----------------------------
# Collapse Mid + LowNeg counts into NotHigh
# ----------------------------

surface_binary_long <- surface_merged_counts %>%
  pivot_longer(
    cols = starts_with("ProCAR2_"),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2],
    population_binary = case_when(
      population == "High" ~ "High",
      population %in% c("Mid", "LowNeg") ~ "NotHigh",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(population_binary))

surface_binary_counts <- surface_binary_long %>%
  group_by(ID, Barcode, population_binary, bio_rep) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  mutate(sample = paste0("ProCAR2_", population_binary, "_", bio_rep)) %>%
  select(ID, Barcode, sample, count) %>%
  pivot_wider(
    names_from = sample,
    values_from = count,
    values_fill = 0
  )

write_csv(surface_binary_counts, "surface_counts_High_NotHigh.csv")

# ============================================================
# Binary QC: High vs NotHigh after Mid + LowNeg collapse
# ============================================================

# ----------------------------
# Check binary sample totals
# ----------------------------

binary_totals <- colSums(surface_binary_counts[, -c(1, 2)])
binary_totals

# ----------------------------
# Biological replicate concordance after binary collapse
# ----------------------------

bio_long_binary <- surface_binary_counts %>%
  filter(ID != "_wt") %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(
    population_binary = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  ) %>%
  filter(population_binary %in% c("High", "NotHigh"))

bio_wide_binary <- bio_long_binary %>%
  select(ID, Barcode, population_binary, bio_rep, count) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = count,
    values_fill = 0
  )

bio_cor_binary <- bio_wide_binary %>%
  group_by(population_binary) %>%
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
  mutate(stage = "After Mid + LowNeg collapse")

p_bio_cor_binary <- ggplot(
  bio_cor_binary,
  aes(x = population_binary, y = correlation, fill = pair)
) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = NULL,
    y = "Pearson correlation of log10(count + 1)",
    title = "Biological replicate concordance after binary collapse",
    subtitle = "High versus NotHigh, where NotHigh = Mid + LowNeg",
    fill = "Pair"
  )

p_bio_cor_binary

p_bio_binary_12 <- plot_bio_pair(
  bio_wide_binary %>% rename(population = population_binary),
  "1",
  "2",
  "Binary collapse: High vs NotHigh"
)

p_bio_binary_13 <- plot_bio_pair(
  bio_wide_binary %>% rename(population = population_binary),
  "1",
  "3",
  "Binary collapse: High vs NotHigh"
)

p_bio_binary_23 <- plot_bio_pair(
  bio_wide_binary %>% rename(population = population_binary),
  "2",
  "3",
  "Binary collapse: High vs NotHigh"
)

p_bio_binary_12
p_bio_binary_13
p_bio_binary_23

write_csv(
  bio_cor_binary,
  "surface_binary_bio_replicate_correlations.csv"
)

# ============================================================
# Binary edgeR TMM normalisation QC
# ============================================================

count_mat_binary <- surface_binary_counts %>%
  select(-ID, -Barcode) %>%
  as.matrix()

rownames(count_mat_binary) <- surface_binary_counts$ID

keep_binary <- rowSums(count_mat_binary) >= min_total_count
count_mat_binary_filt <- count_mat_binary[keep_binary, ]

surface_binary_counts_filt <- surface_binary_counts %>%
  filter(ID %in% rownames(count_mat_binary_filt))

y_binary <- DGEList(counts = count_mat_binary_filt)
y_binary <- calcNormFactors(y_binary)

logCPM_binary <- cpm(y_binary, log = TRUE, prior.count = 1)

y_binary$samples

tmm_binary_df <- y_binary$samples %>%
  as.data.frame() %>%
  rownames_to_column("sample")

p_tmm_binary <- ggplot(
  tmm_binary_df,
  aes(x = reorder(sample, norm.factors), y = norm.factors)
) +
  geom_col(fill = "grey70") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
  coord_flip() +
  theme_bw() +
  labs(
    x = NULL,
    y = "TMM norm factor",
    title = "TMM normalisation factors: binary surface samples",
    subtitle = "High versus NotHigh, where NotHigh = Mid + LowNeg"
  )

p_tmm_binary

# ----------------------------
# Binary logCPM replicate concordance
# ----------------------------

logCPM_binary_df <- as.data.frame(logCPM_binary) %>%
  rownames_to_column("ID") %>%
  left_join(
    surface_binary_counts %>% select(ID, Barcode),
    by = "ID"
  )

log_binary_wide <- logCPM_binary_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "logCPM"
  ) %>%
  mutate(
    population_binary = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  ) %>%
  filter(ID != "_wt") %>%
  select(ID, Barcode, population_binary, bio_rep, logCPM) %>%
  pivot_wider(
    names_from = bio_rep,
    values_from = logCPM
  )

p_logCPM_binary_12 <- plot_bio_pair(
  log_binary_wide %>% rename(population = population_binary),
  "1",
  "2",
  "Binary TMM logCPM"
)

p_logCPM_binary_13 <- plot_bio_pair(
  log_binary_wide %>% rename(population = population_binary),
  "1",
  "3",
  "Binary TMM logCPM"
)

p_logCPM_binary_23 <- plot_bio_pair(
  log_binary_wide %>% rename(population = population_binary),
  "2",
  "3",
  "Binary TMM logCPM"
)

p_logCPM_binary_12
p_logCPM_binary_13
p_logCPM_binary_23

# ============================================================
# 11. Surface score calculation
# ============================================================

cpm_df <- as.data.frame(2^logCPM) %>%
  rownames_to_column("ID") %>%
  left_join(
    surface_merged_counts %>% select(ID, Barcode),
    by = "ID"
  ) %>%
  relocate(ID, Barcode)

score_long <- cpm_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "cpm"
  ) %>%
  mutate(
    population = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  ) %>%
  filter(population %in% c("High", "Mid", "LowNeg")) %>%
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
    total_abundance = sum(abundance),
    score = sum((abundance / total_abundance) * bin_value),
    high_fraction = sum(abundance[population == "High"]) / total_abundance,
    mid_fraction = sum(abundance[population == "Mid"]) / total_abundance,
    lowneg_fraction = sum(abundance[population == "LowNeg"]) / total_abundance,
    .groups = "drop"
  )

barcode_summary <- barcode_scores %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    mean_high = mean(high_fraction, na.rm = TRUE),
    mean_mid = mean(mid_fraction, na.rm = TRUE),
    mean_lowneg = mean(lowneg_fraction, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "p\\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop") ~ "Early STOP",
      str_detect(ID, "_sy") ~ "SY",
      TRUE ~ "Other"
    )
  )

write_csv(barcode_scores, "surface_barcode_scores_by_biorep.csv")
write_csv(barcode_summary, "surface_barcode_scores_summary.csv")

# ============================================================
# 12. Score QC and control normalisation
# ============================================================

# ----------------------------
# Score correlations
# ----------------------------

score_correlations <- barcode_summary %>%
  summarise(
    cor_lowneg_score = cor(mean_lowneg, mean_score, use = "complete.obs"),
    cor_high_score = cor(mean_high, mean_score, use = "complete.obs"),
    cor_mid_score = cor(mean_mid, mean_score, use = "complete.obs"),
    cor_score_1_minus_lowneg = cor(mean_score, 1 - mean_lowneg, use = "complete.obs")
  )

score_correlations

# ----------------------------
# Control means: _sy = 1, Early STOP = 0
# ----------------------------

score_table <- barcode_summary %>%
  select(
    ID, Barcode,
    mean_score, sd_score,
    mean_high, mean_mid, mean_lowneg,
    variant_class
  )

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

write_csv(score_table_norm, "surface_barcode_scores_normalised.csv")

# ----------------------------
# Control summaries
# ----------------------------

control_summary <- score_table_norm %>%
  group_by(variant_class) %>%
  summarise(
    n = n(),
    mean_raw_score = mean(mean_score, na.rm = TRUE),
    sd_raw_score = sd(mean_score, na.rm = TRUE),
    mean_norm_score = mean(score_norm, na.rm = TRUE),
    sd_norm_score = sd(score_norm, na.rm = TRUE),
    median_norm_score = median(score_norm, na.rm = TRUE),
    .groups = "drop"
  )

control_summary

write_csv(control_summary, "surface_score_control_summary.csv")


# ============================================================
# 11B. Binary surface score calculation: High vs NotHigh
# ============================================================

# Uses:
# - logCPM_binary from binary TMM normalisation QC
# - surface_binary_counts
# - cell_yields_binary

cpm_binary_df <- as.data.frame(2^logCPM_binary) %>%
  rownames_to_column("ID") %>%
  left_join(
    surface_binary_counts %>% select(ID, Barcode),
    by = "ID"
  ) %>%
  relocate(ID, Barcode)

binary_score_long <- cpm_binary_df %>%
  pivot_longer(
    cols = -c(ID, Barcode),
    names_to = "sample",
    values_to = "cpm"
  ) %>%
  mutate(
    population_binary = str_match(sample, "^ProCAR2_([^_]+)_")[, 2],
    bio_rep = str_match(sample, "_([1-3])$")[, 2]
  ) %>%
  filter(population_binary %in% c("High", "NotHigh")) %>%
  left_join(cell_yields_binary, by = "population_binary") %>%
  mutate(
    abundance = cpm * cells_sorted,
    bin_value = case_when(
      population_binary == "NotHigh" ~ 0,
      population_binary == "High"    ~ 1
    )
  )

binary_barcode_scores <- binary_score_long %>%
  group_by(ID, Barcode, bio_rep) %>%
  summarise(
    total_abundance = sum(abundance),
    binary_score = sum((abundance / total_abundance) * bin_value),
    high_fraction_binary = sum(abundance[population_binary == "High"]) / total_abundance,
    nothigh_fraction_binary = sum(abundance[population_binary == "NotHigh"]) / total_abundance,
    log2_high_vs_nothigh = log2(
      (sum(abundance[population_binary == "High"]) + 1) /
        (sum(abundance[population_binary == "NotHigh"]) + 1)
    ),
    .groups = "drop"
  )

binary_barcode_summary <- binary_barcode_scores %>%
  group_by(ID, Barcode) %>%
  summarise(
    mean_binary_score = mean(binary_score, na.rm = TRUE),
    sd_binary_score = sd(binary_score, na.rm = TRUE),
    mean_high_binary = mean(high_fraction_binary, na.rm = TRUE),
    mean_nothigh_binary = mean(nothigh_fraction_binary, na.rm = TRUE),
    mean_log2_high_vs_nothigh = mean(log2_high_vs_nothigh, na.rm = TRUE),
    sd_log2_high_vs_nothigh = sd(log2_high_vs_nothigh, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    variant_class = case_when(
      str_detect(ID, "p\\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop") ~ "Early STOP",
      str_detect(ID, "_sy") ~ "SY",
      TRUE ~ "Other"
    )
  )

write_csv(
  binary_barcode_scores,
  "surface_binary_barcode_scores_by_biorep.csv"
)

write_csv(
  binary_barcode_summary,
  "surface_binary_barcode_scores_summary.csv"
)


# ----------------------------
# Final score scatter plot
# ----------------------------

p_score_scatter <- ggplot(score_table_norm, aes(x = mean_lowneg, y = score_norm)) +
  geom_point(alpha = 0.2, size = 0.6, colour = "grey60") +
  geom_point(
    data = filter(score_table_norm, variant_class == "Early STOP"),
    colour = "blue",
    alpha = 0.75,
    size = 1.2
  ) +
  geom_point(
    data = filter(score_table_norm, variant_class == "SY"),
    colour = "red",
    alpha = 0.75,
    size = 1.2
  ) +
  theme_bw() +
  labs(
    x = "Mean LowNeg fraction",
    y = "Normalised surface-expression score",
    title = "Surface-expression score versus LowNeg enrichment",
    subtitle = "Surface sort only; BioReps 1–3; Early STOP mean = 0, _sy mean = 1"
  )

p_score_scatter

# ----------------------------
# Overlaid density-normalised histograms
# ----------------------------

hist_df <- score_table_norm %>%
  mutate(
    plot_class = case_when(
      variant_class == "Early STOP" ~ "Early STOP",
      variant_class == "SY" ~ "_sy",
      TRUE ~ "All variants"
    )
  )

p_score_hist <- ggplot() +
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

p_score_hist

# ----------------------------
# SSMD: _sy versus Early STOP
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

mu_sy <- ssmd_stats$mean_score[ssmd_stats$variant_class == "SY"]
sd_sy <- ssmd_stats$sd_score[ssmd_stats$variant_class == "SY"]

mu_stop <- ssmd_stats$mean_score[ssmd_stats$variant_class == "Early STOP"]
sd_stop <- ssmd_stats$sd_score[ssmd_stats$variant_class == "Early STOP"]

ssmd <- (mu_sy - mu_stop) / sqrt(sd_sy^2 + sd_stop^2)

ssmd

write_csv(ssmd_stats, "surface_score_ssmd_control_stats.csv")


# ============================================================
# 12B. Binary score QC and control normalisation
# ============================================================

# ----------------------------
# Binary score correlations
# ----------------------------

binary_score_correlations <- binary_barcode_summary %>%
  summarise(
    cor_high_binary_score = cor(mean_high_binary, mean_binary_score, use = "complete.obs"),
    cor_nothigh_binary_score = cor(mean_nothigh_binary, mean_binary_score, use = "complete.obs"),
    cor_log2_binary_score = cor(mean_log2_high_vs_nothigh, mean_binary_score, use = "complete.obs")
  )

binary_score_correlations

# ----------------------------
# Control means: _sy = 1, Early STOP = 0
# ----------------------------

binary_score_table <- binary_barcode_summary %>%
  select(
    ID, Barcode,
    mean_binary_score,
    sd_binary_score,
    mean_high_binary,
    mean_nothigh_binary,
    mean_log2_high_vs_nothigh,
    sd_log2_high_vs_nothigh,
    variant_class
  )

binary_control_means <- binary_score_table %>%
  summarise(
    sy_mean_binary = mean(mean_binary_score[variant_class == "SY"], na.rm = TRUE),
    early_stop_mean_binary = mean(mean_binary_score[variant_class == "Early STOP"], na.rm = TRUE),
    sy_mean_log2 = mean(mean_log2_high_vs_nothigh[variant_class == "SY"], na.rm = TRUE),
    early_stop_mean_log2 = mean(mean_log2_high_vs_nothigh[variant_class == "Early STOP"], na.rm = TRUE)
  )

binary_control_means

sy_mean_binary <- binary_control_means$sy_mean_binary
early_stop_mean_binary <- binary_control_means$early_stop_mean_binary

sy_mean_log2 <- binary_control_means$sy_mean_log2
early_stop_mean_log2 <- binary_control_means$early_stop_mean_log2

binary_score_table_norm <- binary_score_table %>%
  mutate(
    binary_score_norm = (
      mean_binary_score - early_stop_mean_binary
    ) / (
      sy_mean_binary - early_stop_mean_binary
    ),
    log2_high_vs_nothigh_norm = (
      mean_log2_high_vs_nothigh - early_stop_mean_log2
    ) / (
      sy_mean_log2 - early_stop_mean_log2
    )
  ) %>%
  arrange(binary_score_norm)

write_csv(
  binary_score_table_norm,
  "surface_binary_barcode_scores_normalised.csv"
)

# ----------------------------
# Control summaries
# ----------------------------

binary_control_summary <- binary_score_table_norm %>%
  group_by(variant_class) %>%
  summarise(
    n = n(),
    mean_raw_binary_score = mean(mean_binary_score, na.rm = TRUE),
    sd_raw_binary_score = sd(mean_binary_score, na.rm = TRUE),
    mean_norm_binary_score = mean(binary_score_norm, na.rm = TRUE),
    sd_norm_binary_score = sd(binary_score_norm, na.rm = TRUE),
    median_norm_binary_score = median(binary_score_norm, na.rm = TRUE),
    mean_log2_high_vs_nothigh = mean(mean_log2_high_vs_nothigh, na.rm = TRUE),
    sd_log2_high_vs_nothigh = sd(mean_log2_high_vs_nothigh, na.rm = TRUE),
    .groups = "drop"
  )

binary_control_summary

write_csv(
  binary_control_summary,
  "surface_binary_score_control_summary.csv"
)


# ----------------------------
# Binary score histogram
# ----------------------------

binary_hist_df <- binary_score_table_norm %>%
  mutate(
    plot_class = case_when(
      variant_class == "Early STOP" ~ "Early STOP",
      variant_class == "SY" ~ "_sy",
      TRUE ~ "All variants"
    )
  )

p_binary_score_hist <- ggplot() +
  geom_histogram(
    data = binary_hist_df,
    aes(x = binary_score_norm, y = after_stat(density)),
    bins = 60,
    fill = "grey70",
    colour = "grey40",
    alpha = 0.35
  ) +
  geom_histogram(
    data = filter(binary_hist_df, plot_class == "Early STOP"),
    aes(x = binary_score_norm, y = after_stat(density)),
    bins = 30,
    fill = "blue",
    alpha = 0.45
  ) +
  geom_histogram(
    data = filter(binary_hist_df, plot_class == "_sy"),
    aes(x = binary_score_norm, y = after_stat(density)),
    bins = 30,
    fill = "red",
    alpha = 0.45
  ) +
  theme_bw() +
  labs(
    x = "Normalised binary High score",
    y = "Density",
    title = "Distribution of normalised binary barcode scores",
    subtitle = "High versus NotHigh; Early STOP mean = 0; _sy mean = 1"
  )

p_binary_score_hist

## Correlation between two score sets ##

binary_vs_original <- binary_score_table_norm %>%
  left_join(
    score_table_norm %>% select(ID, Barcode, score_norm),
    by = c("ID", "Barcode")
  )

p_score_compare <- ggplot(
  binary_vs_original,
  aes(x = score_norm, y = binary_score_norm)
) +
  geom_point(alpha = 0.2, size = 0.6, colour = "grey60") +
  geom_point(
    data = filter(binary_vs_original, variant_class == "Early STOP"),
    colour = "blue", alpha = 0.75, size = 1.2
  ) +
  geom_point(
    data = filter(binary_vs_original, variant_class == "SY"),
    colour = "red", alpha = 0.75, size = 1.2
  ) +
  theme_bw() +
  labs(
    x = "3-bin score (LowNeg/Mid/High)",
    y = "Binary High score",
    title = "Original score versus binary score",
    subtitle = "Divergence highlights variants shifting into High specifically"
  )

p_score_compare


well_represented_ids <- well_represented_variants %>%
  pull(ID) %>%
  unique()

# ============================================================
# 13. Insertion heatmap: p.Trp1_Leu2insXxxYyy
# ============================================================

# ----------------------------
# Normalise per-biorep scores using control means from barcode_summary
# ----------------------------

barcode_scores_norm <- barcode_scores %>%
  mutate(
    score_norm = (score - early_stop_mean) / (sy_mean - early_stop_mean)
  )

# ----------------------------
# Parse insertion amino acids
# ----------------------------

insert_scores <- barcode_scores_norm %>%
  filter(ID %in% well_represented_ids) %>%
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
# Collapse internal barcode/codon replicates within biological replicate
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

write_csv(insert_by_biorep, "surface_insertion_scores_by_biorep.csv")
write_csv(insert_summary, "surface_insertion_scores_summary.csv")



# ----------------------------
# Heatmap: mean score
# ----------------------------



p_insert_heatmap <- ggplot(
  insert_summary_full,
  aes(x = ins_aa2, y = ins_aa1, fill = mean_score_norm)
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
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.75, 1.4),
    oob = scales::squish,
    na.value = "grey70"
  ) +
  labs(
    x = "Second inserted amino acid",
    y = "First inserted amino acid",
    fill = "Normalised\nscore",
    title = "Surface-expression scores for Trp1_Leu2 two-amino-acid insertions",
    subtitle = "Surface sort only; BioReps 1–3; _sy mean = 1; early STOP mean = 0"
  )

p_insert_heatmap





p_insert_heatmap <- ggplot(
  insert_summary_full,
  aes(x = ins_aa2, y = ins_aa1, fill = mean_score_norm)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_fill_viridis_c(
    option = "viridis",   # try "magma" or "plasma" too
    limits = c(-0, 1.5),
    oob = scales::squish,
    na.value = "grey70",
    name = "Normalised\nscore"
  ) +
  labs(
    x = "Second inserted amino acid",
    y = "First inserted amino acid",
    title = "Surface-expression scores for Trp1_Leu2 two-amino-acid insertions",
    subtitle = "Surface sort only; BioReps 1–3; _sy mean = 1; early STOP mean = 0"
  ) +
  scale_x_discrete(
    limits = rev(levels(insert_summary$ins_aa1)),
    position = "top"
  )

p_insert_heatmap
# ----------------------------
# Heatmap: biological-replicate SEM
# ----------------------------

p_insert_error <- ggplot(
  insert_summary_full,
  aes(x = ins_aa2, y = ins_aa1, fill = sem_biorep)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  labs(
    x = "Second inserted amino acid",
    y = "First inserted amino acid",
    fill = "SEM",
    title = "Biological replicate uncertainty for insertion scores",
    subtitle = "Surface sort only; BioReps 1–3"
  ) +
  scale_x_discrete(
    limits = rev(levels(insert_summary$ins_aa1)),
    position = "top"
  )

p_insert_error

# ----------------------------
# Internal replication check
# ----------------------------

insert_replication_check <- insert_summary %>%
  arrange(desc(n_barcodes_total)) %>%
  select(
    ins_aa1, ins_aa2,
    mean_score_norm,
    sd_biorep,
    sem_biorep,
    n_bioreps,
    n_barcodes_total,
    mean_n_barcodes_per_biorep,
    mean_internal_barcode_sd
  )

insert_replication_check

write_csv(insert_replication_check, "surface_insertion_internal_replication_check.csv")
# ============================================================
# 13B. Binary score SSMD and insertion heatmap:
# High vs NotHigh
# ============================================================

# ----------------------------
# SSMD: _sy versus Early STOP for binary score
# ----------------------------

binary_ssmd_stats <- binary_score_table_norm %>%
  filter(variant_class %in% c("SY", "Early STOP")) %>%
  group_by(variant_class) %>%
  summarise(
    mean_score = mean(binary_score_norm, na.rm = TRUE),
    sd_score = sd(binary_score_norm, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

binary_ssmd_stats

binary_mu_sy <- binary_ssmd_stats$mean_score[binary_ssmd_stats$variant_class == "SY"]
binary_sd_sy <- binary_ssmd_stats$sd_score[binary_ssmd_stats$variant_class == "SY"]

binary_mu_stop <- binary_ssmd_stats$mean_score[binary_ssmd_stats$variant_class == "Early STOP"]
binary_sd_stop <- binary_ssmd_stats$sd_score[binary_ssmd_stats$variant_class == "Early STOP"]

binary_ssmd <- (binary_mu_sy - binary_mu_stop) /
  sqrt(binary_sd_sy^2 + binary_sd_stop^2)

binary_ssmd

write_csv(
  binary_ssmd_stats,
  "surface_binary_score_ssmd_control_stats.csv"
)

# ----------------------------
# Normalise per-biorep binary scores
# ----------------------------

binary_barcode_scores_norm <- binary_barcode_scores %>%
  mutate(
    binary_score_norm = (
      binary_score - early_stop_mean_binary
    ) / (
      sy_mean_binary - early_stop_mean_binary
    ),
    log2_high_vs_nothigh_norm = (
      log2_high_vs_nothigh - early_stop_mean_log2
    ) / (
      sy_mean_log2 - early_stop_mean_log2
    )
  )

# ----------------------------
# Parse insertion amino acids
# ----------------------------

binary_insert_scores <- binary_barcode_scores_norm %>%
  filter(ID %in% well_represented_ids) %>%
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
# Collapse internal barcode/codon replicates within biological replicate
# ----------------------------

binary_insert_by_biorep <- binary_insert_scores %>%
  group_by(ins_aa1, ins_aa2, bio_rep) %>%
  summarise(
    binary_score_norm = mean(binary_score_norm, na.rm = TRUE),
    log2_high_vs_nothigh_norm = mean(log2_high_vs_nothigh_norm, na.rm = TRUE),
    mean_log2_high_vs_nothigh = mean(log2_high_vs_nothigh, na.rm = TRUE),
    n_barcodes_this_biorep = n_distinct(Barcode),
    internal_barcode_sd = sd(binary_score_norm, na.rm = TRUE),
    .groups = "drop"
  )

# ----------------------------
# Summarise across biological replicates
# ----------------------------

binary_insert_summary <- binary_insert_by_biorep %>%
  group_by(ins_aa1, ins_aa2) %>%
  summarise(
    mean_binary_score_norm = mean(binary_score_norm, na.rm = TRUE),
    sd_biorep = sd(binary_score_norm, na.rm = TRUE),
    sem_biorep = sd_biorep / sqrt(sum(!is.na(binary_score_norm))),
    mean_log2_high_vs_nothigh = mean(mean_log2_high_vs_nothigh, na.rm = TRUE),
    mean_log2_high_vs_nothigh_norm = mean(log2_high_vs_nothigh_norm, na.rm = TRUE),
    n_bioreps = sum(!is.na(binary_score_norm)),
    mean_internal_barcode_sd = mean(internal_barcode_sd, na.rm = TRUE),
    mean_n_barcodes_per_biorep = mean(n_barcodes_this_biorep, na.rm = TRUE),
    .groups = "drop"
  )

binary_insert_replication <- binary_insert_scores %>%
  group_by(ins_aa1, ins_aa2) %>%
  summarise(
    n_barcodes_total = n_distinct(Barcode),
    .groups = "drop"
  )

binary_insert_summary <- binary_insert_summary %>%
  left_join(binary_insert_replication, by = c("ins_aa1", "ins_aa2"))

binary_insert_summary_full <- binary_insert_summary %>%
  complete(
    ins_aa1 = factor(ins_aa1, levels = aa_order),
    ins_aa2 = factor(ins_aa2, levels = aa_order)
  )

write_csv(
  binary_insert_by_biorep,
  "surface_binary_insertion_scores_by_biorep.csv"
)

write_csv(
  binary_insert_summary,
  "surface_binary_insertion_scores_summary.csv"
)

# ----------------------------
# Heatmap: mean binary score
# ----------------------------

p_binary_insert_heatmap <- ggplot(
  binary_insert_summary_full,
  aes(x = ins_aa2, y = ins_aa1, fill = mean_binary_score_norm)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_fill_viridis_c(
    option = "viridis",
    limits = c(0, 2),
    oob = scales::squish,
    na.value = "grey70",
    name = "Binary\nscore"
  ) +
  scale_x_discrete(
    limits = rev(aa_order),
    position = "top"
  ) +
  labs(
    x = "Second inserted amino acid",
    y = "First inserted amino acid",
    title = "Binary High-enrichment scores for Trp1_Leu2 two-amino-acid insertions",
    subtitle = "High vs NotHigh; NotHigh = Mid + LowNeg; _sy mean = 1; early STOP mean = 0"
  )

p_binary_insert_heatmap

# ----------------------------
# Heatmap: log2 High / NotHigh enrichment
# ----------------------------

p_binary_insert_log2_heatmap <- ggplot(
  binary_insert_summary_full,
  aes(x = ins_aa2, y = ins_aa1, fill = mean_binary_score_norm)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0, 2),
    oob = scales::squish,
    na.value = "grey70",
    name = "log2\nHigh/NotHigh"
  ) +
  scale_x_discrete(
    limits = rev(aa_order),
    position = "top"
  ) +
  labs(
    x = "Second inserted amino acid",
    y = "First inserted amino acid",
    title = "High versus NotHigh enrichment for Trp1_Leu2 insertions",
    subtitle = "Positive values indicate enrichment in the High bin"
  )

p_binary_insert_log2_heatmap

# ----------------------------
# Heatmap: biological-replicate SEM
# ----------------------------

p_binary_insert_error <- ggplot(
  binary_insert_summary_full,
  aes(x = ins_aa2, y = ins_aa1, fill = sem_biorep)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0),
    panel.grid = element_blank()
  ) +
  scale_fill_viridis_c(
    option = "magma",
    na.value = "grey70",
    name = "SEM"
  ) +
  scale_x_discrete(
    limits = rev(aa_order),
    position = "top"
  ) +
  labs(
    x = "Second inserted amino acid",
    y = "First inserted amino acid",
    title = "Biological replicate uncertainty for binary insertion scores",
    subtitle = "High vs NotHigh; BioReps 1–3"
  )

p_binary_insert_error

# ----------------------------
# Internal replication check
# ----------------------------

binary_insert_replication_check <- binary_insert_summary %>%
  arrange(desc(n_barcodes_total)) %>%
  select(
    ins_aa1, ins_aa2,
    mean_binary_score_norm,
    mean_log2_high_vs_nothigh,
    mean_log2_high_vs_nothigh_norm,
    sd_biorep,
    sem_biorep,
    n_bioreps,
    n_barcodes_total,
    mean_n_barcodes_per_biorep,
    mean_internal_barcode_sd
  )

binary_insert_replication_check

write_csv(
  binary_insert_replication_check,
  "surface_binary_insertion_internal_replication_check.csv"
)
