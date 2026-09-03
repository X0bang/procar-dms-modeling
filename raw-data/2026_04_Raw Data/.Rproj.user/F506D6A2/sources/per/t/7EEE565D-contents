# ============================================================
# ProCAR2 barcode DMS: surface-sort analysis only
# Bio reps 1–3 only; degran replicate 4 excluded from analysis
# Includes:
#   - surface 3-bin scoring
#   - binary High vs NotHigh scoring
#   - insertion heatmaps
#   - core-aligned terminal variant heatmaps
# ============================================================

# install.packages("BiocManager")
# BiocManager::install("edgeR")
# BiocManager::install("patchwork")
library(tidyverse)
library(edgeR)
library(patchwork)

# ============================================================
# 0. Settings
# ============================================================

count_file <- "barcode_count_table.csv"
min_total_count <- 10

cell_yields <- tribble(
  ~population, ~cells_sorted,
  "High",   425000,
  "Mid",    456000,
  "LowNeg", 60000 + 75000
)

# ----------------------------
# Barcode filtering options
# ----------------------------

filter_on_dms149_counts <- TRUE
min_dms149_total_count <- 5

filter_on_surface_biorep_presence <- TRUE
min_surface_bioreps_detected <- 3

filter_on_surface_counts <- TRUE
min_surface_total_count <- 50

filter_on_score_sd <- TRUE
max_score_sd <- 0.375

# ----------------------------
# Amino-acid settings for insertion parsing
# ----------------------------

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


n_ins_pattern <- paste0(
  "^p\\.Trp1_Leu2ins(",
  aa_alt,
  ")(",
  aa_alt,
  ")"
)

c_ins_pattern <- paste0(
  "^p\\.Leu24_Trp25ins(",
  aa_alt,
  ")(",
  aa_alt,
  ")"
)

# ----------------------------
# Core-aligned terminal variant settings
# Core = positions 4–22 in WLTVALILGIFLGTFIAFWVVYLLW
# Flanks are numbered:
#   N-terminal: c-5, c-4, c-3, c-2, c-1
#   C-terminal: c+1, c+2, c+3, c+4, c+5
# ----------------------------

base_seq <- "WLTVALILGIFLGTFIAFWVVYLLW"
base_aa <- str_split(base_seq, "", simplify = TRUE)[1, ]

core_start <- 4
core_end <- 22

aa3_to_aa1 <- c(
  Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
  Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
  Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P",
  Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
  Stop = "*", Ter = "*"
)

aa3 <- paste(names(aa3_to_aa1), collapse = "|")

residue_levels <- c(
  "H", "K", "R", "D", "E", "N", "Q", "P", "G", "S",
  "T", "C", "M", "A", "I", "L", "V", "F", "W", "Y"
)

n_core_pos_levels <- c(-5, -4, -3, -2, -1)
c_core_pos_levels <- c(1, 2, 3, 4, 5)

# ============================================================
# 1. Metadata and count-processing functions
# ============================================================

parse_count_table <- function(count_file) {
  read_csv(count_file, show_col_types = FALSE) %>%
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
        sample_type %in% c("Surface_sort", "Degran_sort") ~
          str_match(sample_clean, "^ProCAR2_([^_]+)_")[, 2],
        TRUE ~ NA_character_
      ),
      
      bio_rep = case_when(
        sample_type %in% c("Surface_sort", "Degran_sort") ~
          str_match(sample_clean, "_([1-4])_")[, 2],
        TRUE ~ NA_character_
      ),
      
      seq_rep = case_when(
        sample_type %in% c("Surface_sort", "Degran_sort") ~
          str_match(sample_clean, "_([A-C])$")[, 2],
        sample_type == "DMS149" ~
          str_match(sample_clean, "^ProCAR2_DMS149_([A-C])$")[, 2],
        sample_type == "Negative_control" ~
          str_match(sample_clean, "^ProCAR2-Neg_([A-C])$")[, 2],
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
}

make_sample_parse_check <- function(long_all) {
  long_all %>%
    distinct(sample, sample_type, population, bio_rep, seq_rep) %>%
    arrange(sample_type, bio_rep, population, seq_rep)
}

summarise_sample_counts <- function(long_all) {
  long_all %>%
    group_by(sample, sample_type, population, bio_rep, seq_rep) %>%
    summarise(
      total_counts = sum(count),
      n_barcodes_detected = sum(count > 0),
      .groups = "drop"
    )
}

make_surface_long <- function(long_all, bio_reps = c("1", "2", "3")) {
  out <- long_all %>%
    filter(sample_type == "Surface_sort", bio_rep %in% bio_reps)
  
  stopifnot(!"4" %in% out$bio_rep)
  
  out
}

make_seq_wide <- function(surface_long) {
  surface_long %>%
    filter(ID != "_wt") %>%
    mutate(condition = paste0("BR", bio_rep, " - ", population)) %>%
    select(ID, Barcode, condition, seq_rep, count) %>%
    pivot_wider(
      names_from = seq_rep,
      values_from = count,
      values_fill = 0
    )
}

summarise_seq_correlations <- function(seq_wide) {
  seq_wide %>%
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
}

collapse_seq_reps <- function(surface_long) {
  surface_long %>%
    group_by(ID, Barcode, population, bio_rep) %>%
    summarise(count = sum(count), .groups = "drop") %>%
    mutate(sample = paste0("ProCAR2_", population, "_", bio_rep)) %>%
    select(ID, Barcode, sample, count) %>%
    pivot_wider(
      names_from = sample,
      values_from = count,
      values_fill = 0
    )
}

make_bio_wide <- function(counts_wide) {
  counts_wide %>%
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
    select(ID, Barcode, population, bio_rep, count) %>%
    pivot_wider(
      names_from = bio_rep,
      values_from = count,
      values_fill = 0
    )
}

summarise_bio_correlations <- function(bio_wide, stage) {
  bio_wide %>%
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
    mutate(stage = stage)
}

merge_low_neg_counts <- function(surface_combined) {
  surface_combined %>%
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
    ) %>%
    group_by(ID, Barcode, merged_sample) %>%
    summarise(count = sum(count), .groups = "drop") %>%
    pivot_wider(
      names_from = merged_sample,
      values_from = count,
      values_fill = 0
    )
}



run_tmm <- function(counts_wide, min_total_count = 10, prior_count = 1) {
  count_mat <- counts_wide %>%
    select(-ID, -Barcode) %>%
    as.matrix()
  
  rownames(count_mat) <- counts_wide$ID
  
  keep <- rowSums(count_mat) >= min_total_count
  count_mat_filt <- count_mat[keep, , drop = FALSE]
  
  y <- DGEList(counts = count_mat_filt)
  y <- calcNormFactors(y)
  
  logCPM <- cpm(y, log = TRUE, prior.count = prior_count)
  
  list(
    count_mat = count_mat,
    keep = keep,
    count_mat_filt = count_mat_filt,
    counts_filt = counts_wide %>% filter(ID %in% rownames(count_mat_filt)),
    y = y,
    logCPM = logCPM,
    tmm_df = y$samples %>%
      as.data.frame() %>%
      rownames_to_column("sample")
  )
}

make_logcpm_wide <- function(logCPM, counts_wide) {
  as.data.frame(logCPM) %>%
    rownames_to_column("ID") %>%
    left_join(
      counts_wide %>% select(ID, Barcode),
      by = "ID"
    ) %>%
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
}

classify_variants <- function(df) {
  df %>%
    mutate(
      variant_class = case_when(
        str_detect(ID, "p\\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop") ~ "Early STOP",
        str_detect(ID, "_sy") ~ "SY",
        TRUE ~ "Other"
      )
    )
}

make_dms149_counts <- function(long_all) {
  long_all %>%
    filter(sample_type == "DMS149") %>%
    group_by(ID, Barcode) %>%
    summarise(
      dms149_total_count = sum(count),
      dms149_n_seq_reps_detected = sum(count > 0),
      .groups = "drop"
    )
}


apply_barcode_filters <- function(
    surface_merged_counts,
    dms149_counts = NULL,
    filter_on_dms149_counts = TRUE,
    min_dms149_total_count = 5,
    filter_on_surface_counts = TRUE,
    min_surface_total_count = 10,
    filter_on_surface_biorep_presence = TRUE,
    min_surface_bioreps_detected = 3
) {
  out <- surface_merged_counts
  
  if (filter_on_dms149_counts) {
    stopifnot(!is.null(dms149_counts))
    
    keep_dms149 <- dms149_counts %>%
      filter(dms149_total_count >= min_dms149_total_count) %>%
      select(ID, Barcode)
    
    out <- out %>%
      semi_join(keep_dms149, by = c("ID", "Barcode"))
  }
  
  if (filter_on_surface_counts) {
    out <- out %>%
      mutate(
        surface_total_count = rowSums(across(starts_with("ProCAR2_")))
      ) %>%
      filter(surface_total_count >= min_surface_total_count) %>%
      select(-surface_total_count)
  }
  
  if (filter_on_surface_biorep_presence) {
    out <- out %>%
      mutate(
        surface_count_biorep_1 = rowSums(across(matches("_1$"))),
        surface_count_biorep_2 = rowSums(across(matches("_2$"))),
        surface_count_biorep_3 = rowSums(across(matches("_3$"))),
        surface_bioreps_detected =
          (surface_count_biorep_1 > 0) +
          (surface_count_biorep_2 > 0) +
          (surface_count_biorep_3 > 0)
      ) %>%
      filter(surface_bioreps_detected >= min_surface_bioreps_detected) %>%
      select(
        -surface_count_biorep_1,
        -surface_count_biorep_2,
        -surface_count_biorep_3,
        -surface_bioreps_detected
      )
  }
  
  out
}


apply_score_sd_filter <- function(
    score_table_norm,
    filter_on_score_sd = TRUE,
    max_score_sd = 0.375
) {
  if (!filter_on_score_sd) {
    return(score_table_norm)
  }
  
  score_table_norm %>%
    filter(is.na(sd_score) | sd_score <= max_score_sd)
}



# ============================================================
# 2. Scoring functions
# ============================================================

calculate_ssmd <- function(ssmd_stats) {
  mu_sy <- ssmd_stats$mean_score[ssmd_stats$variant_class == "SY"]
  sd_sy <- ssmd_stats$sd_score[ssmd_stats$variant_class == "SY"]
  
  mu_stop <- ssmd_stats$mean_score[ssmd_stats$variant_class == "Early STOP"]
  sd_stop <- ssmd_stats$sd_score[ssmd_stats$variant_class == "Early STOP"]
  
  (mu_sy - mu_stop) / sqrt(sd_sy^2 + sd_stop^2)
}

calculate_surface_scores <- function(logCPM, counts_wide, cell_yields) {
  cpm_df <- as.data.frame(2^logCPM) %>%
    rownames_to_column("ID") %>%
    left_join(
      counts_wide %>% select(ID, Barcode),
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
        population == "Mid" ~ 1,
        population == "High" ~ 2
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
    classify_variants()
  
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
  
  sy_mean <- control_means$sy_mean
  early_stop_mean <- control_means$early_stop_mean
  
  score_table_norm <- score_table %>%
    mutate(
      score_norm = (mean_score - early_stop_mean) / (sy_mean - early_stop_mean)
    ) %>%
    arrange(score_norm)
  
  barcode_scores_norm <- barcode_scores %>%
    mutate(
      score_norm = (score - early_stop_mean) / (sy_mean - early_stop_mean)
    )
  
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
  
  score_correlations <- barcode_summary %>%
    summarise(
      cor_lowneg_score = cor(mean_lowneg, mean_score, use = "complete.obs"),
      cor_high_score = cor(mean_high, mean_score, use = "complete.obs"),
      cor_mid_score = cor(mean_mid, mean_score, use = "complete.obs"),
      cor_score_1_minus_lowneg = cor(mean_score, 1 - mean_lowneg, use = "complete.obs")
    )
  
  ssmd_stats <- score_table_norm %>%
    filter(variant_class %in% c("SY", "Early STOP")) %>%
    group_by(variant_class) %>%
    summarise(
      mean_score = mean(score_norm, na.rm = TRUE),
      sd_score = sd(score_norm, na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )
  
  ssmd <- calculate_ssmd(ssmd_stats)
  
  list(
    score_long = score_long,
    barcode_scores = barcode_scores,
    barcode_scores_norm = barcode_scores_norm,
    barcode_summary = barcode_summary,
    score_table = score_table,
    control_means = control_means,
    score_table_norm = score_table_norm,
    control_summary = control_summary,
    score_correlations = score_correlations,
    ssmd_stats = ssmd_stats,
    ssmd = ssmd
  )
}


# ============================================================
# 3. Insertion and core-aligned variant functions
# ============================================================

summarise_insertion_scores <- function(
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

expand_to_core_aligned <- function(id) {
  seq_vec <- base_aa
  
  # WT and synonymous variants contribute the observed WT flank residues.
  if (id == "_wt" || str_detect(id, "_sy")) {
    return(tibble(
      core_pos = c(-3, -2, -1, 1, 2, 3),
      residue = c(seq_vec[1:3], seq_vec[23:25]),
      edit_type = "WT/SY"
    ))
  }
  
  # Substitution: return only the changed terminal residue.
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
  
  # Explicit deletions represented as shifted observed terminal residues.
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
  
  # N-terminal insertion: include WT W plus inserted residue(s).
  n_ins_match <- str_match(
    id,
    paste0("^p\\.Trp1_Leu2ins(", aa3, ")(?:(", aa3, "))?(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(n_ins_match[1, 1])) {
    ins <- c(
      aa3_to_aa1[[n_ins_match[1, 2]]],
      if (!is.na(n_ins_match[1, 3])) aa3_to_aa1[[n_ins_match[1, 3]]] else NULL
    )
    
    return(tibble(
      core_pos = seq(from = -3 - length(ins), to = -3),
      residue = c("W", ins),
      edit_type = "Insertion_N"
    ))
  }
  
  # C-terminal insertion: include inserted residue(s) plus WT W.
  c_ins_match <- str_match(
    id,
    paste0("^p\\.Leu24_Trp25ins(", aa3, ")(?:(", aa3, "))?(?:\\s*\\|.*)?$")
  )
  
  if (!is.na(c_ins_match[1, 1])) {
    ins <- c(
      aa3_to_aa1[[c_ins_match[1, 2]]],
      if (!is.na(c_ins_match[1, 3])) aa3_to_aa1[[c_ins_match[1, 3]]] else NULL
    )
    
    return(tibble(
      core_pos = seq(from = 3, to = 3 + length(ins)),
      residue = c(ins, "W"),
      edit_type = "Insertion_C"
    ))
  }
  
  tibble()
}

expand_core_aligned_scores <- function(score_table_norm) {
  score_table_norm %>%
    mutate(row_id = row_number()) %>%
    group_by(row_id) %>%
    group_modify(~ {
      expand_to_core_aligned(.x$ID) %>%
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
    mutate(
      core_variant = paste0(
        "c",
        if_else(core_pos > 0, paste0("+", core_pos), as.character(core_pos)),
        residue
      )
    )
}

summarise_core_variants_no_stop <- function(core_aligned_variant_scores) {
  core_aligned_variant_scores %>%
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
      mean_score_norm = mean(score_norm, na.rm = TRUE),
      median_score_norm = median(score_norm, na.rm = TRUE),
      sd_score_norm = sd(score_norm, na.rm = TRUE),
      mean_high = mean(mean_high, na.rm = TRUE),
      mean_mid = mean(mean_mid, na.rm = TRUE),
      mean_lowneg = mean(mean_lowneg, na.rm = TRUE),
      n_barcodes = n_distinct(Barcode),
      n_variants = n_distinct(ID),
      .groups = "drop"
    )
}


# ============================================================
# 4. Plotting functions
# ============================================================

plot_total_counts <- function(sample_counts) {
  sample_counts %>%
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
}

plot_seq_correlations <- function(seq_cor) {
  ggplot(seq_cor, aes(x = condition, y = correlation, fill = pair)) +
    geom_col(position = "dodge") +
    coord_flip() +
    theme_bw() +
    labs(
      x = NULL,
      y = "Pearson correlation of log10(count + 1)",
      title = "Sequencing replicate concordance: A/B/C",
      fill = "Pair"
    )
}

plot_seq_pair <- function(df, xrep, yrep) {
  ggplot(
    df,
    aes(x = log10(.data[[xrep]] + 1), y = log10(.data[[yrep]] + 1))
  ) +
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

plot_bio_correlations <- function(bio_cor, title) {
  ggplot(bio_cor, aes(x = population, y = correlation, fill = pair)) +
    geom_col(position = "dodge") +
    theme_bw() +
    labs(
      x = NULL,
      y = "Pearson correlation of log10(count + 1)",
      title = title,
      fill = "Pair"
    )
}

plot_bio_pair <- function(df, xrep, yrep, title_prefix) {
  ggplot(
    df,
    aes(x = log10(.data[[xrep]] + 1), y = log10(.data[[yrep]] + 1))
  ) +
    geom_point(alpha = 0.25, size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ population, ncol = 3) +
    theme_bw() +
    labs(
      x = paste0("Bio rep ", xrep, " log10(value + 1)"),
      y = paste0("Bio rep ", yrep, " log10(value + 1)"),
      title = paste0(title_prefix, ": ", xrep, " vs ", yrep, " excluding _wt")
    )
}

plot_tmm_factors <- function(tmm_df, title, subtitle = NULL) {
  ggplot(tmm_df, aes(x = reorder(sample, norm.factors), y = norm.factors)) +
    geom_col(fill = "grey70") +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
    coord_flip() +
    theme_bw() +
    labs(
      x = NULL,
      y = "TMM norm factor",
      title = title,
      subtitle = subtitle
    )
}

plot_score_scatter <- function(
    score_table_norm,
    filter_on_score_sd = TRUE,
    max_score_sd = 0.375
) {
  p <- ggplot(score_table_norm, aes(x = sd_score, y = score_norm)) +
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
      x = "SD of surface-expression score across BioReps",
      y = "Normalised surface-expression score",
      title = "Score versus replicate variability",
      subtitle = paste0(
        "filter_on_score_sd = ",
        filter_on_score_sd,
        "; threshold = ",
        max_score_sd
      )
    )
  
  if (filter_on_score_sd) {
    p <- p +
      geom_vline(
        xintercept = max_score_sd,
        linetype = "dashed",
        colour = "red",
        linewidth = 0.8
      )
  }
  
  p
}


plot_score_vs_dms149 <- function(score_table_norm, dms149_counts) {
  plot_df <- score_table_norm %>%
    left_join(dms149_counts, by = c("ID", "Barcode")) %>%
    mutate(
      dms149_total_count = replace_na(dms149_total_count, 0),
      dms149_n_seq_reps_detected = replace_na(dms149_n_seq_reps_detected, 0)
    )
  
  p <- ggplot(
    plot_df,
    aes(x = log10(dms149_total_count + 1), y = score_norm)
  ) +
    geom_point(alpha = 0.2, size = 0.6, colour = "grey60") +
    geom_point(
      data = filter(plot_df, variant_class == "Early STOP"),
      colour = "blue",
      alpha = 0.75,
      size = 1.2
    ) +
    geom_point(
      data = filter(plot_df, variant_class == "SY"),
      colour = "red",
      alpha = 0.75,
      size = 1.2
    ) +
    theme_bw() +
    labs(
      x = "DMS149 total barcode count, log10(count + 1)",
      y = "Normalised surface-expression score",
      title = "Surface-expression score versus DMS149 library representation",
      subtitle = paste0(
        "filter_on_dms149_counts = ",
        filter_on_dms149_counts,
        "; threshold = ",
        min_dms149_total_count
      )
    )
  
  if (filter_on_dms149_counts) {
    p <- p +
      geom_vline(
        xintercept = log10(min_dms149_total_count + 1),
        linetype = "dashed",
        colour = "red",
        linewidth = 0.8
      )
  }
  
  p
}

plot_score_vs_surface_counts <- function(score_table_norm, surface_merged_counts_unfiltered) {
  surface_counts <- surface_merged_counts_unfiltered %>%
    mutate(
      surface_total_count = rowSums(across(starts_with("ProCAR2_")))
    ) %>%
    select(ID, Barcode, surface_total_count)
  
  plot_df <- score_table_norm %>%
    left_join(surface_counts, by = c("ID", "Barcode")) %>%
    mutate(surface_total_count = replace_na(surface_total_count, 0))
  
  p <- ggplot(
    plot_df,
    aes(x = log10(surface_total_count + 1), y = score_norm)
  ) +
    geom_point(alpha = 0.2, size = 0.6, colour = "grey60") +
    geom_point(
      data = filter(plot_df, variant_class == "Early STOP"),
      colour = "blue",
      alpha = 0.75,
      size = 1.2
    ) +
    geom_point(
      data = filter(plot_df, variant_class == "SY"),
      colour = "red",
      alpha = 0.75,
      size = 1.2
    ) +
    theme_bw() +
    labs(
      x = "Surface total barcode count, log10(count + 1)",
      y = "Normalised surface-expression score",
      title = "Surface-expression score versus surface-sort representation",
      subtitle = paste0(
        "filter_on_surface_counts = ",
        filter_on_surface_counts,
        "; threshold = ",
        min_surface_total_count
      )
    )
  
  if (filter_on_surface_counts) {
    p <- p +
      geom_vline(
        xintercept = log10(min_surface_total_count + 1),
        linetype = "dashed",
        colour = "red",
        linewidth = 0.8
      )
  }
  
  p
}


plot_score_histogram <- function(df, score_col, x_lab, title, subtitle) {
  score_col <- enquo(score_col)
  
  hist_df <- df %>%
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
      aes(x = !!score_col, y = after_stat(density)),
      bins = 60,
      fill = "grey70",
      colour = "grey40",
      alpha = 0.35
    ) +
    geom_histogram(
      data = filter(hist_df, plot_class == "Early STOP"),
      aes(x = !!score_col, y = after_stat(density)),
      bins = 30,
      fill = "blue",
      alpha = 0.45
    ) +
    geom_histogram(
      data = filter(hist_df, plot_class == "_sy"),
      aes(x = !!score_col, y = after_stat(density)),
      bins = 30,
      fill = "red",
      alpha = 0.45
    ) +
    theme_bw() +
    labs(
      x = x_lab,
      y = "Density",
      title = title,
      subtitle = subtitle
    )
}


plot_insertion_heatmap <- function(
    insert_summary_full,
    fill_col = mean_score,
    aa_order,
    fill_name = "Normalised\nscore",
    title,
    subtitle,
    limits = c(0, 2),
    option = "viridis"
) {
  fill_col <- enquo(fill_col)
  
  ggplot(insert_summary_full, aes(x = ins_aa2, y = ins_aa1, fill = !!fill_col)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    coord_equal() +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 0),
      panel.grid = element_blank()
    ) +
    scale_fill_viridis_c(
      option = option,
      limits = limits,
      oob = scales::squish,
      na.value = "grey70",
      name = fill_name
    ) +
    scale_x_discrete(
      limits = rev(aa_order),
      position = "top"
    ) +
    labs(
      x = "Second inserted amino acid",
      y = "First inserted amino acid",
      title = title,
      subtitle = subtitle
    )
}

make_core_pos_labels <- function(x) {
  paste0("c", if_else(x > 0, paste0("+", x), as.character(x)))
}

plot_core_variant_heatmap <- function(
    core_variant_summary_no_stop,
    core_pos_levels,
    residue_levels,
    title,
    show_y_title = TRUE
) {
  p <- core_variant_summary_no_stop %>%
    filter(core_pos %in% core_pos_levels) %>%
    mutate(
      core_pos_label = factor(
        make_core_pos_labels(core_pos),
        levels = make_core_pos_labels(core_pos_levels)
      ),
      residue = factor(residue, levels = rev(residue_levels))
    ) %>%
    ggplot(aes(x = core_pos_label, y = residue, fill = mean_score_norm)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(aes(label = n_variants), size = 2.4) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 1,
      limits = c(0.5, 1.5),
      oob = scales::squish,
      na.value = "grey70",
      name = "Surface\nscore"
    ) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(
      x = "Position relative to core",
      y = "Residue",
      title = title
    )
  
  if (!show_y_title) {
    p <- p + theme(axis.title.y = element_blank())
  }
  
  p
}

plot_core_variant_heatmap_split <- function(
    core_variant_summary_no_stop,
    residue_levels_arg = residue_levels,
    n_core_pos_levels_arg = n_core_pos_levels,
    c_core_pos_levels_arg = c_core_pos_levels
) {
  p_n <- plot_core_variant_heatmap(
    core_variant_summary_no_stop = core_variant_summary_no_stop,
    core_pos_levels = n_core_pos_levels_arg,
    residue_levels = residue_levels_arg,
    title = "N-terminal core-aligned variants",
    show_y_title = TRUE
  )
  
  p_c <- plot_core_variant_heatmap(
    core_variant_summary_no_stop = core_variant_summary_no_stop,
    core_pos_levels = c_core_pos_levels_arg,
    residue_levels = residue_levels_arg,
    title = "C-terminal core-aligned variants",
    show_y_title = FALSE
  )
  
  p_n + p_c + patchwork::plot_layout(ncol = 2, guides = "collect") &
    theme(legend.position = "right")
}



# ============================================================
# 5. Run analysis
# ============================================================

long_all <- parse_count_table(count_file)

sample_parse_check <- make_sample_parse_check(long_all)
sample_parse_summary <- sample_parse_check %>%
  count(sample_type, bio_rep, population)

sample_counts <- summarise_sample_counts(long_all)
p_total_counts <- plot_total_counts(sample_counts)

surface_long <- make_surface_long(long_all)
surface_sample_summary <- surface_long %>%
  count(population, bio_rep, seq_rep)

seq_wide <- make_seq_wide(surface_long)
seq_cor <- summarise_seq_correlations(seq_wide)

p_seq_cor <- plot_seq_correlations(seq_cor)
p_seq_AB <- plot_seq_pair(seq_wide, "A", "B")
p_seq_AC <- plot_seq_pair(seq_wide, "A", "C")
p_seq_BC <- plot_seq_pair(seq_wide, "B", "C")

surface_combined <- collapse_seq_reps(surface_long)
surface_totals <- colSums(surface_combined[, -c(1, 2)])

bio_wide_before <- make_bio_wide(surface_combined)
bio_cor_before <- summarise_bio_correlations(
  bio_wide_before,
  "Before LowNeg merge"
)

p_bio_cor_before <- plot_bio_correlations(
  bio_cor_before,
  "Biological replicate concordance before LowNeg merge"
)

p_bio_before_12 <- plot_bio_pair(
  bio_wide_before,
  "1",
  "2",
  "Before LowNeg merge"
)

p_bio_before_13 <- plot_bio_pair(
  bio_wide_before,
  "1",
  "3",
  "Before LowNeg merge"
)

p_bio_before_23 <- plot_bio_pair(
  bio_wide_before,
  "2",
  "3",
  "Before LowNeg merge"
)

surface_merged_counts_unfiltered <- merge_low_neg_counts(surface_combined)

dms149_counts <- make_dms149_counts(long_all)

surface_merged_counts <- apply_barcode_filters(
  surface_merged_counts = surface_merged_counts_unfiltered,
  dms149_counts = dms149_counts,
  filter_on_dms149_counts = filter_on_dms149_counts,
  min_dms149_total_count = min_dms149_total_count,
  filter_on_surface_counts = filter_on_surface_counts,
  min_surface_total_count = min_surface_total_count,
  filter_on_surface_biorep_presence = filter_on_surface_biorep_presence,
  min_surface_bioreps_detected = min_surface_bioreps_detected
)

surface_total_counts <- surface_merged_counts_unfiltered %>%
  mutate(
    surface_total_count = rowSums(across(starts_with("ProCAR2_")))
  ) %>%
  select(ID, Barcode, surface_total_count)

filter_summary <- tibble(
  step = c("Before filters", "After filters"),
  n_barcodes = c(
    nrow(surface_merged_counts_unfiltered),
    nrow(surface_merged_counts)
  )
)

merged_totals <- colSums(surface_merged_counts[, -c(1, 2)])

bio_wide_after <- make_bio_wide(surface_merged_counts) %>%
  filter(population %in% c("High", "Mid", "LowNeg", "Unstained"))

bio_cor_after <- summarise_bio_correlations(
  bio_wide_after,
  "After LowNeg merge"
)

p_bio_cor_after <- plot_bio_correlations(
  bio_cor_after,
  "Biological replicate concordance after LowNeg merge"
)

p_bio_after_12 <- plot_bio_pair(
  bio_wide_after,
  "1",
  "2",
  "After LowNeg merge"
)

p_bio_after_13 <- plot_bio_pair(
  bio_wide_after,
  "1",
  "3",
  "After LowNeg merge"
)

p_bio_after_23 <- plot_bio_pair(
  bio_wide_after,
  "2",
  "3",
  "After LowNeg merge"
)

cor_comparison <- bind_rows(bio_cor_before, bio_cor_after)

surface_tmm <- run_tmm(
  surface_merged_counts,
  min_total_count = min_total_count
)

p_tmm <- plot_tmm_factors(
  surface_tmm$tmm_df,
  "TMM normalisation factors: surface-only samples"
)

log_wide <- make_logcpm_wide(
  surface_tmm$logCPM,
  surface_merged_counts
)

p_logCPM_12 <- plot_bio_pair(log_wide, "1", "2", "TMM logCPM")
p_logCPM_13 <- plot_bio_pair(log_wide, "1", "3", "TMM logCPM")
p_logCPM_23 <- plot_bio_pair(log_wide, "2", "3", "TMM logCPM")


# ----------------------------
# Surface scoring
# ----------------------------

surface_scores <- calculate_surface_scores(
  logCPM = surface_tmm$logCPM,
  counts_wide = surface_merged_counts,
  cell_yields = cell_yields
)

score_table_norm_filtered <- apply_score_sd_filter(
  score_table_norm = surface_scores$score_table_norm,
  filter_on_score_sd = filter_on_score_sd,
  max_score_sd = max_score_sd
)

# ----------------------------
# Final post-QC analysis objects
# ----------------------------

filtered_barcodes <- score_table_norm_filtered %>%
  select(ID, Barcode)

barcode_scores_norm_filtered <- surface_scores$barcode_scores_norm %>%
  semi_join(filtered_barcodes, by = c("ID", "Barcode"))

barcode_scores_filtered <- surface_scores$barcode_scores %>%
  semi_join(filtered_barcodes, by = c("ID", "Barcode"))

barcode_summary_filtered <- surface_scores$barcode_summary %>%
  semi_join(filtered_barcodes, by = c("ID", "Barcode"))

control_summary_filtered <- score_table_norm_filtered %>%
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

score_correlations_filtered <- barcode_summary_filtered %>%
  summarise(
    cor_lowneg_score = cor(mean_lowneg, mean_score, use = "complete.obs"),
    cor_high_score = cor(mean_high, mean_score, use = "complete.obs"),
    cor_mid_score = cor(mean_mid, mean_score, use = "complete.obs"),
    cor_score_1_minus_lowneg = cor(mean_score, 1 - mean_lowneg, use = "complete.obs")
  )

ssmd_stats_filtered <- score_table_norm_filtered %>%
  filter(variant_class %in% c("SY", "Early STOP")) %>%
  group_by(variant_class) %>%
  summarise(
    mean_score = mean(score_norm, na.rm = TRUE),
    sd_score = sd(score_norm, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

ssmd_filtered <- calculate_ssmd(ssmd_stats_filtered)


score_sd_filter_summary <- tibble(
  step = c("Before score SD filter", "After score SD filter"),
  n_barcodes = c(
    nrow(surface_scores$score_table_norm),
    nrow(score_table_norm_filtered)
  )
)


# QC-only unfiltered scoring used to visualise filter behaviour
# Set min_total_count = 0 so the QC plot starts from the merged unfiltered table.
surface_tmm_unfiltered_qc <- run_tmm(
  surface_merged_counts_unfiltered,
  min_total_count = 0
)

surface_scores_unfiltered_qc <- calculate_surface_scores(
  logCPM = surface_tmm_unfiltered_qc$logCPM,
  counts_wide = surface_merged_counts_unfiltered,
  cell_yields = cell_yields
)


# ----------------------------
# N- and C-terminal two-amino-acid insertion summaries
# ----------------------------

filtered_barcodes <- score_table_norm_filtered %>%
  select(ID, Barcode)

barcode_scores_norm_filtered <- surface_scores$barcode_scores_norm %>%
  semi_join(filtered_barcodes, by = c("ID", "Barcode"))

insert_nterm <- summarise_insertion_scores(
  barcode_scores_norm = barcode_scores_norm_filtered,
  score_col = "score_norm",
  ins_pattern = n_ins_pattern,
  aa_order = aa_order
)

insert_cterm <- summarise_insertion_scores(
  barcode_scores_norm = barcode_scores_norm_filtered,
  score_col = "score_norm",
  ins_pattern = c_ins_pattern,
  aa_order = aa_order
)


p_score_vs_dms149 <- plot_score_vs_dms149(
  score_table_norm = surface_scores_unfiltered_qc$score_table_norm,
  dms149_counts = dms149_counts
)


p_score_vs_surface_counts <- plot_score_vs_surface_counts(
  score_table_norm = surface_scores_unfiltered_qc$score_table_norm,
  surface_merged_counts_unfiltered = surface_merged_counts_unfiltered
)

# ----------------------------
# Score plots
# ----------------------------

p_score_scatter <- plot_score_scatter(
  score_table_norm = surface_scores$score_table_norm,
  filter_on_score_sd = filter_on_score_sd,
  max_score_sd = max_score_sd
)

p_score_hist <- plot_score_histogram(
  score_table_norm_filtered,
  score_norm,
  "Normalised surface-expression score",
  "Distribution of normalised barcode scores",
  "Early STOP mean = 0; _sy mean = 1"
)

p_insert_nterm_heatmap <- plot_insertion_heatmap(
  insert_nterm$insert_summary_full,
  fill_col = mean_score,
  aa_order = aa_order,
  fill_name = "Normalised\nscore",
  title = "Surface-expression scores for Trp1_Leu2 two-amino-acid insertions",
  subtitle = "N-terminal 2Ins; Surface sort only; BioReps 1–3",
  limits = c(0, 1.5),
  option = "viridis"
)

p_insert_cterm_heatmap <- plot_insertion_heatmap(
  insert_cterm$insert_summary_full,
  fill_col = mean_score,
  aa_order = aa_order,
  fill_name = "Normalised\nscore",
  title = "Surface-expression scores for Leu24_Trp25 two-amino-acid insertions",
  subtitle = "C-terminal 2Ins; Surface sort only; BioReps 1–3",
  limits = c(0, 1.5),
  option = "viridis"
)

p_insert_nterm_cterm_heatmaps <-
  p_insert_nterm_heatmap +
  p_insert_cterm_heatmap +
  patchwork::plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "right")




# ----------------------------
# Core-aligned terminal variant summaries and heatmaps
# ----------------------------

core_aligned_variant_scores <- expand_core_aligned_scores(
  score_table_norm_filtered
)

core_variant_summary_no_stop <- summarise_core_variants_no_stop(
  core_aligned_variant_scores
)

p_core_variant_heatmap_split <- plot_core_variant_heatmap_split(
  core_variant_summary_no_stop
)

# ============================================================
# 6. Exports
# ============================================================

write_csv(surface_combined, "surface_counts_seqreps_collapsed.csv")
write_csv(surface_merged_counts, "surface_counts_LowNeg_merged.csv")
write_csv(cor_comparison, "surface_bio_replicate_correlations_before_after_LowNeg.csv")
write_csv(filter_summary, "surface_barcode_filter_summary.csv")
write_csv(dms149_counts, "dms149_barcode_counts_collapsed.csv")

write_csv(barcode_scores_filtered, "surface_barcode_scores_by_biorep.csv")
write_csv(barcode_summary_filtered, "surface_barcode_scores_summary.csv")
write_csv(score_table_norm_filtered, "surface_barcode_scores_normalised.csv")
write_csv(control_summary_filtered, "surface_score_control_summary.csv")
write_csv(ssmd_stats_filtered, "surface_score_ssmd_control_stats.csv")
write_csv(score_sd_filter_summary, "surface_score_sd_filter_summary.csv")
write_csv(surface_total_counts,"surface_total_barcode_counts_unfiltered.csv")


write_csv(core_aligned_variant_scores, "surface_core_aligned_variant_scores.csv")
write_csv(core_variant_summary_no_stop, "surface_core_variant_summary_no_stop.csv")

write_csv(insert_nterm$insert_by_biorep, "surface_nterm_2ins_scores_by_biorep.csv")
write_csv(insert_nterm$insert_summary, "surface_nterm_2ins_scores_summary.csv")
write_csv(insert_nterm$replication_check, "surface_nterm_2ins_internal_replication_check.csv")

write_csv(insert_cterm$insert_by_biorep, "surface_cterm_2ins_scores_by_biorep.csv")
write_csv(insert_cterm$insert_summary, "surface_cterm_2ins_scores_summary.csv")
write_csv(insert_cterm$replication_check, "surface_cterm_2ins_internal_replication_check.csv")

# ============================================================
# 7. Print key plots interactively as needed
# ============================================================

# ----------------------------
# Total count and sequencing replicate QC
# ----------------------------

p_total_counts
p_seq_cor
p_seq_AB
p_seq_AC
p_seq_BC

# ----------------------------
# Biological replicate concordance before/after LowNeg merge
# ----------------------------

p_bio_cor_before
p_bio_before_12
p_bio_before_13
p_bio_before_23

p_bio_cor_after
p_bio_after_12
p_bio_after_13
p_bio_after_23

# ----------------------------
# TMM normalisation and post-normalisation logCPM concordance
# ----------------------------

p_tmm
p_logCPM_12
p_logCPM_13
p_logCPM_23



# ----------------------------
# Score plots
# ----------------------------


p_score_vs_dms149
p_score_vs_surface_counts
p_score_scatter
p_score_hist

# ============================================================
# Save downstream-ready analysis object
# ============================================================
surface_biorep_presence <- surface_merged_counts_unfiltered %>%
  mutate(
    surface_count_biorep_1 = rowSums(across(matches("_1$"))),
    surface_count_biorep_2 = rowSums(across(matches("_2$"))),
    surface_count_biorep_3 = rowSums(across(matches("_3$"))),
    surface_bioreps_detected =
      (surface_count_biorep_1 > 0) +
      (surface_count_biorep_2 > 0) +
      (surface_count_biorep_3 > 0)
  ) %>%
  select(
    ID, Barcode,
    surface_count_biorep_1,
    surface_count_biorep_2,
    surface_count_biorep_3,
    surface_bioreps_detected
  )

surface_analysis <- list(
  settings = list(
    count_file = count_file,
    min_total_count = min_total_count,
    filter_on_dms149_counts = filter_on_dms149_counts,
    min_dms149_total_count = min_dms149_total_count,
    filter_on_surface_counts = filter_on_surface_counts,
    min_surface_total_count = min_surface_total_count,
    filter_on_surface_biorep_presence = filter_on_surface_biorep_presence,
    min_surface_bioreps_detected = min_surface_bioreps_detected,
    filter_on_score_sd = filter_on_score_sd,
    max_score_sd = max_score_sd,
    aa_order = aa_order,
    residue_levels = residue_levels,
    n_core_pos_levels = n_core_pos_levels,
    c_core_pos_levels = c_core_pos_levels,
    base_seq = base_seq,
    core_start = core_start,
    core_end = core_end
  ),
  
  qc = list(
    sample_parse_summary = sample_parse_summary,
    surface_sample_summary = surface_sample_summary,
    sample_counts = sample_counts,
    seq_cor = seq_cor,
    bio_cor_before = bio_cor_before,
    bio_cor_after = bio_cor_after,
    cor_comparison = cor_comparison,
    filter_summary = filter_summary,
    score_sd_filter_summary = score_sd_filter_summary,
    dms149_counts = dms149_counts,
    surface_total_counts = surface_total_counts,
    surface_biorep_presence = surface_biorep_presence
  ),
  
  scores = list(
    surface_scores = surface_scores,
    score_table_norm_filtered = score_table_norm_filtered,
    barcode_scores_norm_filtered = barcode_scores_norm_filtered,
    barcode_scores_filtered = barcode_scores_filtered,
    barcode_summary_filtered = barcode_summary_filtered,
    control_summary_filtered = control_summary_filtered,
    score_correlations_filtered = score_correlations_filtered,
    ssmd_stats_filtered = ssmd_stats_filtered,
    ssmd_filtered = ssmd_filtered
  ),
  
  counts = list(
    surface_combined = surface_combined,
    surface_merged_counts = surface_merged_counts,
    surface_merged_counts_unfiltered = surface_merged_counts_unfiltered
  )
)

write_csv(surface_biorep_presence, "surface_biorep_presence_unfiltered.csv")
saveRDS(surface_analysis, "surface_analysis_qc_scoring_objects.rds")

# ----------------------------
# Heatmaps
# ----------------------------

p_core_variant_heatmap_split

p_insert_nterm_heatmap
p_insert_cterm_heatmap
p_insert_nterm_cterm_heatmaps

# ============================================================
# 8. Print key summaries
# ============================================================

sample_parse_summary
surface_sample_summary
surface_totals
merged_totals


score_correlations_filtered
surface_scores$control_means
control_summary_filtered
ssmd_stats_filtered
ssmd_filtered
