# ============================================================
# ProCAR2 barcode DMS: surface-sort QC, filtering, and scoring
# ============================================================
# Purpose:
#   Process barcode count data from the ProCAR2 surface-expression
#   sort and generate QC plots, filtered barcode-level scores, and
#   a downstream-ready RDS object for variant parsing and heatmaps.
#
# Workflow:
#   1. Parse the raw barcode count table and classify samples as:
#        - DMS149 input/library
#        - negative controls
#        - surface-sort samples, BioReps 1–3
#        - degranulation BioRep 4, excluded from surface analysis
#
#   2. Collapse sequencing replicates A/B/C within each surface-sort
#      population and biological replicate.
#
#   3. Merge Low and Neg bins into LowNeg for surface-expression scoring.
#
#   4. Apply pre-scoring barcode-level representation filters:
#        - minimum DMS149 input/library count
#        - minimum total surface-sort count
#        - presence across required number of surface BioReps
#
#   5. Run TMM normalisation within each sorted population (High, Mid,
#      LowNeg, Unstained) across BioReps, and convert counts to logCPM.
#
#      For each population independently:
#        - a DGEList is constructed using only BioRep samples from that bin
#        - TMM normalisation factors are estimated to correct for
#          sequencing depth and composition bias between BioReps
#        - counts are converted to logCPM using these within-population
#          scaling factors
#
#      This approach aligns biological replicates within each bin while
#      preserving true differences in barcode abundance between bins
#      (which are later used for scoring).
#
#      Normalisation is therefore applied:
#        - within populations → to improve replicate concordance
#        - not across populations → to avoid imposing a “most features
#          unchanged” assumption that is violated by sorting
#
#      The resulting logCPM matrix retains the original sample structure
#      and is used as input for downstream surface-expression scoring.
#
#   6. Calculate BioRep-level and barcode-level surface-expression
#      scores from High/Mid/LowNeg bins, weighted by sorted cell yields.
#
#      For each barcode within each BioRep:
#        - logCPM values are converted back to linear-scale abundance
#        - abundance is multiplied by the number of cells sorted into
#          each bin (High, Mid, LowNeg) to account for unequal sampling
#
#      A per-BioRep score is then computed as a weighted average of bin
#      positions:
#        - LowNeg = 0 (non-/low-expressing)
#        - Mid    = 1 (intermediate)
#        - High   = 2 (high-expressing)
#
#        score = Σ (fractional abundance in bin × bin value)
#
#      where fractional abundance is defined within each BioRep:
#        fraction_bin = abundance_bin / Σ(abundance across bins)
#
#      This formulation makes the score:
#        - invariant to sequencing depth within a BioRep
#        - sensitive to redistribution of a variant across bins
#
#      Barcode-level summary statistics are then calculated across BioReps:
#        - mean_score: average surface-expression score
#        - sd_score: variability across BioReps (used for QC filtering)
#        - mean_high / mean_mid / mean_lowneg: average bin occupancy
#
#      Scores are subsequently normalised using internal controls:
#        - early STOP variants define the baseline (mean = 0)
#        - synonymous variants define the reference (mean = 1)
#
#      This produces a final, interpretable scale where:
#        - 0 ≈ non-expressing variants
#        - 1 ≈ wild-type-like expression
#        - >1 ≈ enhanced surface expression
#
#   7. Apply an optional post-scoring barcode filter based on maximum
#      BioRep-to-BioRep score SD.
#
#   8. Re-normalise the final filtered scores using filtered internal
#      controls:
#        - early STOP mean = 0
#        - synonymous variant mean = 1
#
#   9. Generate QC plots for:
#        - total sample counts
#        - sequencing replicate concordance
#        - biological replicate concordance before/after LowNeg merge
#        - TMM normalisation factors
#        - post-normalisation logCPM concordance
#        - score behaviour versus DMS149 and surface counts
#        - score variability and final score distribution
#
#   10. Run an additional unfiltered QC-only scoring pass to visualise
#       how DMS149 and surface-count filters affect score behaviour.
#
# Outputs:
#   - QC/scoring CSV files
#   - filtered barcode score tables
#   - diagnostic filter summaries
#   - surface_analysis_qc_scoring_objects.rds for downstream
#     variant parsing, summaries, and heatmap generation
# ============================================================


# install.packages("BiocManager")
# BiocManager::install("edgeR")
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

filter_on_surface_counts <- TRUE
min_surface_total_count <- 100

filter_on_surface_biorep_presence <- TRUE
min_surface_bioreps_detected <- 3

filter_on_score_sd <- TRUE
max_score_sd <- 0.375

# ----------------------------
# Downstream variant/heatmap settings saved into RDS
# These are not used directly by this QC script, but are kept so
# 02_surface_variant_heatmaps.R can inherit a consistent configuration.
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

residue_levels <- c(
  "H", "K", "R", "D", "E", "N", "Q", "P", "G", "S",
  "T", "C", "M", "A", "I", "L", "V", "F", "W", "Y"
)

base_seq <- "WLTVALILGIFLGTFIAFWVVYLLW"
core_start <- 4
core_end <- 22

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
  
  # ---- 1. Build count matrix ----
  count_mat <- counts_wide %>%
    select(-ID, -Barcode) %>%
    as.matrix()
  
  rownames(count_mat) <- counts_wide$ID
  
  # ---- 2. Apply global barcode filter (unchanged logic) ----
  keep <- rowSums(count_mat) >= min_total_count
  count_mat_filt <- count_mat[keep, , drop = FALSE]
  
  # ---- 3. Parse sample metadata (CRITICAL for grouping) ----
  sample_info <- tibble(sample = colnames(count_mat_filt)) %>%
    mutate(
      population = stringr::str_match(sample, "^ProCAR2_([^_]+)_")[, 2]
    )
  
  populations <- unique(sample_info$population)
  
  # ---- 4. Run TMM within each population ----
  logCPM_list <- list()
  tmm_list <- list()
  
  for (pop in populations) {
    
    pop_samples <- sample_info %>%
      filter(population == pop) %>%
      pull(sample)
    
    sub_mat <- count_mat_filt[, pop_samples, drop = FALSE]
    
    # Skip if only one sample (cannot normalise)
    if (ncol(sub_mat) == 1) {
      y_sub <- DGEList(counts = sub_mat)
      y_sub$samples$norm.factors <- 1
    } else {
      y_sub <- DGEList(counts = sub_mat)
      y_sub <- calcNormFactors(y_sub)
    }
    
    logCPM_sub <- cpm(y_sub, log = TRUE, prior.count = prior_count)
    
    logCPM_list[[pop]] <- logCPM_sub
    tmm_list[[pop]] <- y_sub$samples %>%
      as.data.frame() %>%
      rownames_to_column("sample")
  }
  
  # ---- 5. Recombine matrices (IMPORTANT: preserve column order) ----
  logCPM <- do.call(cbind, logCPM_list)
  logCPM <- logCPM[, colnames(count_mat_filt), drop = FALSE]
  
  tmm_df <- bind_rows(tmm_list)
  
  # ---- 6. Return same structure as before ----
  list(
    count_mat = count_mat,
    keep = keep,
    count_mat_filt = count_mat_filt,
    counts_filt = counts_wide %>% filter(ID %in% rownames(count_mat_filt)),
    y = NULL,  # no single global DGEList anymore
    logCPM = logCPM,
    tmm_df = tmm_df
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

make_surface_total_counts <- function(surface_merged_counts_unfiltered) {
  surface_merged_counts_unfiltered %>%
    mutate(surface_total_count = rowSums(across(starts_with("ProCAR2_")))) %>%
    select(ID, Barcode, surface_total_count)
}

make_surface_biorep_presence <- function(surface_merged_counts_unfiltered) {
  surface_merged_counts_unfiltered %>%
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
      mutate(surface_total_count = rowSums(across(starts_with("ProCAR2_")))) %>%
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

make_filtered_score_outputs <- function(surface_scores, score_table_norm_filtered) {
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
  
  list(
    filtered_barcodes = filtered_barcodes,
    barcode_scores_norm_filtered = barcode_scores_norm_filtered,
    barcode_scores_filtered = barcode_scores_filtered,
    barcode_summary_filtered = barcode_summary_filtered,
    control_summary_filtered = control_summary_filtered,
    score_correlations_filtered = score_correlations_filtered,
    ssmd_stats_filtered = ssmd_stats_filtered,
    ssmd_filtered = ssmd_filtered
  )
}

# ============================================================
# 3. QC plotting functions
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

plot_score_vs_dms149 <- function(
    score_table_norm,
    dms149_counts,
    filter_on_dms149_counts = TRUE,
    min_dms149_total_count = 5
) {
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

plot_score_vs_surface_counts <- function(
    score_table_norm,
    surface_merged_counts_unfiltered,
    filter_on_surface_counts = TRUE,
    min_surface_total_count = 50
) {
  surface_counts <- make_surface_total_counts(surface_merged_counts_unfiltered)
  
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

# ============================================================
# 4. Run QC and scoring analysis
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

p_bio_before_12 <- plot_bio_pair(bio_wide_before, "1", "2", "Before LowNeg merge")
p_bio_before_13 <- plot_bio_pair(bio_wide_before, "1", "3", "Before LowNeg merge")
p_bio_before_23 <- plot_bio_pair(bio_wide_before, "2", "3", "Before LowNeg merge")

surface_merged_counts_unfiltered <- merge_low_neg_counts(surface_combined)
dms149_counts <- make_dms149_counts(long_all)
surface_total_counts <- make_surface_total_counts(surface_merged_counts_unfiltered)
surface_biorep_presence <- make_surface_biorep_presence(surface_merged_counts_unfiltered)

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

surface_biorep_presence_filtered <- surface_biorep_presence %>%
  semi_join(surface_merged_counts, by = c("ID", "Barcode"))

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

p_bio_after_12 <- plot_bio_pair(bio_wide_after, "1", "2", "After LowNeg merge")
p_bio_after_13 <- plot_bio_pair(bio_wide_after, "1", "3", "After LowNeg merge")
p_bio_after_23 <- plot_bio_pair(bio_wide_after, "2", "3", "After LowNeg merge")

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

# Apply SD filter first, then re-anchor filtered scores so:
#   early STOP mean = 0
#   _sy mean = 1

score_table_filtered_raw <- apply_score_sd_filter(
  score_table_norm = surface_scores$score_table,
  filter_on_score_sd = filter_on_score_sd,
  max_score_sd = max_score_sd
)

filtered_control_means <- score_table_filtered_raw %>%
  summarise(
    sy_mean = mean(mean_score[variant_class == "SY"], na.rm = TRUE),
    early_stop_mean = mean(mean_score[variant_class == "Early STOP"], na.rm = TRUE)
  )

score_table_norm_filtered <- score_table_filtered_raw %>%
  mutate(
    score_norm = (mean_score - filtered_control_means$early_stop_mean) /
      (filtered_control_means$sy_mean - filtered_control_means$early_stop_mean)
  ) %>%
  arrange(score_norm)

filtered_score_outputs <- make_filtered_score_outputs(
  surface_scores = surface_scores,
  score_table_norm_filtered = score_table_norm_filtered
)

filtered_barcodes <- filtered_score_outputs$filtered_barcodes
barcode_scores_filtered <- filtered_score_outputs$barcode_scores_filtered

barcode_scores_norm_filtered <- barcode_scores_filtered %>%
  mutate(
    score_norm = (score - filtered_control_means$early_stop_mean) /
      (filtered_control_means$sy_mean - filtered_control_means$early_stop_mean)
  )

barcode_summary_filtered <- filtered_score_outputs$barcode_summary_filtered
control_summary_filtered <- filtered_score_outputs$control_summary_filtered
score_correlations_filtered <- filtered_score_outputs$score_correlations_filtered
ssmd_stats_filtered <- filtered_score_outputs$ssmd_stats_filtered
ssmd_filtered <- filtered_score_outputs$ssmd_filtered

score_sd_filter_summary <- tibble(
  step = c("Before score SD filter", "After score SD filter"),
  n_barcodes = c(
    nrow(surface_scores$score_table_norm),
    nrow(score_table_norm_filtered)
  )
)

# ----------------------------
# QC-only unfiltered scoring used to visualise filter behaviour
# Set min_total_count = 0 so the QC plot starts from the merged unfiltered table.
# ----------------------------

surface_tmm_unfiltered_qc <- run_tmm(
  surface_merged_counts_unfiltered,
  min_total_count = 0
)

surface_scores_unfiltered_qc <- calculate_surface_scores(
  logCPM = surface_tmm_unfiltered_qc$logCPM,
  counts_wide = surface_merged_counts_unfiltered,
  cell_yields = cell_yields
)

p_score_vs_dms149 <- plot_score_vs_dms149(
  score_table_norm = surface_scores_unfiltered_qc$score_table_norm,
  dms149_counts = dms149_counts,
  filter_on_dms149_counts = filter_on_dms149_counts,
  min_dms149_total_count = min_dms149_total_count
)

p_score_vs_surface_counts <- plot_score_vs_surface_counts(
  score_table_norm = surface_scores_unfiltered_qc$score_table_norm,
  surface_merged_counts_unfiltered = surface_merged_counts_unfiltered,
  filter_on_surface_counts = filter_on_surface_counts,
  min_surface_total_count = min_surface_total_count
)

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

# ============================================================
# 5. Exports
# ============================================================

write_csv(sample_parse_summary, "surface_sample_parse_summary.csv")
write_csv(surface_sample_summary, "surface_sample_summary.csv")
write_csv(sample_counts, "surface_sample_counts.csv")

write_csv(surface_combined, "surface_counts_seqreps_collapsed.csv")
write_csv(surface_merged_counts, "surface_counts_LowNeg_merged_filtered.csv")
write_csv(surface_merged_counts_unfiltered, "surface_counts_LowNeg_merged_unfiltered.csv")
write_csv(surface_total_counts, "surface_total_barcode_counts_unfiltered.csv")
write_csv(surface_biorep_presence, "surface_biorep_presence_unfiltered.csv")
write_csv(surface_biorep_presence_filtered, "surface_biorep_presence_filtered.csv")

write_csv(seq_cor, "surface_seqrep_correlations.csv")
write_csv(bio_cor_before, "surface_biorep_correlations_before_LowNeg.csv")
write_csv(bio_cor_after, "surface_biorep_correlations_after_LowNeg.csv")
write_csv(cor_comparison, "surface_bio_replicate_correlations_before_after_LowNeg.csv")

write_csv(filter_summary, "surface_barcode_filter_summary.csv")
write_csv(score_sd_filter_summary, "surface_score_sd_filter_summary.csv")
write_csv(dms149_counts, "dms149_barcode_counts_collapsed.csv")

write_csv(barcode_scores_filtered, "surface_barcode_scores_by_biorep_filtered.csv")
write_csv(barcode_summary_filtered, "surface_barcode_scores_summary_filtered.csv")
write_csv(score_table_norm_filtered, "surface_barcode_scores_normalised_filtered.csv")
write_csv(control_summary_filtered, "surface_score_control_summary_filtered.csv")
write_csv(score_correlations_filtered, "surface_score_correlations_filtered.csv")
write_csv(ssmd_stats_filtered, "surface_score_ssmd_control_stats_filtered.csv")

# ============================================================
# 6. Save downstream-ready analysis object
# ============================================================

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
    surface_biorep_presence = surface_biorep_presence,
    surface_biorep_presence_filtered = surface_biorep_presence_filtered
  ),
  
  scores = list(
    surface_scores = surface_scores,
    filtered_control_means = filtered_control_means,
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

saveRDS(surface_analysis, "surface_analysis_qc_scoring_objects.rds")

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
