# ===========================================================================
# COMPARING ALL tAI VARIANTS (tAI, ntAI, wtAI, and ctAI) COMBINED tRNA POOL
# ===========================================================================

# =============================================
# Compare ALL tAI variants across ALL samples
# regular tAI (old, unweighted/unweighted)
# ntAI (weighted demand, unweighted supply)
# wtAI (weighted demand, weighted supply)
# ctAI (unweighted demand, weighted supply)
# =============================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(tidyr)
  library(purrr)
})

# -----------------------
# Paths (EDIT AS NEEDED)
# -----------------------
design_path        <- "/file/path/to/design.csv" #document containing the sample design for your experiment

# legacy "regular tAI" inputs - assumes tAI has already been calculated and has the columns "genome", "cds_uid", "tAI" and "raw_tAI"
# to calculate, use the "formal tAI" script from github.com/nykkiross/codon-usage
old_phage_tai_csv <- "/file/path/to/phage_tAI_combined.csv"
old_host_tai_csv  <- "/file/path/to/host_tAI_combined.csv"

# per-sample gene-level outputs for weighted metrics
ntai_csv <- "/file/path/to/ntAI_gene_COMBINED_ALL.csv"
wtai_csv <- "/file/path/to/wtAI_gene_COMBINED_ALL.csv"
ctai_csv <- "/file/path/to/ctAI_gene_COMBINED_ALL.csv"

out_dir         <- "/file/path/to/combined_pool" #output directory - ensure this is different than the separate pools to avoid overwriting files
out_all_wide    <- file.path(out_dir, "tAI_combined_compare_ALL.csv")
out_all_long    <- file.path(out_dir, "tAI_combined_compare_long_ALL.csv")
out_summary     <- file.path(out_dir, "tAI_combined_compare_summary.csv")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------
# Helper functions
# -----------------
make_gene_key <- function(genome, cds_uid) {
  paste0(genome, "|", cds_uid)
}

safe_read_gene_tai <- function(path, metric_name, sample_id) {
  if (!file.exists(path)) {
    warning("Missing file: ", path)
    return(tibble())
  }
  df <- readr::read_csv(path, show_col_types = FALSE) %>%
    filter(sample == sample_id)
  stopifnot(all(c("genome","cds_uid") %in% names(df)))
  
  if (!"tAI" %in% names(df)) stop("No tAI column in: ", path)
  
  df %>%
    mutate(
      locus_tag  = if ("locus_tag"  %in% names(.)) as.character(locus_tag)  else NA_character_,
      tAI     = suppressWarnings(as.numeric(tAI)),
      raw_tAI = if ("raw_tAI" %in% names(.)) suppressWarnings(as.numeric(raw_tAI)) else NA_real_,
      gene_key = make_gene_key(genome, cds_uid),
      metric   = metric_name
    ) %>%
    transmute(genome, cds_uid, gene_key, locus_tag, metric, tAI, raw_tAI)
}

# ======================================
# 1) Load design and original tAI files
# ======================================
design <- readr::read_csv(design_path, show_col_types = FALSE)
stopifnot("sample" %in% names(design))

design <- design %>%
  mutate(sample = as.character(sample)) %>%
  filter(condition == "I")

samples <- unique(design$sample)

old_tai_baseline <- bind_rows(
  read.csv(old_host_tai_csv, stringsAsFactors = FALSE),
  read.csv(old_phage_tai_csv, stringsAsFactors = FALSE)
) %>%
  mutate(
    gene_key = make_gene_key(genome, cds_uid),
    metric = "tAI"
  ) %>%
  distinct(genome, gene_key, .keep_all = TRUE)

cat("Baseline combined tAI rows:", nrow(old_tai_baseline), "\n")

# =============================================================
# 2) Loop samples: load ntAI/wtAI/ctAI and compare to baseline
# =============================================================
ntai_all <- safe_read_gene_tai(ntai_csv, "ntAI")
wtai_all <- safe_read_gene_tai(wtai_csv, "wtAI")
ctai_all <- safe_read_gene_tai(ctai_csv, "ctAI")

all_wide <- list()
all_long <- list()

for (s in samples) {
  
  meta <- design %>% filter(sample == s) %>% slice(1)
  meta_cols <- setdiff(names(meta), "sample")
  
  ntai <- ntai_all %>%
    filter(.data$sample == s) %>%
    select(-sample)
  
  wtai <- wtai_all %>%
    filter(.data$sample == s) %>%
    select(-sample)
  
  ctai <- ctai_all %>%
    filter(.data$sample == s) %>%
    select(-sample)
  
  long_s <- bind_rows(
    old_tai_baseline %>%
      select(genome, gene_key, locus_tag, metric, tAI, raw_tAI),
    ntai, wtai, ctai
  ) %>%
    tidyr::crossing(meta)
  
  long_s <- long_s %>%
    group_by(
      sample, genome, gene_key,
      across(all_of(meta_cols)), metric
    ) %>%
    summarise(
      locus_tag = {
        x <- na.omit(locus_tag)
        if (length(x)) first(x) else NA_character_
      },
      tAI = mean(tAI, na.rm = TRUE),
      raw_tAI = mean(raw_tAI, na.rm = TRUE),
      .groups = "drop"
    )
  
  wide_s <- long_s %>%
    pivot_wider(
      id_cols = c(sample, genome, gene_key, all_of(meta_cols)),
      names_from = metric,
      values_from = c(tAI, raw_tAI),
      names_glue = "{metric}_{.value}"
    ) %>%
    mutate(
      ntAI_minus_tAI = ntAI_tAI - tAI_tAI,
      wtAI_minus_ntAI = wtAI_tAI - ntAI_tAI,
      ctAI_minus_tAI = ctAI_tAI - tAI_tAI,
      wtAI_minus_ctAI = wtAI_tAI - ctAI_tAI
    )
  
  write.csv(
    wide_s,
    file.path(out_dir, paste0("tAI_compare_", s, ".csv")),
    row.names = FALSE
  )
  
  all_wide[[s]] <- wide_s
  all_long[[s]] <- long_s
}

all_wide_df <- bind_rows(all_wide)
all_long_df <- bind_rows(all_long)

write.csv(all_wide_df, out_all_wide, row.names = FALSE)
write.csv(all_long_df, out_all_long, row.names = FALSE)

# ===========================================
# 3) Summary stats (coverage + correlations)
# ===========================================
cor_safe <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  if (sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])
}

summary_df <- all_wide_df %>%
  group_by(sample, genome) %>%
  summarise(
    n_total = n(),
    n_pair_tAI_ntAI = sum(
      is.finite(tAI_tAI) & is.finite(ntAI_tAI)
    ),
    n_pair_tAI_wtAI = sum(
      is.finite(tAI_tAI) & is.finite(wtAI_tAI)
    ),
    n_pair_tAI_ctAI = sum(
      is.finite(tAI_tAI) & is.finite(ctAI_tAI)
    ),
    sd_ntAI = sd(ntAI_tAI, na.rm = TRUE),
    sd_wtAI = sd(wtAI_tAI, na.rm = TRUE),
    cor_tAI_ntAI = cor_safe(tAI_tAI, ntAI_tAI),
    cor_tAI_wtAI = cor_safe(tAI_tAI, wtAI_tAI),
    cor_tAI_ctAI = cor_safe(tAI_tAI, ctAI_tAI),
    .groups = "drop"
  )

write.csv(summary_df, out_summary, row.names = FALSE)

cat(
  "DONE.\nWrote:\n",
  out_all_wide, "\n",
  out_all_long, "\n",
  out_summary, "\n"
)


# =====================
# STATISTICAL ANALYSES
# =====================
library(tidyverse)
library(broom)

# ====================================================
# 1) Load comparison data and define helper functions
# ====================================================
input_file <- "/file/path/to/tAI_combined_compare_long_ALL.csv"
output_dir <- "/file/path/to/tAI_combined_stats_outputs"

dir.create(output_dir, showWarnings = FALSE)

tai_long <- all_long_df %>%
  mutate(
    tAI_variant = metric,
    tAI_value = tAI,
    media_temp = paste0(media, temp),
    genome_type = genome,
    condition = as.character(condition),
    time = as.numeric(time)
  ) %>%
  filter(!is.na(tAI_value))

tai_stats <- tai_long

tai_stats %>%
  dplyr::count(genome_type, tAI_variant)

# multiple pairwise Wilcoxon
clean_paired_test <- function(df, group_col, value_col, id_cols, comparisons) {
  
  map_dfr(comparisons, function(comp) {
    
    g1 <- comp[1]
    g2 <- comp[2]
    
    wide_df <- df %>%
      filter(.data[[group_col]] %in% c(g1, g2)) %>%
      select(all_of(id_cols), all_of(group_col), all_of(value_col)) %>%
      distinct() %>%
      pivot_wider(
        names_from = all_of(group_col),
        values_from = all_of(value_col)
      ) %>%
      drop_na(all_of(c(g1, g2)))
    
    if (nrow(wide_df) < 3) {
      return(tibble(
        comparison = paste(g1, "vs", g2),
        metric_1 = g1,
        metric_2 = g2,
        n_pairs = nrow(wide_df),
        mean_metric_1 = NA_real_,
        median_metric_1 = NA_real_,
        sd_metric_1 = NA_real_,
        mean_metric_2 = NA_real_,
        median_metric_2 = NA_real_,
        sd_metric_2 = NA_real_,
        mean_diff = NA_real_,
        median_diff = NA_real_,
        test_used = "paired Wilcoxon",
        statistic = NA_real_,
        p_value = NA_real_
      ))
    }
    
    wilcox_result <- wilcox.test(
      wide_df[[g1]],
      wide_df[[g2]],
      paired = TRUE,
      exact = FALSE
    )
    
    tibble(
      comparison = paste(g1, "vs", g2),
      metric_1 = g1,
      metric_2 = g2,
      n_pairs = nrow(wide_df),
      mean_metric_1 = mean(wide_df[[g1]], na.rm = TRUE),
      median_metric_1 = median(wide_df[[g1]], na.rm = TRUE),
      sd_metric_1 = sd(wide_df[[g1]], na.rm = TRUE),
      mean_metric_2 = mean(wide_df[[g2]], na.rm = TRUE),
      median_metric_2 = median(wide_df[[g2]], na.rm = TRUE),
      sd_metric_2 = sd(wide_df[[g2]], na.rm = TRUE),
      mean_diff = mean(wide_df[[g1]] - wide_df[[g2]], na.rm = TRUE),
      median_diff = median(wide_df[[g1]] - wide_df[[g2]], na.rm = TRUE),
      test_used = "paired Wilcoxon",
      statistic = unname(wilcox_result[["statistic"]]),
      p_value = wilcox_result[["p.value"]]
    )
  }) %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
}

# individual paired Wilcoxon
paired_two_group_test <- function(df, group_col, value_col, id_cols, g1, g2) {
  
  wide_df <- df %>%
    filter(.data[[group_col]] %in% c(g1, g2)) %>%
    select(all_of(id_cols), all_of(group_col), all_of(value_col)) %>%
    pivot_wider(
      names_from = all_of(group_col),
      values_from = all_of(value_col)
    ) %>%
    drop_na(all_of(c(g1, g2)))
  
  if (nrow(wide_df) < 3) {
    return(tibble(
      comparison = paste(g1, "vs", g2),
      metric_1 = g1,
      metric_2 = g2,
      n_pairs = nrow(wide_df),
      mean_metric_1 = NA_real_,
      median_metric_1 = NA_real_,
      sd_metric_1 = NA_real_,
      mean_metric_2 = NA_real_,
      median_metric_2 = NA_real_,
      sd_metric_2 = NA_real_,
      mean_diff = NA_real_,
      median_diff = NA_real_,
      test_used = "paired Wilcoxon",
      statistic = NA_real_,
      p_value = NA_real_
    ))
  }
  
  test <- wilcox.test(
    wide_df[[g1]],
    wide_df[[g2]],
    paired = TRUE,
    exact = FALSE
  )
  
  tibble(
    n_pairs = nrow(wide_df),
    median_diff = median(wide_df[[g1]] - wide_df[[g2]], na.rm = TRUE),
    mean_diff = mean(wide_df[[g1]] - wide_df[[g2]], na.rm = TRUE),
    statistic = unname(test$statistic),
    p_value = test$p.value
  )
}

# unpaired Wilcoxon
unpaired_two_group_test <- function(df, group_col, value_col, g1, g2) {
  
  test_df <- df %>%
    filter(.data[[group_col]] %in% c(g1, g2)) %>%
    drop_na(all_of(value_col))
  
  n1 <- sum(test_df[[group_col]] == g1)
  n2 <- sum(test_df[[group_col]] == g2)
  
  if (n1 < 3 || n2 < 3) {
    return(tibble(
      group1 = g1,
      group2 = g2,
      n_group1 = n1,
      n_group2 = n2,
      mean_group1 = NA_real_,
      mean_group2 = NA_real_,
      median_group1 = NA_real_,
      median_group2 = NA_real_,
      mean_diff = NA_real_,
      median_diff = NA_real_,
      higher_mean_group = NA_character_,
      higher_median_group = NA_character_,
      statistic = NA_real_,
      p_value = NA_real_
    ))
  }
  
  wilcox_result <- wilcox.test(
    test_df[[value_col]][test_df[[group_col]] == g1],
    test_df[[value_col]][test_df[[group_col]] == g2],
    paired = FALSE,
    exact = FALSE
  )
  
  mean_g1 <- mean(test_df[[value_col]][test_df[[group_col]] == g1], na.rm = TRUE)
  mean_g2 <- mean(test_df[[value_col]][test_df[[group_col]] == g2], na.rm = TRUE)
  median_g1 <- median(test_df[[value_col]][test_df[[group_col]] == g1], na.rm = TRUE)
  median_g2 <- median(test_df[[value_col]][test_df[[group_col]] == g2], na.rm = TRUE)
  
  mean_diff <- mean_g1 - mean_g2
  median_diff <- median_g1 - median_g2
  
  tibble(
    group1 = g1,
    group2 = g2,
    n_group1 = n1,
    n_group2 = n2,
    mean_group1 = mean_g1,
    mean_group2 = mean_g2,
    median_group1 = median_g1,
    median_group2 = median_g2,
    mean_diff = mean_diff,
    median_diff = median_diff,
    higher_mean_group = case_when(
      mean_diff > 0 ~ g1,
      mean_diff < 0 ~ g2,
      TRUE ~ "equal"
    ),
    higher_median_group = case_when(
      median_diff > 0 ~ g1,
      median_diff < 0 ~ g2,
      TRUE ~ "equal"
    ),
    statistic = unname(wilcox_result[["statistic"]]),
    p_value = wilcox_result[["p.value"]]
  )
}

# ===========================================
# 2) Pairwise comparisons among tAI variants
# ===========================================
variant_comparisons <- list(
  c("tAI", "ntAI"),
  c("tAI", "wtAI"),
  c("tAI", "ctAI"),
  c("ntAI", "wtAI"),
  c("ntAI", "ctAI"),
  c("wtAI", "ctAI")
)

variant_pairwise_stats <- clean_paired_test(
  df = tai_stats,
  group_col = "tAI_variant",
  value_col = "tAI_value",
  id_cols = c("sample", "condition", "media", "temp", "time", "genome_type", "gene_key"),
  comparisons = variant_comparisons
)

write_csv(
  variant_pairwise_stats,
  file.path(output_dir, "01A_pairwise_tAI_variant_comparisons_ALL_combined.csv")
)

variant_pairwise_stats_by_sample <- tai_stats %>%
  group_by(sample, genome_type, condition, media, temp, time) %>%
  group_modify(~ clean_paired_test(
    df = .x,
    group_col = "tAI_variant",
    value_col = "tAI_value",
    id_cols = c("gene_key"),
    comparisons = variant_comparisons
  )) %>%
  ungroup() %>%
  mutate(
    p_adj_BH_global = p.adjust(p_value, method = "BH")
  )

write_csv(
  variant_pairwise_stats_by_sample,
  file.path(output_dir, "01B_pairwise_tAI_variant_comparisons_by_sample_combined.csv")
)

variant_pairwise_by_genome <- tai_stats %>%
  group_by(genome_type) %>%
  group_modify(~ clean_paired_test(
    df = .x,
    group_col = "tAI_variant",
    value_col = "tAI_value",
    
    id_cols = c(
      "sample",
      "condition",
      "media",
      "temp",
      "time",
      "gene_key"
    ),
    
    comparisons = variant_comparisons
  )) %>%
  ungroup()

write_csv(
  variant_pairwise_by_genome,
  file.path(output_dir, "01C_pairwise_tAI_variant_comparisons_by_genome_combined.csv")
)

# ==================================
# 3) Sample Summary for all Metrics
# ==================================
sample_variant_summary <- tai_stats %>%
  group_by(
    sample, genome_type, condition, media, temp, time, tAI_variant
  ) %>%
  summarise(
    n_genes = n(),
    mean_tAI = mean(tAI_value, na.rm = TRUE),
    median_tAI = median(tAI_value, na.rm = TRUE),
    sd_tAI = sd(tAI_value, na.rm = TRUE),
    min_tAI = min(tAI_value, na.rm = TRUE),
    q1_tAI = quantile(tAI_value, 0.25, na.rm = TRUE),
    q3_tAI = quantile(tAI_value, 0.75, na.rm = TRUE),
    max_tAI = max(tAI_value, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  sample_variant_summary,
  file.path(output_dir, "02_per_sample_tAI_variant_summary_combined.csv")
)


# =========================================================================
# 4) Phage consecutive timepoint comparisons by condition weighted metrics
# =========================================================================
phage_timepoint_stats <- tai_stats %>%
  filter(
    genome_type == "phage",
    tAI_variant %in% c("ntAI", "wtAI", "ctAI")
  ) %>%
  group_by(tAI_variant, media_temp, media, temp) %>%
  group_modify(~ {
    
    times <- sort(unique(.x$time))
    
    if (length(times) < 2) {
      return(tibble())
    }
    
    map_dfr(seq_along(times[-1]), function(i) {
      
      t1 <- times[i]
      t2 <- times[i + 1]
      
      temp_df <- .x %>%
        filter(time %in% c(t1, t2)) %>%
        mutate(time_comp = paste0("T", time))
      
      result <- paired_two_group_test(
        df = temp_df,
        group_col = "time_comp",
        value_col = "tAI_value",
        id_cols = c("gene_key"),
        g1 = paste0("T", t2),
        g2 = paste0("T", t1)
      )
      
      result %>%
        mutate(
          comparison = paste0("T", t2, "_vs_T", t1),
          time_1 = t1,
          time_2 = t2
        )
    })
  }) %>%
  ungroup() %>%
  mutate(
    test = "paired Wilcoxon by phage gene",
    p_adj_BH = p.adjust(p_value, method = "BH")
  )

write_csv(
  phage_timepoint_stats,
  file.path(output_dir, "03_phage_consecutive_timepoint_comparisons_combined.csv")
)

# ==============================================================
# 5) Phage vs host at each timepoint/condition weighted metrics
# ==============================================================
phage_vs_host_stats <- tai_stats %>%
  filter(
    tAI_variant %in% c("ntAI", "wtAI", "ctAI"),
    genome_type %in% c("phage", "host")
  ) %>%
  group_by(tAI_variant, media_temp, media, temp, time) %>%
  group_modify(~ unpaired_two_group_test(
    df = .x,
    group_col = "genome_type",
    value_col = "tAI_value",
    g1 = "Sf14",
    g2 = "CFS100"
  )) %>%
  ungroup() %>%
  mutate(
    comparison = "phage_vs_host",
    test_used = "unpaired Wilcoxon rank-sum",
    p_adj_BH = p.adjust(p_value, method = "BH")
  )

write_csv(
  phage_vs_host_stats,
  file.path(output_dir, "04_phage_vs_host_by_condition_timepoint_combined.csv")
)

# =========================
# 6) Summary Statistics
# =========================
summary_stats <- tai_stats %>%
  filter(tAI_variant %in% c("ntAI", "wtAI", "ctAI")) %>%
  group_by(
    tAI_variant, genome_type, condition,
    media_temp, media, temp, time
  ) %>%
  summarise(
    n = n(),
    mean_tAI = mean(tAI_value, na.rm = TRUE),
    median_tAI = median(tAI_value, na.rm = TRUE),
    sd_tAI = sd(tAI_value, na.rm = TRUE),
    min_tAI = min(tAI_value, na.rm = TRUE),
    max_tAI = max(tAI_value, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  summary_stats,
  file.path(output_dir, "05_summary_stats_by_variant_condition_timepoint_combined.csv")
)

# ==============
# VISUALIZATION
# ==============
library(tidyverse)
library(pheatmap)

plot_dir <- "/file/path/to/combined_tAI_plots"
dir.create(plot_dir, showWarnings = FALSE)

dir.create(file.path(plot_dir, "01_metric_comparisons"), showWarnings = FALSE)
dir.create(file.path(plot_dir, "02_phage_timecourse"), showWarnings = FALSE)
dir.create(file.path(plot_dir, "03_phage_vs_host"), showWarnings = FALSE)

metrics_to_plot <- c("tAI", "ntAI", "ctAI", "wtAI")
weighted_metrics <- c("ntAI", "ctAI", "wtAI")

media_temp_order <- unique(paste0(design$media, design$temp))

metric_colors <- c(
  "tAI" = "#999999",
  "ntAI" = "#1b9e77",
  "wtAI" = "#7570b3",
  "ctAI" = "#d95f02"
)

genome_colors <- c(
  "host" = "#fb8072",
  "phage" = "#bebada"
)

# =================================================
# 1) Make the tAI stats data amenable to plotting
# =================================================
tai_plot <- tai_stats %>%
  mutate(
    tAI_variant = factor(tAI_variant, levels = metrics_to_plot),
    tAI_value = as.numeric(tAI_value),
    media_temp = paste0(media, temp),
    media_temp = factor(media_temp, levels = media_temp_order),
    genome_type = genome,
    condition = as.character(condition),
    time = as.numeric(time)
  ) %>%
  filter(
    !is.na(tAI_value),
    tAI_variant %in% metrics_to_plot
  )

tai_plot_z <- tai_plot %>%
  group_by(tAI_variant) %>%
  mutate(tAI_z = as.numeric(scale(tAI_value))) %>%
  ungroup()

# sample summaries
sample_summary <- tai_plot %>%
  group_by(
    sample, genome_type, condition,
    media, temp, media_temp, time,
    tAI_variant
  ) %>%
  summarise(
    n_genes = n(),
    mean_tAI = mean(tAI_value, na.rm = TRUE),
    median_tAI = median(tAI_value, na.rm = TRUE),
    sd_tAI = sd(tAI_value, na.rm = TRUE),
    .groups = "drop"
  )

sample_summary_z <- tai_plot_z %>%
  group_by(
    sample, genome_type, condition,
    media, temp, media_temp, time,
    tAI_variant
  ) %>%
  summarise(
    n_genes = n(),
    mean_tAI_z = mean(tAI_z, na.rm = TRUE),
    median_tAI_z = median(tAI_z, na.rm = TRUE),
    .groups = "drop"
  )


# =======================================
# 2) Paired violin plots for all metrics
# =======================================
p_violin_all <- ggplot(
  tai_plot,
  aes(x = tAI_variant, y = tAI_value, fill = tAI_variant)
) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  facet_wrap(~ genome_type, scales = "free_y") +
  scale_fill_manual(values = metric_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Distribution of tAI Metric Values",
    x = "tAI Metric",
    y = "tAI Value",
    fill = "Metric"
  )

ggsave(
  file.path(plot_dir, "01_metric_comparisons", "paired_violin_all_metrics_by_genome.pdf"),
  p_violin_all,
  width = 8, height = 5
)

p_violin_conditions <- tai_plot %>%
  filter(tAI_variant %in% weighted_metrics) %>%
  ggplot(aes(x = tAI_variant, y = tAI_value, fill = tAI_variant)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.7) +
  facet_grid(genome_type ~ media_temp, scales = "free_y") +
  scale_fill_manual(values = metric_colors) +
  theme_bw(base_size = 11) +
  labs(
    title = "ntAI, wtAI, and ctAI Distributions by Condition",
    x = "tAI Metric",
    y = "tAI Value",
    fill = "Metric"
  )

ggsave(
  file.path(plot_dir, "01_metric_comparisons", "paired_violin_weighted_metrics_by_condition.pdf"),
  p_violin_conditions,
  width = 14, height = 6
)

# ===============================================
# 3) Phage timecourse plots for weighted metrics
# ===============================================
phage_metric_timecourse <- sample_summary %>%
  filter(
    genome_type == "phage",
    tAI_variant %in% weighted_metrics
  ) %>%
  group_by(media_temp, media, temp, time, tAI_variant) %>%
  summarise(
    mean_tAI = mean(mean_tAI, na.rm = TRUE),
    median_tAI = median(median_tAI, na.rm = TRUE),
    sd_tAI = sd(mean_tAI, na.rm = TRUE),
    .groups = "drop"
  )

p_phage_metrics_all <- ggplot(
  phage_metric_timecourse,
  aes(
    x = time,
    y = mean_tAI,
    color = tAI_variant,
    group = tAI_variant
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.2) +
  facet_wrap(~ media_temp, scales = "free_x") +
  scale_color_manual(values = metric_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Phage tAI Metrics Over Infection",
    x = "Time",
    y = "Mean tAI",
    color = "Metric"
  )

ggsave(
  file.path(plot_dir, "02_phage_timecourse", "phage_metric_timecourse_all_conditions.pdf"),
  p_phage_metrics_all,
  width = 12, height = 7
)

# =================================================
# 4) Phage vs host timecourse for weighted metrics
# =================================================
phage_host_timecourse <- sample_summary %>%
  filter(
    tAI_variant %in% weighted_metrics,
    genome_type %in% c("phage", "host")
  ) %>%
  group_by(tAI_variant, media_temp, time, genome_type) %>%
  summarise(
    mean_tAI = mean(mean_tAI, na.rm = TRUE),
    median_tAI = median(median_tAI, na.rm = TRUE),
    .groups = "drop"
  )

p_phage_host <- ggplot(
  phage_host_timecourse,
  aes(x = time, y = mean_tAI, color = genome_type, group = genome_type)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_grid(tAI_variant ~ media_temp, scales = "free_y") +
  scale_color_manual(values = genome_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Phage vs Host tAI During Infection",
    x = "Time",
    y = "Mean tAI",
    color = "Genome"
  )

ggsave(
  file.path(plot_dir, "03_phage_vs_host", "phage_vs_host_timecourse_by_metric.pdf"),
  p_phage_host,
  width = 14, height = 7
)

# ========================================================
# 5) Z-scored version of phage vs. host timecourse plots
# ========================================================
phage_host_z_timecourse <- sample_summary_z %>%
  filter(
    tAI_variant %in% weighted_metrics,
    genome_type %in% c("Sf14", "CFS100")
  ) %>%
  group_by(tAI_variant, media_temp, time, genome_type) %>%
  summarise(
    mean_tAI_z = mean(mean_tAI_z, na.rm = TRUE),
    .groups = "drop"
  )

p_phage_host_z <- ggplot(
  phage_host_z_timecourse,
  aes(x = time, y = mean_tAI_z, color = genome_type, group = genome_type)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_grid(tAI_variant ~ media_temp) +
  scale_color_manual(values = genome_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "Phage vs Host tAI, Z-scored Within Metric",
    x = "Time",
    y = "Mean z-scored tAI",
    color = "Genome"
  )

ggsave(
  file.path(plot_dir, "03_phage_vs_host", "phage_vs_host_timecourse_zscore_by_metric.pdf"),
  p_phage_host_z,
  width = 14, height = 7
)

