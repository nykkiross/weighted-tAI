
# =================================
# SEPARATE vs COMBINED tRNA POOLS
# ntAI, ctAI, wtAI
# =================================
suppressPackageStartupMessages({
  library(tidyverse)
})

## -----------------------
# Paths (EDIT AS NEEDED)
# -----------------------
design_path        <- "/file/path/to/design.csv" #document containing the sample design for your experiment

# Original organism-specific tRNA pool results
ntai_separate <- "/file/path/to/ntAI_gene_ALL.csv"
ctai_separate <- "/file/path/to/ctAI_gene_ALL.csv"
wtai_separate <- "/file/path/to/wtAI_gene_ALL.csv"

# Combined host + phage tRNA pool results
ntai_combined <- "/file/path/to/ntAI_gene_COMBINED_ALL.csv"
ctai_combined <- "/file/path/to/wtAI_gene_COMBINED_ALL.csv"
wtai_combined <- "/file/path/to/ctAI_gene_COMBINED_ALL.csv"

out_dir <- "/file/path/to/tAI_separate_vs_combined"

stats_dir <- file.path(out_dir, "statistics")
plot_dir1 <- file.path(out_dir, "timecourse plots")
plot_dir2 <- file.path(out_dir, "delta plots")

dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir1, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir2, recursive = TRUE, showWarnings = FALSE)


# =================================
# 1) Load design and all tAI files
# =================================
design <- readr::read_csv(design_path, show_col_types = FALSE)
stopifnot("sample" %in% names(design))

design <- design %>%
  mutate(sample = as.character(sample)) %>%
  filter(condition == "I")

read_tai <- function(path, metric_name, pool_name) {
  
  df <- readr::read_csv(path, show_col_types = FALSE)
  
  stopifnot(all(c("sample", "genome", "cds_uid", "tAI") %in% names(df)))
  
  df %>%
    transmute(
      sample = as.character(sample),
      genome = as.character(genome),
      cds_uid = as.character(cds_uid),
      metric = metric_name,
      pool = pool_name,
      tAI = as.numeric(tAI)
    )
}

tai_all <- bind_rows(
  read_tai(ntai_separate, "ntAI", "Separate"),
  read_tai(ctai_separate, "ctAI", "Separate"),
  read_tai(wtai_separate, "wtAI", "Separate"),
  read_tai(ntai_combined, "ntAI", "Combined"),
  read_tai(ctai_combined, "ctAI", "Combined"),
  read_tai(wtai_combined, "wtAI", "Combined")
) %>%
  inner_join(design, by = "sample") %>%
  mutate(
    genome_type = genome,
    condition = as.character(condition),
    time = as.numeric(as.character(time)),
    media_temp = paste0(media, temp)
  ) %>%
  filter(
    !is.na(genome_type),
    is.finite(tAI))

# Ensure one observation per gene/sample/metric/pool
duplicate_check <- tai_all %>%
  dplyr::count(sample, genome, cds_uid, metric, pool) %>%
  filter(n > 1)

if (nrow(duplicate_check) > 0) {
  stop("Duplicate gene/sample/metric/pool rows found. Check duplicate_check.csv.")
}

# =====================================
# 2) Pair separate and combined values
# =====================================
tai_paired <- tai_all %>%
  select(
    sample, genome, genome_type, cds_uid,
    metric, condition, media, temp, time,
    media_temp, pool, tAI
  ) %>%
  pivot_wider(
    names_from = pool,
    values_from = tAI
  ) %>%
  filter(is.finite(Separate), is.finite(Combined)) %>%
  mutate(
    delta_tAI = Combined - Separate,
    abs_delta_tAI = abs(delta_tAI)
  )

write_csv(
  tai_paired,
  file.path(stats_dir, "01_paired_gene_values.csv")
)

tai_plot <- tai_paired %>%
  pivot_longer(
    cols = c(Separate, Combined),
    names_to = "pool",
    values_to = "tAI"
  )

cat("Paired observations:\n")
print(tai_paired %>% dplyr::count(genome_type, metric))

# =============================================
# 3) Helper functions for statistical analyses
# =============================================
# paired Wilcoxon
paired_pool_test <- function(df) {
  
  n <- nrow(df)
  
  result <- tibble(
    n_pairs = n,
    mean_separate = if (n) mean(df$Separate) else NA_real_,
    mean_combined = if (n) mean(df$Combined) else NA_real_,
    median_separate = if (n) median(df$Separate) else NA_real_,
    median_combined = if (n) median(df$Combined) else NA_real_,
    sd_separate = if (n > 1) sd(df$Separate) else NA_real_,
    sd_combined = if (n > 1) sd(df$Combined) else NA_real_,
    mean_delta = if (n) mean(df$delta_tAI) else NA_real_,
    median_delta = if (n) median(df$delta_tAI) else NA_real_,
    statistic = NA_real_,
    p_value = NA_real_
  )
  
  if (n < 3) return(result)
  
  test <- suppressWarnings(
    wilcox.test(
      df$Combined,
      df$Separate,
      paired = TRUE,
      exact = FALSE
    )
  )
  
  result %>%
    mutate(
      statistic = unname(test$statistic),
      p_value = test$p.value
    )
}

# ========================
# 4) Pairwise Comparisons
# ========================
overall_stats <- tai_paired %>%
  group_by(genome_type, metric, cds_uid) %>%
  summarise(
    Separate = mean(Separate),
    Combined = mean(Combined),
    delta_tAI = mean(delta_tAI),
    .groups = "drop"
  ) %>%
  group_by(genome_type, metric) %>%
  group_modify(~ paired_pool_test(.x)) %>%
  ungroup() %>%
  mutate(
    comparison = "Combined vs Separate",
    p_adj_BH = p.adjust(p_value, method = "BH")
  )

write_csv(
  overall_stats,
  file.path(stats_dir, "02_overall_pool_comparisons.csv")
)


# ==================================
# 5) Pool Comparisons per timepoint
# ==================================
timepoint_stats <- tai_paired %>%
  group_by(
    genome_type, metric, condition,
    media, temp, media_temp, time
  ) %>%
  group_modify(~ paired_pool_test(.x)) %>%
  ungroup() %>%
  mutate(
    p_adj_BH = p.adjust(p_value, method = "BH")
  )

write_csv(
  timepoint_stats,
  file.path(stats_dir, "03_pool_comparisons_by_timepoint.csv")
)

# ==========================
# 6) Descriptive Statistics
# ==========================
summary_stats <- tai_plot %>%
  group_by(
    genome_type, metric, pool,
    condition, media, temp, media_temp, time
  ) %>%
  summarise(
    n = n(),
    mean_tAI = mean(tAI),
    median_tAI = median(tAI),
    sd_tAI = sd(tAI),
    min_tAI = min(tAI),
    q1_tAI = quantile(tAI, 0.25),
    q3_tAI = quantile(tAI, 0.75),
    max_tAI = max(tAI),
    .groups = "drop"
  )

write_csv(
  summary_stats,
  file.path(stats_dir, "04_descriptive_statistics.csv")
)

global_summary <- tai_plot %>%
  group_by(genome_type, metric, pool, condition) %>%
  summarise(
    n = n(),
    mean_tAI = mean(tAI, na.rm = TRUE),
    median_tAI = median(tAI, na.rm = TRUE),
    sd_tAI = sd(tAI, na.rm = TRUE),
    min_tAI = min(tAI, na.rm = TRUE),
    q1_tAI = quantile(tAI, 0.25, na.rm = TRUE),
    q3_tAI = quantile(tAI, 0.75, na.rm = TRUE),
    max_tAI = max(tAI, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  global_summary,
  file.path(stats_dir, "05_global_descriptive_statistics.csv")
)

# ==============
# VISUALIZATION
# ==============

pool_colors <- c(
  "Separate" = "#1b9e77",
  "Combined" = "#7570b3"
)

metric_order <- c("ntAI", "ctAI", "wtAI")

media_temp_order <- unique(paste0(design$media, design$temp))

tai_plot <- tai_plot %>%
  mutate(
    metric = factor(metric, levels = metric_order),
    pool = factor(pool, levels = c("Separate", "Combined")),
    media_temp = factor(media_temp, levels = media_temp_order)
  )

# =========================
# 1) Timecourse line plots
# =========================
timecourse <- tai_plot %>%
  group_by(
    sample, genome_type, metric, pool,
    condition, media_temp, time
  ) %>%
  summarise(
    mean_tAI = mean(tAI),
    median_tAI = median(tAI),
    .groups = "drop"
  ) %>%
  group_by(
    genome_type, metric, pool,
    condition, media_temp, time
  ) %>%
  summarise(
    mean_tAI = mean(mean_tAI),
    median_tAI = median(median_tAI),
    .groups = "drop"
  )

for (org in c("host", "phage")) {
  
  plot_data <- timecourse %>%
    filter(genome_type == org)
  
  p <- ggplot(
    plot_data,
    aes(
      x = time,
      y = mean_tAI,
      color = pool,
      group = pool
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2) +
    facet_grid(metric ~ media_temp, scales = "free_y") +
    scale_color_manual(values = pool_colors) +
    theme_bw(base_size = 12) +
    labs(
      title = paste(org, "tAI: Separate vs Combined Pools"),
      x = "Time",
      y = "Mean tAI",
      color = "tRNA Pool"
    )
  
  ggsave(
    file.path(plot_dir1, paste0(org, "_pool_timecourse.png")),
    p, width = 15, height = 7,
    dpi = 200
  )
}

# ==========================
# 2) DELTA tAI TIMECOURSES
# Combined minus Separate
# ==========================
delta_timecourse <- tai_paired %>%
  group_by(
    sample, genome_type, metric,
    condition, media_temp, time
  ) %>%
  summarise(
    mean_delta = mean(delta_tAI),
    median_delta = median(delta_tAI),
    .groups = "drop"
  ) %>%
  mutate(
    media_temp = factor(media_temp, levels = media_temp_order),
    metric = factor(metric, levels = metric_order)
  )

metric_colors <- c(
  "ntAI" = "#1b9e77",
  "wtAI" = "#7570b3",
  "ctAI" = "#d95f02"
)

for (org in c("host", "phage")) {
  
  p <- delta_timecourse %>%
    filter(genome_type == org) %>%
    ggplot(aes(time, mean_delta, color = metric, group = metric)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2) +
    scale_color_manual(values = metric_colors) +
    facet_wrap(~ media_temp, scales = "free_x") +
    theme_bw(base_size = 12) +
    labs(
      title = paste(org, "Change in tAI with Combined Pool"),
      x = "Time",
      y = "Combined - Separate tAI",
      color = "Metric"
    )
  
  ggsave(
    file.path(plot_dir3, paste0(org, "_delta_timecourse.png")),
    p, width = 13, height = 7,
    dpi = 200
  )
}

cat(
  "\nSEPARATE vs COMBINED ANALYSIS COMPLETE!\n",
  "Statistics:", stats_dir, "\n",
  "Plots:", out_dir, "\n"
)

