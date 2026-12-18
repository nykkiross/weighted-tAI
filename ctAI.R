# ===================================================
# ctAI - unweighted RSCU + supply-weighted tRNA pool
# ===================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(tibble)
})

# -----------------------
# Paths (EDIT AS NEEDED)
# -----------------------
rscu_csv           <- "/file/path/to/RSCU_unweighted_per_gene.csv"     #must include genome, cds_uid, codon, RSCU (and ideally locus_tag, protein_id)
merged_counts_path <- "/file/path/to/merged_counts_ALL.csv" #document with all counts for all samples
design_path        <- "/file/path/to/design.csv" #document containing the sample design for your experiment
trna_meta_path     <- "/file/path/to/tRNA_meta.csv" #tRNA metadata (genome, locus tag, anticodon, tRNA_type (what amino acid))

out_dir            <- "/file/path/to/ctAI_by_sample" #output directory
out_gene_all       <- "/file/path/to/ctAI_gene_ALL.csv" #gene level output for separate tRNA pool
out_genome_all     <- "/file/path/to/ctAI_genome_ALL.csv" #genome level output for separate tRNA pool

out_gene_combined <- "/file/path/to/ctAI_gene_COMBINED_ALL.csv" #gene level output for combined tRNA pool
out_genome_combined <- "/file/path/to/ctAI_genome_COMBINED_ALL.csv" #genome level output for combined tRNA pool

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# =====================================================================
# 1) Load unweighted RSCU (GenBank-derived), merged counts, and design
# =====================================================================
rscu_long <- readr::read_csv(rscu_csv, show_col_types = FALSE)

stopifnot(all(c("genome","cds_uid","codon","RSCU") %in% names(rscu_long)))

# normalize codon formatting just in case
rscu_long <- rscu_long %>%
  mutate(codon = tolower(gsub("\\s+", "", codon)))

counts <- readr::read_csv(merged_counts_path, show_col_types = FALSE)
stopifnot("GeneID" %in% names(counts))

design <- readr::read_csv(design_path, show_col_types = FALSE)
stopifnot("sample" %in% names(design))

design <- design %>%
  mutate(
    sample = as.character(sample),
    count_col = sample
  ) %>%
  filter(count_col %in% names(counts))

stopifnot(nrow(design) > 0)
stopifnot(!anyDuplicated(design$count_col))

# =============================================
# 2) Load tRNA metadata and normalize gene IDs
# =============================================
tRNA_meta <- read.csv(trna_meta_path, stringsAsFactors = FALSE) %>%
  mutate(
    genome    = as.character(genome),
    locus_tag = as.character(locus_tag),
    anticodon = toupper(as.character(anticodon)),
    tRNA_type = as.character(tRNA_type)
  )
stopifnot(all(c("genome","locus_tag","anticodon") %in% names(tRNA_meta)))

#normalizing helps make sure the identifiers from both sources (count data and tRNA metadata) match
normalize_gene_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("^gene-", "", x)
  x
}

tRNA_meta <- tRNA_meta %>%
  mutate(locus_tag = normalize_gene_id(locus_tag))

# =======================================
# 3) PRECOMPUTE tRNA CPM for all samples
# =======================================
counts_norm <- counts %>%
  transmute(
    locus_tag = normalize_gene_id(GeneID),
    across(all_of(design$count_col), as.numeric)
  )

counts_trna <- counts_norm %>%
  semi_join(tRNA_meta %>% distinct(locus_tag), by = "locus_tag")

counts_trna_long <- counts_trna %>%
  pivot_longer(
    cols = all_of(design$count_col),
    names_to = "count_col",
    values_to = "count"
  ) %>%
  left_join(design %>% select(sample, count_col), by = "count_col")

lib_sizes <- counts %>%
  summarise(across(all_of(design$count_col), ~sum(as.numeric(.x), na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "count_col", values_to = "lib_size") %>%
  left_join(design %>% select(sample, count_col), by = "count_col")

counts_trna_long <- counts_trna_long %>%
  left_join(lib_sizes %>% select(sample, lib_size), by = "sample") %>%
  mutate(CPM = if_else(lib_size > 0, count / lib_size * 1e6, 0))

trna_expr_all <- tRNA_meta %>%
  inner_join(counts_trna_long %>% select(sample, locus_tag, CPM),
             by = "locus_tag") %>%
  transmute(sample, genome, locus_tag, anticodon, tRNA_type, CPM)

cat("Precomputed trna_expr_all rows:", nrow(trna_expr_all), "\n")

# ==========================================================
# 4) Build anticodon dictionaries per sample (w_j = sum CPM)
# ==========================================================
build_anticodon_dicts <- function(trna_expr_long) {
  trna_w_by_anticodon <- trna_expr_long %>%
    group_by(genome, anticodon) %>%
    summarise(w_j = sum(CPM, na.rm = TRUE), .groups = "drop")
  
  anticodon_dicts <- trna_w_by_anticodon %>%
    split(.$genome) %>%
    map(~ setNames(.x$w_j, .x$anticodon))
  
  anticodon_dicts <- map(anticodon_dicts, function(d) {
    if (is.null(d)) return(d)
    names(d) <- toupper(names(d))
    d
  })
  
  anticodon_dicts
}

build_combined_anticodon_dicts <- function(trna_expr_long) {
  combined_supply <- trna_expr_long %>%
    group_by(anticodon) %>%
    summarise(w_j = sum(CPM, na.rm = TRUE), .groups = "drop")
  
  combined_dict <- setNames(
    combined_supply$w_j,
    combined_supply$anticodon
  )
  genomes <- c("host", "phage")
  
  setNames(rep(list(combined_dict), length(genomes)), genomes)
}


# ==================================================
# 5) Helper functions and ctAI calculation function
# ==================================================
reverse_complement_3 <- function(x) {
  x <- tolower(x)
  x <- chartr("acgt", "tgca", x)
  toupper(paste0(substr(x, 3, 3),
                 substr(x, 2, 2),
                 substr(x, 1, 1)))
}

reverse_complement_vec <- function(x) {
  stopifnot(all(nchar(x) == 3))
  vapply(x, reverse_complement_3, character(1))
}

ctai_calc <- function(
    rscu_data,
    anticodon_dicts,
    epsilon = 1e-6,
    min_weight = 1e-4,
    normalize_supply = TRUE
) {
  stopifnot(all(c("genome","cds_uid","codon","RSCU") %in% colnames(rscu_data)))
  
  has_lt  <- "locus_tag"  %in% names(rscu_data)
  has_pid <- "protein_id" %in% names(rscu_data)
  
  max_supply <- NULL
  if (normalize_supply) {
    max_supply <- purrr::map_dbl(anticodon_dicts, ~ suppressWarnings(max(.x, na.rm = TRUE)))
  }
  
  rscu_data2 <- rscu_data %>%
    mutate(
      anticodon = toupper(reverse_complement_vec(codon)),
      supply_raw = purrr::map2_dbl(genome, anticodon, ~ {
        dict <- anticodon_dicts[[.x]]
        if (is.null(dict)) return(NA_real_)
        val <- dict[.y]
        if (is.na(val)) NA_real_ else as.numeric(val)
      }),
      supply = case_when(
        is.na(supply_raw) ~ NA_real_,
        normalize_supply  ~ supply_raw / max_supply[genome],
        TRUE              ~ supply_raw
      ),
      tAI_weight = (RSCU + epsilon) * pmax(supply, min_weight)
    )
  
  rscu_data2$tAI_weight[is.na(rscu_data2$tAI_weight)] <- min_weight
  
  gene_tai <- rscu_data2 %>%
    group_by(genome, cds_uid) %>%
    summarise(
      locus_tag  = if (has_lt)  first(locus_tag)  else NA_character_,
      protein_id = if (has_pid) first(protein_id) else NA_character_,
      raw_tAI = exp(mean(log(pmax(tAI_weight, min_weight)), na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    group_by(genome) %>%
    mutate(tAI = raw_tAI / max(raw_tAI, na.rm = TRUE)) %>%
    ungroup()
  
  genome_tai <- gene_tai %>%
    group_by(genome) %>%
    summarise(
      mean_raw_tAI = mean(raw_tAI, na.rm = TRUE),
      mean_tAI     = mean(tAI, na.rm = TRUE),
      .groups = "drop"
    )
  
  list(codon_level = rscu_data2, gene_level = gene_tai, genome_level = genome_tai)
}

# ===============================================
# 6) Loop across samples for separate tRNA pools
# ===============================================
all_gene_list <- list()
all_genome_list <- list()

for (i in seq_len(nrow(design))) {
  
  samp <- design$sample[i]
  cat("Processing ctAI sample:", samp, "\n")
  meta <- design[i, , drop = FALSE]
  
  trna_expr_long <- trna_expr_all %>% filter(sample == samp)
  anticodon_dicts <- build_anticodon_dicts(trna_expr_long)
  
  # unweighted RSCU is sample-invariant, but we still tag outputs with sample + metadata
  ctai_out <- ctai_calc(
    rscu_data = rscu_long,
    anticodon_dicts = anticodon_dicts,
    normalize_supply = TRUE
  )
  
  gene_tai <- ctai_out$gene_level %>% tidyr::crossing(meta)
  genome_tai <- ctai_out$genome_level %>% tidyr::crossing(meta)
  
  write.csv(gene_tai, file.path(out_dir, paste0("ctAI_gene_", samp, ".csv")), row.names = FALSE)
  write.csv(genome_tai, file.path(out_dir, paste0("ctAI_genome_", samp, ".csv")), row.names = FALSE)
  
  all_gene_list[[samp]] <- gene_tai
  all_genome_list[[samp]] <- genome_tai
}

all_gene <- bind_rows(all_gene_list)
all_genome <- bind_rows(all_genome_list)

write.csv(all_gene, out_gene_all, row.names = FALSE)
write.csv(all_genome, out_genome_all, row.names = FALSE)

# ==============================================
# 7) Loop across samples for combined tRNA pool
# ==============================================
all_gene_combined <- list()
all_genome_combined <- list()

for (i in seq_len(nrow(design))) {
  
  samp <- design$sample[i]
  cat("Processing combined sample:", samp, "\n")
  
  meta <- design[i, , drop = FALSE]
  
  trna_expr_long <- trna_expr_all %>% filter(sample == samp)
  combined_dicts <- build_combined_anticodon_dicts(trna_expr_long)
  
  ctai_out <- ctai_calc(
    rscu_data = rscu_long,
    anticodon_dicts = combined_dicts,
    normalize_supply = TRUE
  )
  
  gene_tai <- ctai_out$gene_level %>% tidyr::crossing(meta)
  genome_tai <- ctai_out$genome_level %>% tidyr::crossing(meta)
  
  all_gene_combined[[samp]] <- gene_tai
  all_genome_combined[[samp]] <- genome_tai
}

all_gene_combined_df <- bind_rows(all_gene_combined)
all_genome_combined_df <- bind_rows(all_genome_combined)

write.csv(all_gene_combined_df, out_gene_combined, row.names = FALSE)
write.csv(all_genome_combined_df, out_genome_combined, row.names = FALSE)

cat("ctAI processing complete.\n")
