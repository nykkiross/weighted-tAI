# ===================
# CPM-weighted nRSCU
# ===================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(seqinr)
})

# -----------------------
# Paths (EDIT AS NEEDED)
# -----------------------
weighted_codon_path <- "/file/path/to/weighted_codon_tables_ALL_SAMPLES.csv" #weighted codon table for all samples
out_dir             <- "/file/path/to/nRSCU_by_sample" #output directory
out_all             <- "/file/path/to/nRSCU_ALL_SAMPLES.csv" #output file for all samples

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================
# 1) Read weighted codon tables
# ==============================
weighted_codons <- readr::read_csv(
  weighted_codon_path,
  show_col_types = FALSE
)

#edit if needed
stopifnot(all(c(
  "genome", "cds_uid", "locus_tag", "protein_id",
  "codon", "count", "CPM",
  "sample", "count_col", "time", "condition", "media", "temp"
) %in% names(weighted_codons)))

# ============================
# 2) Codon -> AA map and n(i)
# ============================
bases <- c("a","c","g","t")
codon_to_aa <- expand.grid(b1 = bases, b2 = bases, b3 = bases, stringsAsFactors = FALSE) %>%
  transmute(codon = paste0(b1, b2, b3)) %>%
  mutate(
    aa = vapply(
      codon,
      function(x) seqinr::translate(seqinr::s2c(x), numcode = 1, NAstring = "X"),
      character(1)
    )
  ) %>%
  filter(aa != "*") %>%
  select(codon, aa)

ni_tbl <- codon_to_aa %>% dplyr::count(aa, name = "n_i")

# ==================
# 3) nRSCU function
# ==================
calc_nRSCU_weighted <- function(codon_counts_weighted) {
  
  # 1) Weighted counts
  cw <- codon_counts_weighted %>%
    mutate(
      CPM = coalesce(CPM, 0),
      Xw  = count * CPM
    )
  
  # 2) Numerator: sum(Xw) per gene+codon
  num_tbl <- cw %>%
    group_by(genome, cds_uid, protein_id, locus_tag, codon) %>%
    summarise(num = sum(Xw, na.rm = TRUE), .groups = "drop") %>%
    left_join(codon_to_aa, by = "codon") %>%
    filter(!is.na(aa))
  
  # 3) Denominator per gene+aa: expected = total / n_i
  den_tbl <- num_tbl %>%
    group_by(genome, cds_uid, protein_id, locus_tag, aa) %>%
    summarise(aa_total = sum(num, na.rm = TRUE), .groups = "drop") %>%
    left_join(ni_tbl, by = "aa") %>%
    mutate(expected = aa_total / n_i)
  
  # 4) nRSCU = num / expected
  nRSCU_tbl <- num_tbl %>%
    left_join(
      den_tbl %>% select(genome, cds_uid, locus_tag, aa, expected, n_i),
      by = c("genome","cds_uid","locus_tag","aa")
    ) %>%
    mutate(nRSCU = ifelse(expected > 0, num / expected, NA_real_))
  
  nRSCU_tbl
}

# =====================
# 4) Loop over samples
# =====================
all_nRSCU <- purrr::map_dfr(
  unique(weighted_codons$sample),
  function(sample) {
    
    codon_counts_weighted <- weighted_codons %>%
      filter(.data$sample == .env$sample)
    
    meta <- codon_counts_weighted %>%
      select(sample, count_col, time, condition, media, temp) %>%
      distinct()
    
    nRSCU_tbl <- calc_nRSCU_weighted(codon_counts_weighted) %>%
      tidyr::crossing(meta)
    
    out_file <- file.path(out_dir, paste0("nRSCU_", sample, ".csv"))
    write.csv(nRSCU_tbl, out_file, row.names = FALSE)
    
    cat("Wrote:", out_file,
        " | rows:", nrow(nRSCU_tbl),
        " | genes with CPM>0:",
        codon_counts_weighted %>% distinct(cds_uid, CPM) %>% summarise(n = sum(CPM > 0)) %>% pull(n),
        "\n")
    
    nRSCU_tbl
  }
)

write.csv(all_nRSCU, out_all, row.names = FALSE)
cat("Wrote combined:", out_all, "\n")
