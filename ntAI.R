# ===================================================
# ntAI - expression-weighted nRSCU + tRNAscan-SE 2.0
# ===================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(purrr)
  library(tidyr)
})

# -----------------------
# Paths (EDIT AS NEEDED)
# -----------------------
nRSCU_csv     <- "/file/path/to/nRSCU_ALL_SAMPLES.csv" #weighted nRSCU data
trnascan_xlsx <- "/file/path/to/tRNAscan.xlsx" #tRNAscan-SE 2.0 data in excel format

out_dir       <- "/file/path/to/ntAI_by_sample" #output directory
out_gene_all  <- "/file/path/to/ntAI_gene_ALL.csv" #gene level output for separate tRNA pool
out_genome_all<- "/file/path/to/ntAI_genome_ALL.csv" #genome level output for separate tRNA pool

out_gene_combined <- "/file/path/to/ntAI_gene_COMBINED_ALL.csv" #gene level output for combined tRNA pool
out_genome_combined <- "/file/path/to/ntAI_genome_COMBINED_ALL.csv" #genome level output for combined tRNA pool

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ===================
# 1) Load nRSCU data
# ===================
nRSCU <- read.csv(nRSCU_csv, stringsAsFactors = FALSE)

stopifnot(all(c("genome","cds_uid","codon","nRSCU") %in% names(nRSCU)))

if (!"sample" %in% names(nRSCU)) {
  stop("nRSCU CSV must include a 'sample' column for looping.")
}

# =======================================================
# 2) Load tRNAscan data and build anticodon dictionaries
# =======================================================
tRNAscan <- readxl::read_excel(trnascan_xlsx)

make_anticodon_dict <- function(df_one_org) {
  tapply(as.numeric(df_one_org$Score),
         toupper(df_one_org$Anti_Codon),
         sum,
         na.rm = TRUE)
}

anticodon_dicts <- tRNAscan %>%
  group_split(Name) %>%
  set_names(tRNAscan %>% distinct(Name) %>% pull(Name)) %>%
  map(make_anticodon_dict)

combined_trna <- tRNAscan %>%
  filter(Name %in% c("phage", "host"))

combined_dict <- make_anticodon_dict(combined_trna)

combined_dicts <- list(
  "phage" = combined_dict,
  "host" = combined_dict
)

# ==================================================
# 3) Helper functions and ntAI calculation function
# ==================================================
reverse_complement_3 <- function(x) {
  x <- tolower(x)
  x <- chartr("acgt", "tgca", x)
  paste0(substr(x,3,3), substr(x,2,2), substr(x,1,1))
}

reverse_complement_vec <- function(x) {
  vapply(x, reverse_complement_3, character(1))
}

ntai_calc <- function(
    rscu_data,
    anticodon_dicts,
    epsilon = 1e-6,
    min_weight = 1e-4,
    normalize_supply = TRUE
) {
  
  has_lt  <- "locus_tag"  %in% names(rscu_data)
  has_pid <- "protein_id" %in% names(rscu_data)
  
  max_supply <- purrr::map_dbl(anticodon_dicts,
                               ~ suppressWarnings(max(.x, na.rm = TRUE)))
  
  rscu_data2 <- rscu_data %>%
    mutate(
      anticodon = toupper(reverse_complement_vec(codon)),
      supply_raw = purrr::map2_dbl(genome, anticodon, ~ {
        dict <- anticodon_dicts[[.x]]
        if (is.null(dict)) return(NA_real_)
        if (!(.y %in% names(dict))) return(NA_real_)
        as.numeric(dict[[.y]])
      }),
      supply = case_when(
        is.na(supply_raw) ~ NA_real_,
        normalize_supply  ~ supply_raw / max_supply[genome],
        TRUE              ~ supply_raw
      ),
      tAI_weight = (nRSCU + epsilon) * pmax(supply, min_weight)
    )
  
  rscu_data2$tAI_weight[is.na(rscu_data2$tAI_weight)] <- min_weight
  
  gene_tai <- rscu_data2 %>%
    group_by(genome, cds_uid) %>%
    summarise(
      locus_tag  = if (has_lt)  first(locus_tag)  else NA_character_,
      protein_id = if (has_pid) first(protein_id) else NA_character_,
      raw_tAI = exp(mean(log(pmax(tAI_weight, min_weight)),
                         na.rm = TRUE)),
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
  
  list(
    codon_level  = rscu_data2,
    gene_level   = gene_tai,
    genome_level = genome_tai
  )
}

# ===============================================
# 4) Loop across samples for separate tRNA pools
# ===============================================
all_gene <- list()
all_genome <- list()

samples <- unique(nRSCU$sample)

for (s in samples) {
  
  cat("Processing sample:", s, "\n")
  
  rscu_subset <- nRSCU %>% filter(sample == s)
  
  meta <- rscu_subset %>%
    select(sample, time, condition, media, temp, count_col) %>%
    distinct()
  
  ntai_out <- ntai_calc(
    rscu_data = rscu_subset,
    anticodon_dicts = anticodon_dicts
  )
  
  gene_tai <- ntai_out$gene_level %>% tidyr::crossing(meta)
  genome_tai <- ntai_out$genome_level %>% tidyr::crossing(meta)
  
  write.csv(gene_tai,
            file.path(out_dir, paste0("gene_ntAI_", s, ".csv")),
            row.names = FALSE)
  
  write.csv(genome_tai,
            file.path(out_dir, paste0("genome_ntAI_", s, ".csv")),
            row.names = FALSE)
  
  all_gene[[s]] <- gene_tai
  all_genome[[s]] <- genome_tai
}

all_gene_df   <- bind_rows(all_gene)
all_genome_df <- bind_rows(all_genome)

write.csv(all_gene_df, out_gene_all, row.names = FALSE)
write.csv(all_genome_df, out_genome_all, row.names = FALSE)

# ==============================================
# 5) Loop across samples for combined tRNA pool
# ==============================================
all_gene_combined <- list()
all_genome_combined <- list()

for (s in samples) {
  
  cat("Processing combined sample:", s, "\n")
  
  rscu_subset <- nRSCU %>% filter(sample == s)
  
  meta <- rscu_subset %>%
    select(sample, time, condition, media, temp, count_col) %>%
    distinct()
  
  ntai_out <- ntai_calc(
    rscu_data = rscu_subset,
    anticodon_dicts = combined_dicts
  )
  
  gene_tai <- ntai_out$gene_level %>% tidyr::crossing(meta)
  genome_tai <- ntai_out$genome_level %>% tidyr::crossing(meta)
  
  all_gene_combined[[s]] <- gene_tai
  all_genome_combined[[s]] <- genome_tai
}

all_gene_combined_df   <- bind_rows(all_gene_combined)
all_genome_combined_df <- bind_rows(all_genome_combined)

write.csv(all_gene_combined_df, out_gene_combined, row.names = FALSE)
write.csv(all_genome_combined_df, out_genome_combined, row.names = FALSE)

cat("ntAI processing complete.\n")
