# ============================
# CODON COUNTS and CPM tables
# ============================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(purrr)
  library(tidyr)
  library(tibble)
})

# -----------------------
# Paths (EDIT AS NEEDED)
# -----------------------
merged_counts_path <- "/file/path/to/merged_counts_ALL.csv" #document with all counts for all samples
design_path        <- "/file/path/to/design.csv" #document containing the sample design for your experiment

host_path  <- "/file/path/to/host_genbank.gb"
phage_path <- "/file/path/to/phage_genbank.gb"

out_dir <- "/file/path/to/weighted_codon_tables_by_sample" #create the directory
out_all <- "/file/path/to/weighted_codon_tables_ALL_SAMPLES.csv" #create the file

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ========================================================
# 1) Read merged counts + design (EDIT COLUMNS AS NEEDED)
# ========================================================
counts <- readr::read_csv(merged_counts_path, show_col_types = FALSE)
stopifnot("GeneID" %in% names(counts)) #replace if there is a different column name for your genes

design <- readr::read_csv(design_path, show_col_types = FALSE)
stopifnot(all(c("sample","time","condition","media","temp") %in% names(design)))

design <- design %>%
  mutate(
    sample = as.character(sample),
    condition = as.character(condition),
    media = as.character(media),
    time = as.numeric(time),
    temp = as.numeric(temp)
  )

#Determine count column name for each sample.
#Assumes merged_counts columns are like "A1.bam"
design <- design %>%
  mutate(
    count_col = if_else(paste0(sample, ".bam") %in% names(counts),
                        paste0(sample, ".bam"),
                        sample)
  )

#Keep only samples that exist in counts
design <- design %>%
  filter(count_col %in% names(counts))

if (nrow(design) == 0) {
  stop("No sample columns from design.tsv were found in merged_counts. ",
       "Expected columns like 'A1.bam' or 'A1'.")
}

cat("Samples found:", paste(design$sample, collapse = ", "), "\n")

# ===========================================
# 2) Parse GenBank and extract CDS sequences
# ===========================================
host_txt  <- readLines(host_path)
phage_txt <- readLines(phage_path)

extract_genome_from_gb <- function(txt) {
  origin_i <- grep("^ORIGIN", txt)[1]
  end_i <- grep("^//", txt)
  end_i <- end_i[end_i > origin_i][1]
  
  seq_lines <- txt[(origin_i + 1):(end_i - 1)]
  genome <- paste(seq_lines, collapse = "")
  genome <- gsub("[^acgtACGT]", "", genome)
  tolower(genome)
}

host_genome  <- extract_genome_from_gb(host_txt)
phage_genome <- extract_genome_from_gb(phage_txt)

cat("Host genome length:", nchar(host_genome), "\n")
cat("Phage genome length:", nchar(phage_genome), "\n")

get_feat_block <- function(txt) {
  feat_i   <- which(txt == "FEATURES             Location/Qualifiers")[1]
  origin_i <- grep("^ORIGIN", txt)[1]
  txt[(feat_i + 1):(origin_i - 1)]
}

is_feature_start <- function(line) {
  grepl("^\\s{5}\\S", line) && !grepl("^\\s{5}/", line)
}

split_records <- function(feature_lines) {
  starts <- which(vapply(feature_lines, is_feature_start, logical(1)))
  ends   <- c(starts[-1] - 1, length(feature_lines))
  Map(function(s, e) feature_lines[s:e], starts, ends)
}

parse_feature_header <- function(line) {
  line <- sub("^\\s+", "", line)
  key <- sub("\\s+.*$", "", line)
  loc <- sub("^\\S+\\s+", "", line)
  list(type = key, location = loc)
}

get_qual <- function(rec_text, key) {
  m1 <- stringr::str_match(rec_text, paste0("/", key, '="([^"]*)"'))
  if (!is.na(m1[,2])) return(m1[,2])
  m2 <- stringr::str_match(rec_text, paste0("/", key, "=([^\\s]+)"))
  if (!is.na(m2[,2])) return(m2[,2])
  NA_character_
}

get_qual_num <- function(rec_text, key) {
  x <- get_qual(rec_text, key)
  suppressWarnings(as.integer(x))
}

build_feature_df <- function(records) {
  purrr::map_df(records, function(rec) {
    hdr <- parse_feature_header(rec[1])
    rec_text <- paste(rec, collapse = "\n")
    tibble::tibble(
      type         = hdr$type,
      location     = hdr$location,
      gene         = get_qual(rec_text, "gene"),
      locus_tag    = get_qual(rec_text, "locus_tag"),
      product      = get_qual(rec_text, "product"),
      protein_id   = get_qual(rec_text, "protein_id"),
      codon_start  = get_qual_num(rec_text, "codon_start"),
      transl_table = get_qual_num(rec_text, "transl_table"),
      note         = get_qual(rec_text, "note")
    )
  })
}

host_records  <- split_records(get_feat_block(host_txt))
phage_records <- split_records(get_feat_block(phage_txt))

host_features  <- build_feature_df(host_records)
phage_features <- build_feature_df(phage_records)

# =================================
# 3) Sequence extraction functions
# =================================
rev_comp_str <- function(s) {
  s <- tolower(s)
  s <- chartr("acgtn", "tgcan", s)
  paste(rev(strsplit(s, "")[[1]]), collapse = "")
}

extract_by_ranges <- function(genome, ranges) {
  parts <- vapply(ranges, function(r) substr(genome, r[1], r[2]), character(1))
  paste(parts, collapse = "")
}

parse_location_to_ranges <- function(loc) {
  loc <- gsub("\\s", "", loc)
  m <- stringr::str_match_all(loc, "([<>]?\\d+)\\.\\.([<>]?\\d+)")[[1]]
  if (nrow(m) == 0) stop("No ranges found in location: ", loc)
  to_int <- function(x) as.integer(gsub("[<>]", "", x))
  ranges <- lapply(seq_len(nrow(m)), function(k) c(to_int(m[k,2]), to_int(m[k,3])))
  list(
    ranges = ranges,
    is_complement = grepl("^complement\\(", loc)
  )
}

extract_feature_seq <- function(genome, loc) {
  parsed <- parse_location_to_ranges(loc)
  s <- extract_by_ranges(genome, parsed$ranges)
  if (parsed$is_complement) s <- rev_comp_str(s)
  s
}

host_features <- host_features %>%
  mutate(seq = purrr::map_chr(location, ~extract_feature_seq(host_genome, .x)))

phage_features <- phage_features %>%
  mutate(seq = purrr::map_chr(location, ~extract_feature_seq(phage_genome, .x)))

# ===================
# 3) Build CDS table
# ===================
host_cds <- host_features %>%
  dplyr::filter(type == "CDS") %>%
  dplyr::mutate(genome = "host")

phage_cds <- phage_features %>%
  dplyr::filter(type == "CDS") %>%
  dplyr::mutate(genome = "phage")

cds_tbl <- dplyr::bind_rows(host_cds, phage_cds) %>%
  dplyr::group_by(genome) %>%
  dplyr::mutate(
    cds_uid     = paste0(genome, "_CDS_", dplyr::row_number()),
    codon_start = dplyr::if_else(is.na(codon_start), 1L, codon_start),
    seq_cds     = substr(seq, codon_start, nchar(seq))
    ) %>%
  dplyr::ungroup()

cat("CDS rows:", nrow(cds_tbl), "\n")

# ========================
# 4) Codon counts per CDS
# ========================
split_codons <- function(seq) {
  if (is.na(seq)) return(character(0))
  seq <- gsub("\\s+", "", seq)
  seq <- tolower(seq)
  L <- nchar(seq)
  if (L < 3) return(character(0))
  seq <- substr(seq, 1, L - (L %% 3))
  substring(seq, seq(1, nchar(seq), by = 3),
            seq(3, nchar(seq), by = 3))
}

count_codons <- function(seq) {
  codons <- split_codons(seq)
  if (length(codons) == 0) {
    return(tibble(codon = character(0), count = integer(0)))
  }
  tab <- table(codons)
  tibble(codon = names(tab), count = as.integer(tab))
}

codon_counts_long <- cds_tbl %>%
  mutate(codon_tbl = purrr::map(seq_cds, count_codons)) %>%
  tidyr::unnest(codon_tbl) %>%
  transmute(
    genome, cds_uid, locus_tag, protein_id, gene, product,
    codon = tolower(gsub("\\s+", "", codon)),
    count
  ) %>%
  filter(nchar(codon) == 3) %>%
  filter(str_detect(codon, "^[acgt]{3}$")) %>%
  filter(!codon %in% c("taa","tag","tga"))

cat("Distinct CDS in codon_counts_long:", n_distinct(codon_counts_long$cds_uid), "\n")

# ====================================================
# 5) Compute CPM expr table for a given sample column
# ====================================================
make_expr_for_sample <- function(counts_df, count_col) {
  stopifnot("GeneID" %in% names(counts_df))
  stopifnot(count_col %in% names(counts_df))
  
  total_counts <- sum(counts_df[[count_col]], na.rm = TRUE)
  
  # guard: avoid division by zero
  if (is.na(total_counts) || total_counts <= 0) {
    return(tibble(locus_tag = character(0), CPM = numeric(0)))
  }
  
  counts_df %>%
    transmute(
      locus_tag  = sub("^gene-", "", .data$GeneID),
      CPM            = .data[[count_col]] / total_counts * 1e6
    ) %>%
    group_by(locus_tag) %>%
    summarise(CPM = sum(CPM, na.rm = TRUE), .groups = "drop")
}

# =====================================================
# 6) Loop over ALL samples; build weighted codon tables
# =====================================================
all_results <- purrr::pmap_dfr(
  design %>% select(sample, count_col, everything()),
  function(sample, count_col, ...) {
    
    meta <- tibble(sample = sample, count_col = count_col, ...)
    
    expr <- make_expr_for_sample(counts, count_col)
    
    weighted <- codon_counts_long %>%
      left_join(expr, by = "locus_tag") %>%
      mutate(CPM = coalesce(CPM, 0)) %>%
      tidyr::crossing(meta)
    
    out_file <- file.path(out_dir, paste0("weighted_codon_table_", sample, ".csv"))
    write.csv(weighted, out_file, row.names = FALSE)
    
    cat("Wrote:", out_file,
        " | genes CPM>0:",
        weighted %>% distinct(cds_uid, CPM) %>% summarise(n = sum(CPM > 0)) %>% pull(n),
        "\n")
    
    weighted
  }
)

# Write combined
write.csv(all_results, out_all, row.names = FALSE)
cat("Wrote combined:", out_all, "\n")

# Optional quick summary
cat("\nSummary by sample:\n")
print(
  all_results %>%
    distinct(sample, cds_uid, CPM) %>%
    group_by(sample) %>%
    summarise(
      cds_total = n(),
      cds_CPMpos = sum(CPM > 0),
      .groups = "drop"
    ) %>%
    arrange(sample),
  n = 200
)
