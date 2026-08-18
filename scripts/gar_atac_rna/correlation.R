#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
})

# ============================== CONFIG =======================================
counts_path <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix/ATAC_raw_counts_matrix.tsv"
sep_char    <- "\t"
outdir      <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation/data"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

meta_path <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix/sample_sheet_minimal.tsv"
meta_sep  <- "\t"

min_count   <- 1
min_samples <- 2

# Common gotcha: pooled columns in count matrix
DROP_POOLED <- TRUE
POOLED_REGEX <- "\\.pooled|pooled"   # adjust if needed

# ============================== HELPERS ======================================
read_counts_matrix <- function(path, sep = "\t") {
  stopifnot(file.exists(path))
  df <- read.delim(path, sep = sep, header = TRUE, check.names = FALSE,
                   stringsAsFactors = FALSE)
  stopifnot(ncol(df) >= 2)
  
  stopifnot(!anyDuplicated(df[[1]]), !anyNA(df[[1]]))
  rownames(df) <- df[[1]]
  df <- df[, -1, drop = FALSE]
  
  mat <- as.matrix(df)
  suppressWarnings(mode(mat) <- "numeric")
  stopifnot(!any(is.na(mat)))
  
  mat <- round(mat)
  storage.mode(mat) <- "integer"
  stopifnot(!any(mat < 0))
  mat
}

# Robust stage extractor: finds first "NN-NN" anywhere in the sample name
extract_stage <- function(x) {
  m <- stringr::str_match(x, "([0-9]+-[0-9]+)")
  out <- m[, 2]
  out
}

read_metadata_aligned <- function(path, sep = "\t", sample_names) {
  stopifnot(file.exists(path))
  md <- read.delim(path, sep = sep, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  
  stopifnot("sample" %in% colnames(md))
  # stage column may exist, but we will (re)derive to guarantee consistency
  md <- md %>% filter(sample %in% sample_names)
  stopifnot(!any(duplicated(md$sample)))
  
  md$stage <- extract_stage(md$sample)
  
  # Drop samples whose stage cannot be parsed
  if (any(is.na(md$stage))) {
    bad <- md %>% filter(is.na(stage)) %>% pull(sample)
    write_tsv(tibble(sample = bad), file.path(outdir, "BAD_stage_parse_samples.tsv"))
    stop(
      "Some samples could not be parsed into stages (NN-NN). ",
      "Wrote: ", file.path(outdir, "BAD_stage_parse_samples.tsv"),
      "\nFix the sample names or the stage regex."
    )
  }
  
  # Make ordered factor by numeric start then end
  st_parts <- stringr::str_match(md$stage, "^(\\d+)-(\\d+)$")
  md <- md %>%
    mutate(st1 = as.integer(st_parts[,2]),
           st2 = as.integer(st_parts[,3])) %>%
    arrange(st1, st2)
  
  stage_levels <- md %>%
    distinct(stage, st1, st2) %>%
    arrange(st1, st2) %>%
    pull(stage)
  
  md$stage <- factor(md$stage, levels = stage_levels)
  
  md <- md %>% dplyr::select(-st1, -st2)
  
  md <- md %>% tibble::column_to_rownames("sample")
  md <- md[sample_names, , drop = FALSE]  # align order to counts columns
  md
}

# ============================== MAIN =========================================
counts <- read_counts_matrix(counts_path, sep = sep_char)
message("Loaded counts: ", nrow(counts), " peaks x ", ncol(counts), " samples")

# Optionally drop pooled columns
if (DROP_POOLED) {
  pooled_cols <- grep(POOLED_REGEX, colnames(counts), value = TRUE)
  if (length(pooled_cols) > 0) {
    message("Dropping pooled columns: ", paste(pooled_cols, collapse = ", "))
    counts <- counts[, setdiff(colnames(counts), pooled_cols), drop = FALSE]
  }
}

# QC library sizes
lib_sizes <- colSums(counts)
qc_df <- tibble(sample = names(lib_sizes), library_size = as.numeric(lib_sizes)) %>%
  arrange(desc(library_size))
write_tsv(qc_df, file.path(outdir, "QC_library_sizes.tsv"))

# Metadata aligned to counts columns (and stage derived robustly)
coldata <- read_metadata_aligned(meta_path, sep = meta_sep, sample_names = colnames(counts))

# Save the cleaned/aligned metadata we actually used (do NOT overwrite your input)
coldata_out <- coldata %>%
  tibble::rownames_to_column("sample")
write_tsv(coldata_out, file.path(outdir, "sample_sheet_used.tsv"))

# Filter peaks
keep <- rowSums(counts >= min_count) >= min_samples
counts_filt <- counts[keep, , drop = FALSE]
message("Filtering kept ", sum(keep), " / ", length(keep), " peaks (",
        round(100 * mean(keep), 2), "%)")

# DESeq2 + VST
dds <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData   = coldata,
  design    = ~ 1
)

vsd <- vst(dds, blind = TRUE)
vst_mat <- assay(vsd)

# Save per-sample VST
write_tsv(
  as_tibble(vst_mat, rownames = "PeakID"),
  file.path(outdir, "ATAC_VST_perSample.tsv")
)

# Stage means (average replicates per stage) — safer implementation
idx_by_stage <- split(seq_len(ncol(vst_mat)), coldata$stage)

vst_stage_mean <- sapply(names(idx_by_stage), function(st) {
  cols <- idx_by_stage[[st]]
  rowMeans(vst_mat[, cols, drop = FALSE])
})

# preserve stage order from factor levels
vst_stage_mean <- vst_stage_mean[, levels(coldata$stage), drop = FALSE]

write_tsv(
  as_tibble(vst_stage_mean, rownames = "PeakID"),
  file.path(outdir, "ATAC_VST_stageMean.tsv")
)

# small sanity outputs
stage_n <- tibble(stage = coldata$stage) %>% count(stage)
write_tsv(stage_n, file.path(outdir, "QC_nSamples_perStage.tsv"))

message("Wrote:")
message("  - ", file.path(outdir, "ATAC_VST_perSample.tsv"))
message("  - ", file.path(outdir, "ATAC_VST_stageMean.tsv"))
message("  - ", file.path(outdir, "sample_sheet_used.tsv"))
message("  - ", file.path(outdir, "QC_nSamples_perStage.tsv"))


colnames(vst_stage_mean)
