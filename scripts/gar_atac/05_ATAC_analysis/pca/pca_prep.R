#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
})

# ============================== CONFIG =======================================
indir  <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/output"
outdir <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

out_matrix <- file.path(outdir, "ATAC_raw_counts_matrix.tsv")

# File pattern for your per-sample outputs
pattern <- "_uniq\\.counts\\.tsv$"

# How to turn a filename into a clean sample name
clean_sample_name <- function(x) {
  x %>%
    basename() %>%
    sub("\\.counts\\.tsv$", "", .) %>%
    sub("_sorted_no_mito_resorted_no_dup_uniq$", "", .)
}

# ============================== LOAD FILE LIST ===============================
files <- list.files(indir, pattern = pattern, full.names = TRUE)

if (length(files) == 0) {
  stop("No *.counts.tsv files found in: ", indir)
}

# Optional: keep a stable, human-friendly order
files <- sort(files)

samples <- vapply(files, clean_sample_name, character(1))
if (anyDuplicated(samples)) {
  dup <- unique(samples[duplicated(samples)])
  stop("Duplicate sample names after cleaning: ", paste(dup, collapse = ", "))
}

message("Found ", length(files), " count files.")

# ============================== READ FIRST FILE ==============================
# bedtools coverage -counts outputs the original -a columns plus a final count column.
# We assume first 3 columns are: chr, start, end; last column is counts.
first <- read_tsv(files[1], col_names = FALSE, show_col_types = FALSE)

if (ncol(first) < 4) {
  stop("Unexpected format: need at least 4 columns (chr,start,end,count). File: ", files[1])
}

peak_df <- first %>%
  transmute(
    Chr   = X1,
    Start = as.integer(X2),
    End   = as.integer(X3),
    PeakID = paste0(X1, ":", X2, "-", X3)
  )

counts_mat <- matrix(NA_integer_, nrow = nrow(first), ncol = length(files))
colnames(counts_mat) <- samples

counts_mat[, 1] <- as.integer(first[[ncol(first)]])

# ============================== READ REST FILES ==============================
for (i in 2:length(files)) {
  f <- files[i]
  df <- read_tsv(f, col_names = FALSE, show_col_types = FALSE)
  
  if (nrow(df) != nrow(first) || ncol(df) != ncol(first)) {
    stop("Row/col mismatch vs first file. Check peaks consistency.\nFirst: ", files[1], "\nThis:  ", f)
  }
  
  # Verify the peaks are in the same order
  if (!identical(df$X1, first$X1) || !identical(df$X2, first$X2) || !identical(df$X3, first$X3)) {
    stop("Peak order differs in file: ", f,
         "\nFix by ensuring all counts were computed with the same PEAKS bed and genome-aware sorting.")
  }
  
  counts_mat[, i] <- as.integer(df[[ncol(df)]])
}

# ============================== WRITE MATRIX =================================
out_df <- bind_cols(peak_df %>% dplyr::select(PeakID), as_tibble(counts_mat))

write_tsv(out_df, out_matrix)
message("Wrote matrix: ", out_matrix)

# Also write a simple sample sheet you can edit for DESeq2 designs
sample_sheet <- tibble(sample = samples)
write_tsv(sample_sheet, file.path(outdir, "sample_sheet_minimal.tsv"))
message("Wrote sample sheet: ", file.path(outdir, "sample_sheet_minimal.tsv"))



# ============================== POOLED (OPTIONAL) ============================
# If you also generated pooled outputs like:
#   *.pooled.counts.tsv
# this block will build a separate pooled-only count matrix.

out_pooled_matrix <- file.path(outdir, "ATAC_raw_counts_matrix_pooled.tsv")

pooled_pattern <- "\\.pooled\\.counts\\.tsv$"

clean_pooled_sample_name <- function(x) {
  x %>%
    basename() %>%
    sub("\\.pooled\\.counts\\.tsv$", "", .) %>%      # keep everything before ".pooled.counts.tsv"
    sub("^Gar_ATAC_", "", .)                         # optional: drop leading prefix if present
}

pooled_files <- list.files(indir, pattern = pooled_pattern, full.names = TRUE)

if (length(pooled_files) == 0) {
  message("No pooled *.pooled.counts.tsv files found in: ", indir, " (skipping pooled matrix)")
} else {
  
  pooled_files <- sort(pooled_files)
  
  pooled_samples <- vapply(pooled_files, clean_pooled_sample_name, character(1))
  if (anyDuplicated(pooled_samples)) {
    dup <- unique(pooled_samples[duplicated(pooled_samples)])
    stop("Duplicate pooled sample names after cleaning: ", paste(dup, collapse = ", "))
  }
  
  message("Found ", length(pooled_files), " pooled count files.")
  
  pooled_first <- read_tsv(pooled_files[1], col_names = FALSE, show_col_types = FALSE)
  
  if (ncol(pooled_first) < 4) {
    stop("Unexpected format: need at least 4 columns (chr,start,end,count). File: ", pooled_files[1])
  }
  
  # Reuse PeakID definition; verify it matches the original peak_df / first file
  pooled_peak_df <- pooled_first %>%
    transmute(
      Chr   = X1,
      Start = as.integer(X2),
      End   = as.integer(X3),
      PeakID = paste0(X1, ":", X2, "-", X3)
    )
  
  if (!identical(pooled_peak_df$PeakID, peak_df$PeakID)) {
    stop(
      "Pooled PeakID list does not match non-pooled PeakID list.\n",
      "This usually means pooled counts were computed with different peaks or different sorting."
    )
  }
  
  pooled_counts_mat <- matrix(NA_integer_, nrow = nrow(pooled_first), ncol = length(pooled_files))
  colnames(pooled_counts_mat) <- pooled_samples
  pooled_counts_mat[, 1] <- as.integer(pooled_first[[ncol(pooled_first)]])
  
  for (i in 2:length(pooled_files)) {
    f <- pooled_files[i]
    df <- read_tsv(f, col_names = FALSE, show_col_types = FALSE)
    
    if (nrow(df) != nrow(pooled_first) || ncol(df) != ncol(pooled_first)) {
      stop("Row/col mismatch vs first pooled file.\nFirst: ", pooled_files[1], "\nThis:  ", f)
    }
    
    if (!identical(df$X1, pooled_first$X1) || !identical(df$X2, pooled_first$X2) || !identical(df$X3, pooled_first$X3)) {
      stop("Peak order differs in pooled file: ", f,
           "\nFix by ensuring all pooled counts were computed with the same PEAKS bed and genome-aware sorting.")
    }
    
    pooled_counts_mat[, i] <- as.integer(df[[ncol(df)]])
  }
  
  pooled_out_df <- bind_cols(peak_df %>% dplyr::select(PeakID), as_tibble(pooled_counts_mat))
  write_tsv(pooled_out_df, out_pooled_matrix)
  message("Wrote pooled matrix: ", out_pooled_matrix)
  
  pooled_sample_sheet <- tibble(sample = pooled_samples)
  write_tsv(pooled_sample_sheet, file.path(outdir, "sample_sheet_pooled_minimal.tsv"))
  message("Wrote pooled sample sheet: ", file.path(outdir, "sample_sheet_pooled_minimal.tsv"))
}

