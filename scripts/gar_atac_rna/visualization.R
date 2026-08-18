#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

# ============================ CONFIG ============================
# Use the stage-mean ATAC (recommended) + your RNA TPM CSV
ATAC_MAT <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation/data/ATAC_VST_stageMean.tsv"
RNA_MAT  <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_stage_gene_TPM.csv"

# Correlation results from the NON-EXON run
CORR_ALL <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation/correlation_empnull_nonexon/correlations_empnull_all.csv"

# Optional: mfuzz gene list (must contain a gene column + cluster label column)
MFUZZ_GENES <- ""  # set to "" to skip

OUTDIR <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation/downstream_nonexon"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# thresholds (match your downstream)
POS_THR <- 0.7
NEG_THR <- -0.7
P_THR   <- 0.1
NEG_STRONG <- -0.8

# ===============================================================

# -------------------------- helpers -----------------------------
read_atac_stage_mean <- function(path) {
  stopifnot(file.exists(path))
  df <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(ncol(df) >= 2)
  rn <- df[[1]]
  rownames(df) <- rn
  df <- df[, -1, drop = FALSE]
  mat <- as.matrix(df)
  suppressWarnings(mode(mat) <- "numeric")
  if (anyNA(mat)) stop("ATAC matrix has NA after numeric coercion: ", path)
  mat
}

read_rna_tpm_and_rename_stages <- function(path) {
  stopifnot(file.exists(path))
  df <- read.csv(path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(ncol(df) >= 2)
  rn <- df[[1]]  # gene_id
  rownames(df) <- rn
  df <- df[, -1, drop = FALSE]
  
  # st_21_22 -> 21-22
  new_cols <- gsub("^st_([0-9]+)_([0-9]+)$", "\\1-\\2", colnames(df))
  
  # Fix the two known weird ones you reported
  new_cols[new_cols == "25-25"] <- "25-26"
  new_cols[new_cols == "29-29"] <- "28-29"
  
  colnames(df) <- new_cols
  
  for (j in seq_len(ncol(df))) df[[j]] <- suppressWarnings(as.numeric(df[[j]]))
  if (anyNA(df)) {
    bad <- names(df)[vapply(df, function(x) any(is.na(x)), logical(1))]
    stop("RNA has NA after numeric coercion; bad columns: ", paste(bad, collapse = ", "))
  }
  as.matrix(df)
}

peakid_to_bed3 <- function(x) {
  # PeakID format: chr:start-end  (1-based in string). BED start should be 0-based.
  tibble(
    chrom = sub(":.*", "", x),
    start = as.integer(sub(".*:(\\d+)-\\d+$", "\\1", x)) - 1L,
    end   = as.integer(sub(".*-(\\d+)$", "\\1", x))
  )
}

# -------------------------- load data ---------------------------
message("[info] reading ATAC stage mean: ", ATAC_MAT)
atac <- read_atac_stage_mean(ATAC_MAT)

message("[info] reading RNA TPM: ", RNA_MAT)
rna  <- read_rna_tpm_and_rename_stages(RNA_MAT)

# align stage columns (keep ATAC order)
common_stages <- intersect(colnames(atac), colnames(rna))
if (length(common_stages) < 3) stop("Too few shared stages after intersection.")
common_stages <- colnames(atac)[colnames(atac) %in% common_stages]
atac <- atac[, common_stages, drop = FALSE]
rna  <- rna[,  common_stages, drop = FALSE]
message("[info] shared stages (", length(common_stages), "): ", paste(common_stages, collapse = ", "))

message("[info] reading correlations: ", CORR_ALL)
corr <- read.csv(CORR_ALL, stringsAsFactors = FALSE) %>%
  mutate(
    rho = as.numeric(rho),
    z   = as.numeric(z),
    p   = as.numeric(p)
  )

stopifnot(all(c("peak_id","gene_id","rho","p") %in% names(corr)))

# ---------------------- subsets + outputs -----------------------
negative_corr <- corr %>% filter(!is.na(rho), rho < NEG_STRONG)
write.csv(negative_corr, file.path(OUTDIR, "negative_corr_pairs.csv"), row.names = FALSE)

significant_corr <- corr %>%
  filter(!is.na(rho), !is.na(p), abs(rho) > POS_THR, p < P_THR)
write.csv(significant_corr, file.path(OUTDIR, "significant_pairs.csv"), row.names = FALSE)

# BED of significant peaks
sig_bed <- significant_corr %>%
  distinct(peak_id) %>%
  pull(peak_id) %>%
  peakid_to_bed3()
write.table(sig_bed,
            file = file.path(OUTDIR, "sig_corr_peaks.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# genes that have BOTH pos and neg peaks
genes_both <- corr %>%
  filter(!is.na(rho)) %>%
  group_by(gene_id) %>%
  summarise(
    n_pos = sum(rho >= POS_THR, na.rm = TRUE),
    n_neg = sum(rho <= NEG_THR, na.rm = TRUE),
    pos_max = ifelse(any(rho >= POS_THR, na.rm = TRUE),
                     max(rho[rho >= POS_THR], na.rm = TRUE), NA_real_),
    neg_min = ifelse(any(rho <= NEG_THR, na.rm = TRUE),
                     min(rho[rho <= NEG_THR], na.rm = TRUE), NA_real_),
    .groups = "drop"
  ) %>%
  filter(n_pos > 0 & n_neg > 0) %>%
  mutate(spread = pos_max - neg_min) %>%
  arrange(desc(spread))

write.csv(genes_both, file.path(OUTDIR, "genes_with_pos_and_neg_peaks.csv"), row.names = FALSE)

message("[info] wrote outputs to: ", OUTDIR)

# -------------------- plot function for a gene ------------------
plot_gene_atac_rna <- function(gene_of_interest,
                               top_n_per_sign = 3,
                               out_pdf = NULL) {
  if (!gene_of_interest %in% rownames(rna)) {
    stop("gene_of_interest not found in RNA matrix rownames: ", gene_of_interest)
  }
  
  assoc <- corr %>%
    filter(gene_id == gene_of_interest, !is.na(rho), !is.na(p)) %>%
    mutate(
      sign = if_else(rho >= 0, "pos", "neg"),
      sig_score = -log10(p + 1e-300)
    ) %>%
    group_by(sign) %>%
    slice_max(order_by = abs(rho), n = top_n_per_sign, with_ties = FALSE) %>%
    ungroup()
  
  if (nrow(assoc) == 0) stop("No correlations found for gene: ", gene_of_interest)
  
  # normalize sig_score to [0,1] for alpha
  assoc <- assoc %>%
    mutate(sig_norm = (sig_score - min(sig_score, na.rm = TRUE)) /
             (max(sig_score, na.rm = TRUE) - min(sig_score, na.rm = TRUE) + 1e-9))
  
  # ATAC long
  missing_peaks <- setdiff(assoc$peak_id, rownames(atac))
  if (length(missing_peaks) > 0) {
    warning("Some peaks for plotting missing in ATAC matrix (skipping): ", length(missing_peaks))
    assoc <- assoc %>% filter(peak_id %in% rownames(atac))
  }
  stopifnot(nrow(assoc) > 0)
  
  acc_df <- atac[assoc$peak_id, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("peak_id") %>%
    pivot_longer(-peak_id, names_to = "stage", values_to = "accessibility") %>%
    mutate(stage = factor(stage, levels = common_stages)) %>%
    left_join(assoc %>% dplyr::select(peak_id, rho, z, p, sign, sig_norm), by = "peak_id")
  
  # RNA (duplicated across facets)
  expr_df <- tibble(
    stage = factor(common_stages, levels = common_stages),
    expression = as.numeric(rna[gene_of_interest, ])
  ) %>% crossing(sign = c("pos","neg"))
  
  p <- ggplot() +
    geom_line(
      data = acc_df,
      aes(x = stage, y = accessibility, group = peak_id, color = sign, alpha = sig_norm),
      linewidth = 1.2, linetype = "dashed"
    ) +
    geom_point(
      data = acc_df,
      aes(x = stage, y = accessibility, color = sign, alpha = sig_norm),
      size = 1.6
    ) +
    geom_line(
      data = expr_df,
      aes(x = stage, y = expression, group = sign),
      color = "black", linewidth = 2.2
    ) +
    geom_point(
      data = expr_df,
      aes(x = stage, y = expression, color = sign),
      size = 2.2, show.legend = FALSE
    ) +
    scale_y_continuous(
      name = "RNA expression (TPM; rank-based corr used upstream)",
      sec.axis = sec_axis(~ ., name = "ATAC accessibility (VST stage mean)")
    ) +
    scale_color_manual(
      values = c(pos = "#1f78b4", neg = "#e31a1c"),
      labels = c(pos = "Positive correlation", neg = "Negative correlation")
    ) +
    scale_alpha(range = c(0.4, 1), guide = "none") +
    labs(title = paste0(gene_of_interest, ": RNA (solid) vs ATAC (dashed)")) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(size = 14, face = "bold"),
      plot.title = element_text(size = 16, face = "bold")
    ) +
    facet_wrap(~sign, ncol = 2)
  
  if (!is.null(out_pdf)) {
    ggsave(out_pdf, p, width = 10, height = 5.5)
  }
  p
}
p

# Example: tbx18 plot
tbx18_pdf <- file.path(OUTDIR, "tbx18_ATAC_RNA_top3perSign.pdf")
p_tbx18 <- plot_gene_atac_rna("tbx15", top_n_per_sign = 3, out_pdf = tbx18_pdf)
message("[info] wrote: ", tbx18_pdf)

# ------------------- mfuzz join + summary -----------------------
if (!is.null(MFUZZ_GENES) && MFUZZ_GENES != "" && file.exists(MFUZZ_GENES)) {
  mfuzz_genes <- read.csv(MFUZZ_GENES, stringsAsFactors = FALSE)
  
  # try to standardize column names: require gene + label
  # you used: by=c("gene_id"="Gene") and group_by(Label)
  if (!("Gene" %in% names(mfuzz_genes))) {
    stop("MFUZZ_GENES must contain a 'Gene' column (to join with gene_id). Found: ",
         paste(names(mfuzz_genes), collapse = ", "))
  }
  if (!("Label" %in% names(mfuzz_genes))) {
    stop("MFUZZ_GENES must contain a 'Label' column (cluster label). Found: ",
         paste(names(mfuzz_genes), collapse = ", "))
  }
  
  merged <- significant_corr %>%
    left_join(mfuzz_genes, by = c("gene_id" = "Gene"))
  
  summary_by_mfuzz <- merged %>%
    group_by(Label) %>%
    summarise(counts = n(), .groups = "drop") %>%
    arrange(desc(counts))
  
  write.csv(merged, file.path(OUTDIR, "significant_pairs_with_mfuzz.csv"), row.names = FALSE)
  write.csv(summary_by_mfuzz, file.path(OUTDIR, "mfuzz_summary_counts.csv"), row.names = FALSE)
  
  message("[info] wrote mfuzz join outputs to: ", OUTDIR)
} else {
  message("[info] MFUZZ_GENES not provided/found; skipping mfuzz join.")
}


library(tidyverse)
library(ggplot2)

gene_of_interest <- "wnt11"
top_n_per_sign <- 3

# top peaks per sign
assoc <- corr %>%
  filter(gene_id == gene_of_interest, !is.na(rho), !is.na(p)) %>%
  mutate(sign = if_else(rho >= 0, "pos", "neg"),
         sig_score = -log10(p + 1e-300)) %>%
  group_by(sign) %>%
  slice_max(order_by = abs(rho), n = top_n_per_sign, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(sig_norm = (sig_score - min(sig_score)) / (max(sig_score) - min(sig_score) + 1e-9))

stages <- colnames(rna)

acc_df <- atac[assoc$peak_id, , drop=FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("peak_id") %>%
  pivot_longer(-peak_id, names_to="stage", values_to="accessibility") %>%
  mutate(stage = factor(stage, levels = stages)) %>%
  left_join(assoc %>% dplyr::select(peak_id, rho, p, sign, sig_norm), by="peak_id") %>%
  group_by(peak_id) %>%
  mutate(acc_z = as.numeric(scale(accessibility))) %>%   # <-- key
  ungroup()

expr_df <- tibble(
  stage = factor(stages, levels = stages),
  expression = as.numeric(rna[gene_of_interest, ])
) %>%
  group_by(dummy = 1) %>%
  mutate(expr_z = as.numeric(scale(expression))) %>%     # <-- key
  ungroup() %>%
  dplyr::select(-dummy) %>%
  tidyr::crossing(sign = c("pos","neg"))

ggplot() +
  geom_line(data=acc_df,
            aes(stage, acc_z, group=peak_id, color=sign, alpha=sig_norm),
            linewidth=1.2, linetype="dashed") +
  geom_point(data=acc_df,
             aes(stage, acc_z, color=sign, alpha=sig_norm),
             size=1.6) +
  geom_line(data=expr_df,
            aes(stage, expr_z, group=sign),
            color="black", linewidth=2.2) +
  scale_color_manual(values=c(pos="#1f78b4", neg="#e31a1c")) +
  scale_alpha(range=c(0.4, 1), guide="none") +
  facet_wrap(~sign, ncol=2) +
  theme_bw(base_size=12) +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title=paste0(gene_of_interest, ": RNA vs ATAC"),
       y="Z-scored signal (shape comparison)")

