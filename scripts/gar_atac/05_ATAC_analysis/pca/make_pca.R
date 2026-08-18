#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(pheatmap)
  library(cowplot)
})

# ============================== CONFIG =======================================
# Input: a peak-by-sample raw counts matrix (TSV/CSV).
# Assumptions:
#   - First column is PeakID (or rownames). All other columns are samples.
#   - Values are raw integer counts.
counts_path <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix/ATAC_raw_counts_matrix.tsv"   # <-- CHANGE ME
sep_char     <- "\t"                               # "\t" for tsv, "," for csv
outdir       <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/pca_figure"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# RNA-seq VST input for side-by-side PCA comparison
rna_vst_path <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_replicate_gene_VST.csv"
rna_vst_sep  <- ","

# OPTIONAL: Provide a metadata (colData) table.
# Must contain a column "sample" that matches counts column names.
# If NULL, the script will create minimal metadata with one "group" = "all".
meta_path <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix/sample_sheet_minimal.tsv"   # e.g. "sample_metadata.tsv"  (set to NULL if you don't have it yet)
meta_sep  <- "\t"

# Filtering (recommended)
min_count   <- 1
min_samples <- 2

# DESeq2 design if metadata is provided
# If you have stage/condition in metadata, use "~ stage" or "~ batch + stage"
design_formula <- ~ stage
sample_sheet$stage<-c("st21-22","st21-22","st22-23","st24-25","st24-25","st24-25","st25-26","st25-26","st25-26","st27-28","st27-28","st27-28","st28-29","st30-31","st30-31","st30-31","st31-32","st32-33","st32-33","st32-33","st33-34")
sample_sheet$stage<-as.factor(sample_sheet$stage)
#sample_sheet<-sample_sheet[-1,]
# ============================== HELPERS ======================================
read_counts_matrix <- function(path, sep = "\t") {
  stopifnot(file.exists(path))
  df <- read.delim(path, sep = sep, header = TRUE, check.names = FALSE,
                   stringsAsFactors = FALSE)
  if (ncol(df) < 2) stop("Counts matrix must have >=2 columns (PeakID + samples).")
  
  # If first column is PeakID-like, use it as rownames
  if (!anyDuplicated(df[[1]]) && !anyNA(df[[1]])) {
    rownames(df) <- df[[1]]
    df <- df[, -1, drop = FALSE]
  } else {
    stop("First column cannot be used as PeakID (duplicates or NAs). Fix PeakID column.")
  }
  
  # Ensure numeric integer-ish
  mat <- as.matrix(df)
  suppressWarnings(mode(mat) <- "numeric")
  if (any(is.na(mat))) stop("Counts matrix has NA after numeric conversion. Check input.")
  
  # DESeq2 wants integers; allow numeric but coerce
  mat <- round(mat)
  storage.mode(mat) <- "integer"
  
  if (any(mat < 0)) stop("Counts matrix contains negative values. This should not happen.")
  mat
}

read_metadata <- function(path, sep = "\t", sample_names) {
  stopifnot(file.exists(path))
  md <- read.delim(path, sep = sep, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  
  if (!("sample" %in% colnames(md))) {
    stop("Metadata must contain a column named 'sample'.")
  }
  
  # Keep only samples present in counts
  md <- md %>% filter(sample %in% sample_names)
  
  # Ensure order matches counts columns
  md <- md %>% distinct(sample, .keep_all = TRUE) %>% tibble::column_to_rownames("sample")
  md <- md[sample_names, , drop = FALSE]
  
  if (any(is.na(rownames(md)))) stop("Metadata rownames contain NA after alignment.")
  md
}

read_vst_matrix <- function(path, sep = ",") {
  stopifnot(file.exists(path))
  df <- read.delim(path, sep = sep, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(df) < 2) stop("VST matrix must have >=2 columns (feature ID + samples).")
  
  if (!anyDuplicated(df[[1]]) && !anyNA(df[[1]])) {
    rownames(df) <- df[[1]]
    df <- df[, -1, drop = FALSE]
  } else {
    stop("First column of the VST matrix must contain unique feature IDs.")
  }
  
  mat <- as.matrix(df)
  suppressWarnings(mode(mat) <- "numeric")
  if (any(is.na(mat))) stop("VST matrix contains NA values after numeric conversion.")
  mat
}

infer_stage_from_samples <- function(samples) {
  stages <- sub("^st_([0-9]+)_([0-9]+).*", "st\\1-\\2", samples)
  stages[stages == "st25-25"] <- "st25-26"
  stages[stages == "st29-29"] <- "st28-29"
  if (any(!grepl("^st[0-9]+-[0-9]+$", stages))) {
    bad <- samples[!grepl("^st_([0-9]+)_([0-9]+).*", samples)]
    stop("Unable to infer stage for RNA samples: ", paste(bad, collapse = ", "),
         ". Update sample names or the stage regex.")
  }
  stages
}

save_plots_side_by_side <- function(plot1, plot2, filename, width = 14, height = 6) {
  plot1_noleg <- plot1 + theme(legend.position = "none")
  plot2_noleg <- plot2 + theme(legend.position = "none")
  shared_legend <- cowplot::get_legend(
    plot2 +
      guides(color = guide_legend(nrow = 1, byrow = TRUE)) +
      theme(legend.position = "bottom", legend.direction = "horizontal")
  )

  combined <- cowplot::plot_grid(
    plot1_noleg,
    plot2_noleg,
    nrow = 1,
    align = "hv",
    axis = "tblr",
    rel_widths = c(1, 1)
  )

  full_plot <- cowplot::plot_grid(
    combined,
    shared_legend,
    ncol = 1,
    rel_heights = c(1, 0.15)
  )

  ggsave(filename, full_plot, width = width, height = height, dpi = 300)
}

# ============================== MAIN =========================================
counts <- read_counts_matrix(counts_path, sep = sep_char)
design_formula <- ~ group## ignore head-heart
message("Loaded counts: ", nrow(counts), " peaks x ", ncol(counts), " samples")
# Your DESeq2 colData
coldata <- sample_sheet
#coldata<-coldata[-1,]
# -------------------------- basic QC summaries -------------------------------
lib_sizes <- colSums(counts)
qc_df <- tibble(sample = names(lib_sizes), library_size = as.numeric(lib_sizes)) %>%
  arrange(desc(library_size))
write_tsv(qc_df, file.path(outdir, "QC_library_sizes.tsv"))

# Filter low-count peaks
keep <- rowSums(counts >= min_count) >= min_samples
counts_filt <- counts[keep, , drop = FALSE]
message("Filtering: kept ", sum(keep), " / ", length(keep), " peaks (",
        round(100 * mean(keep), 2), "%)")

# ------------------------------ DESeq2 object -------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData   = coldata,
  design    = ~stage
)

# Run DESeq2 only if design has variation (more than one level)
# Otherwise still allow VST for PCA/heatmaps
can_deseq <- TRUE
if (length(all.vars(design_formula)) == 1) {
  v <- all.vars(design_formula)[1]
  if (length(unique(coldata[[v]])) < 2) can_deseq <- FALSE
}

if (can_deseq) {
  dds <- DESeq(dds, quiet = TRUE)
  saveRDS(dds, file.path(outdir, "dds_DESeq2.rds"))
} else {
  saveRDS(dds, file.path(outdir, "dds_noDESeq_run.rds"))
  message("Design has no variation; skipped DESeq() run. (Still doing VST/PCA.)")
}

# ------------------------------ VST + PCA -----------------------------------
colnames(dds) <- as.character(coldata$sample)

# also set coldata rownames to match dds colnames (DESeq2 likes this)
rownames(coldata) <- colnames(dds)
coldata$sample <- NULL  # optional: remove duplicate
colData(dds) <- DataFrame(coldata)

# redo VST + PCA + join
vsd <- vst(dds, blind = FALSE)
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
})

# ---------- Inputs ----------
vst_mat <- assay(vsd)  # peaks x samples
stopifnot(!is.null(colData(dds)$stage))

# ensure stage factor order
stage_levels <- c(
  "st21-22","st22-23","st24-25","st25-26","st27-28",
  "st28-29","st30-31","st31-32","st32-33","st33-34"
)
colData(dds)$stage <- factor(as.character(colData(dds)$stage), levels = stage_levels)

# higher-contrast gradient (no white)
stage_cols <- setNames(
  colorRampPalette(c("#2166ac", "#67a9cf", "#ef8a62", "#b2182b"))(length(stage_levels)),
  stage_levels
)

# metadata tibble
coldata_tbl <- as_tibble(as.data.frame(colData(dds)), rownames = "sample")

# ===================== 1) PCA on individual replicates ======================
pca_rep <- prcomp(t(vst_mat), scale. = FALSE)
ve_rep  <- (pca_rep$sdev^2) / sum(pca_rep$sdev^2)

pca_rep_df <- as.data.frame(pca_rep$x) %>%
  rownames_to_column("sample") %>%
  left_join(coldata_tbl, by = "sample")

p_rep <- ggplot(pca_rep_df, aes(PC1, PC2, color = stage)) +
  geom_point(size = 3.2, alpha = 0.85)  +
  scale_color_manual(values = stage_cols, drop = FALSE) +
  labs(
    title = "ATAC-seq",
    x = paste0("PC1 (", round(100 * ve_rep[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve_rep[2], 1), "%)")
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

ggsave(file.path(outdir, "PCA_replicates_PC1_PC2.pdf"), p_rep, width = 8.5, height = 6)

write_tsv(
  tibble(PC = paste0("PC", seq_along(ve_rep)), var_explained = ve_rep),
  file.path(outdir, "PCA_replicates_variance_explained.tsv")
)
write_tsv(pca_rep_df, file.path(outdir, "PCA_replicates_scores.tsv"))

# Write VST matrix (peaks x samples)
write_tsv(
  as_tibble(vst_mat, rownames = "PeakID"),
  file.path(outdir, "VST_matrix_replicates.tsv")
)

# ===================== 1b) RNA-seq PCA on replicate VST ======================
rna_vst_mat <- read_vst_matrix(rna_vst_path, sep = rna_vst_sep)

rna_stage <- infer_stage_from_samples(colnames(rna_vst_mat))
rna_stage <- factor(rna_stage, levels = stage_levels)

pca_rna <- prcomp(t(rna_vst_mat), scale. = FALSE)
ve_rna  <- (pca_rna$sdev^2) / sum(pca_rna$sdev^2)

pca_rna_df <- as.data.frame(pca_rna$x) %>%
  rownames_to_column("sample") %>%
  mutate(stage = rna_stage)

p_rna <- ggplot(pca_rna_df, aes(PC1, PC2, color = stage)) +
  geom_point(size = 3.2, alpha = 0.85) +
  scale_color_manual(values = stage_cols, drop = FALSE) +
  labs(
    title = "RNA-seq",
    x = paste0("PC1 (", round(100 * ve_rna[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve_rna[2], 1), "%)")
  ) +
  theme_classic(base_size = 14)

ggsave(file.path(outdir, "PCA_RNA_replicates_PC1_PC2.pdf"), p_rna, width = 8.5, height = 6)

write_tsv(
  tibble(PC = paste0("PC", seq_along(ve_rna)), var_explained = ve_rna),
  file.path(outdir, "PCA_rna_variance_explained.tsv")
)
write_tsv(pca_rna_df, file.path(outdir, "PCA_rna_scores.tsv"))

save_plots_side_by_side(
  p_rep,
  p_rna,
  file.path(outdir, "PCA_ATAC_RNA_replicates_side_by_side.pdf"),
  width = 14,
  height = 6
)









# ===================== 2) PCA on stage-averaged VST ==========================
# Average (or median) VST across replicates within each stage
stage_mat <- vst_mat %>%
  as.data.frame() %>%
  rownames_to_column("PeakID") %>%
  tidyr::pivot_longer(-PeakID, names_to = "sample", values_to = "vst") %>%
  left_join(coldata_tbl %>% dplyr::select(sample, stage), by = "sample") %>%
  group_by(PeakID, stage) %>%
  summarise(vst = mean(vst), .groups = "drop") %>%   # swap mean->median if desired
  tidyr::pivot_wider(names_from = stage, values_from = vst) %>%
  as.data.frame()

rownames(stage_mat) <- stage_mat$PeakID
stage_mat$PeakID <- NULL
stage_mat <- as.matrix(stage_mat)  # peaks x stages

# Write stage-averaged VST matrix (peaks x stages)
write_tsv(
  as_tibble(stage_mat, rownames = "PeakID"),
  file.path(outdir, "VST_matrix_stage_averaged.tsv")
)

# PCA on 10 stage columns
pca_stage <- prcomp(t(stage_mat), scale. = FALSE)
ve_stage  <- (pca_stage$sdev^2) / sum(pca_stage$sdev^2)

pca_stage_df <- as.data.frame(pca_stage$x) %>%
  rownames_to_column("stage") %>%
  mutate(stage = factor(stage, levels = stage_levels))
# ---- clusters on stage-averaged PCA ----
set.seed(1)
km_stage <- kmeans(pca_stage_df[, c("PC1","PC2")], centers = 5, nstart = 50)

pca_stage_df <- pca_stage_df %>%
  mutate(cluster = factor(km_stage$cluster, labels = paste0("C", 1:5)))

p_stage <- ggplot(pca_stage_df, aes(PC1, PC2, color = stage)) +
  geom_point(size = 5, alpha = 0.95) +
  #geom_path(aes(group = 1), linewidth = 0.7, alpha = 0.6) +  # connect stages in order
  geom_text_repel(aes(label = stage),
                  size = 4, box.padding = 0.35,
                  show.legend = FALSE) +
  scale_color_manual(values = stage_cols, drop = FALSE) +
  labs(
    title = "ATAC-seq PCA (VST) — stage-averaged",
    x = paste0("PC1 (", round(100 * ve_stage[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve_stage[2], 1), "%)")
  ) +
  theme_classic(base_size = 14)

ggsave(file.path(outdir, "PCA_stage_averaged_PC1_PC2.pdf"), p_stage, width = 7.5, height = 5.5)
p_stage_k4 <- ggplot(pca_stage_df, aes(PC1, PC2, color = stage, shape = cluster)) +
  geom_point(size = 5, alpha = 0.95) +
  #geom_path(aes(group = 1), linewidth = 0.7, alpha = 0.6) +
  ggrepel::geom_text_repel(aes(label = stage),
                           size = 4, box.padding = 0.35,
                           show.legend = FALSE) +
  scale_color_manual(values = stage_cols, drop = FALSE) +
  labs(
    title = "ATAC-seq PCA (VST) — stage-averaged + clusters (k=5)",
    x = paste0("PC1 (", round(100 * ve_stage[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve_stage[2], 1), "%)"),
    shape = "Cluster", color = "Stage"
  ) +
  theme_classic(base_size = 14)

ggsave(file.path(outdir, "PCA_stage_averaged_PC1_PC2_plus_k5.pdf"),
       p_stage_k4, width = 7.5, height = 5.5)

write_tsv(
  tibble(PC = paste0("PC", seq_along(ve_stage)), var_explained = ve_stage),
  file.path(outdir, "PCA_stage_averaged_variance_explained.tsv")
)
write_tsv(pca_stage_df, file.path(outdir, "PCA_stage_averaged_scores.tsv"))


### removing outlier
# Use first 2 PCs (or first 3 if you want)
pca_coords <- as.data.frame(pca$x[, 1:2])
pca_coords$sample <- rownames(pca_coords)

# Compute distance from centroid
center <- colMeans(pca_coords[, c("PC1", "PC2")])
pca_coords$dist <- sqrt(
  (pca_coords$PC1 - center["PC1"])^2 +
    (pca_coords$PC2 - center["PC2"])^2
)

# Inspect distances
pca_coords %>% arrange(desc(dist))

cutoff <- with(pca_coords, quantile(dist, 0.75) + 1.5 * IQR(dist))

outliers <- pca_coords %>% filter(dist > cutoff)
outliers


# Estimate DESeq2 size factors (RLE)
dds_sf <- estimateSizeFactors(dds)

sf <- sizeFactors(dds_sf)                 # DESeq2 size factors (median ratio)
names(sf) <- colnames(counts_filt)
# Convert to a multiplier for bamCoverage --scaleFactor
# We want to MULTIPLY by (1 / sf) to remove depth/composition effects in the same way.
scaleFactor <- 1 / sf

write_tsv(
  tibble(sample = names(sf),
         DESeq2_sizeFactor = as.numeric(sf),
         scaleFactor_for_bamCoverage = as.numeric(scaleFactor)),
  file.path(outdir, "BigWig_scaleFactors_DESeq2_RLE.tsv")
)





# ============================== POOLED VERSION ===============================
# Same workflow as above, but pointed at the pooled counts matrix + pooled sample sheet.
# Produces outputs in a separate folder to avoid collisions.

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(pheatmap)
})

# ------------------------------ CONFIG (POOLED) ------------------------------
counts_path_pooled <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix/ATAC_raw_counts_matrix_pooled.tsv"
sep_char_pooled    <- "\t"
outdir_pooled      <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/pca_figure_pooled"
dir.create(outdir_pooled, showWarnings = FALSE, recursive = TRUE)

meta_path_pooled <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/pca/matrix/sample_sheet_pooled_minimal.tsv"
meta_sep_pooled  <- "\t"

min_count_pooled   <- 1
min_samples_pooled <- 2

# ------------------------------ LOAD (POOLED) --------------------------------
counts_pooled <- read_counts_matrix(counts_path_pooled, sep = sep_char_pooled)
message("Loaded pooled counts: ", nrow(counts_pooled), " peaks x ", ncol(counts_pooled), " samples")

# Minimal metadata -> then add stage (edit this vector to match pooled sample order!)
sample_sheet_pooled <- read.delim(meta_path_pooled, sep = meta_sep_pooled, header = TRUE,
                                  stringsAsFactors = FALSE, check.names = FALSE)

# Ensure metadata sample order matches counts columns
sample_sheet_pooled <- sample_sheet_pooled %>%
  dplyr::distinct(sample, .keep_all = TRUE) %>%
  dplyr::filter(sample %in% colnames(counts_pooled)) %>%
  tibble::column_to_rownames("sample")
sample_sheet_pooled <- sample_sheet_pooled[colnames(counts_pooled), , drop = FALSE]

# ---- stage assignment (YOU MUST EDIT) ----
# If your pooled samples are in stage order and exactly match this length, keep it.
# Otherwise, replace with a named vector mapping sample -> stage.
# Example of safer mapping:
# stage_map <- c("Gar_ATAC_whole_embryo_21-22"="st21-22", ...)
# sample_sheet_pooled$stage <- stage_map[rownames(sample_sheet_pooled)]
sample_sheet_pooled$stage <- c(
  "st21-22","st22-23","st24-25","st25-26","st27-28",
  "st28-29","st30-31","st31-32","st32-33","st33-34"
)

sample_sheet_pooled$stage <- as.factor(sample_sheet_pooled$stage)

coldata_pooled <- sample_sheet_pooled

# -------------------------- basic QC summaries (POOLED) -----------------------
lib_sizes_pooled <- colSums(counts_pooled)
qc_df_pooled <- tibble(sample = names(lib_sizes_pooled), library_size = as.numeric(lib_sizes_pooled)) %>%
  arrange(desc(library_size))
write_tsv(qc_df_pooled, file.path(outdir_pooled, "QC_library_sizes_pooled.tsv"))

# Filter low-count peaks
keep_pooled <- rowSums(counts_pooled >= min_count_pooled) >= min_samples_pooled
counts_filt_pooled <- counts_pooled[keep_pooled, , drop = FALSE]
message("Filtering (pooled): kept ", sum(keep_pooled), " / ", length(keep_pooled), " peaks (",
        round(100 * mean(keep_pooled), 2), "%)")
# ------------------------------ DESeq2 object (POOLED) ------------------------
# With pooled BAMs (1 per stage), there are no experimental replicates per stage,
# so DESeq() cannot estimate dispersion. We skip DESeq() and use blind=TRUE VST.

# Make stage levels "safe" (recommended message you saw)
coldata_pooled$stage <- factor(make.names(as.character(coldata_pooled$stage)))

dds_pooled <- DESeqDataSetFromMatrix(
  countData = counts_filt_pooled,
  colData   = coldata_pooled,
  design    = ~ stage
)

# Do NOT run DESeq(dds_pooled) here (no replicates)
saveRDS(dds_pooled, file.path(outdir_pooled, "dds_noDESeq_run_pooled.rds"))
message("No replicates in pooled data; skipped DESeq(). Proceeding with blind=TRUE VST for PCA/heatmaps.")

# ------------------------------ VST + PCA (POOLED) ----------------------------
vsd_pooled <- vst(dds_pooled, blind = TRUE)
vst_mat_pooled <- assay(vsd_pooled)

pca_pooled <- prcomp(t(vst_mat_pooled), scale. = FALSE)

coldata_tbl_pooled <- as_tibble(coldata_pooled, rownames = "sample")
pca_df_pooled <- as.data.frame(pca_pooled$x) %>%
  rownames_to_column("sample") %>%
  left_join(coldata_tbl_pooled, by = "sample")

ve_pooled <- (pca_pooled$sdev^2) / sum(pca_pooled$sdev^2)
write_tsv(
  tibble(PC = paste0("PC", seq_along(ve_pooled)), var_explained = ve_pooled),
  file.path(outdir_pooled, "PCA_variance_explained_pooled.tsv")
)
write_tsv(pca_df_pooled, file.path(outdir_pooled, "PCA_scores_pooled.tsv"))

km4 <- kmeans(pca_df_pooled[, c("PC1","PC2")], centers = 5, nstart = 50)
library(ggrepel)

pca_df_pooled <- pca_df_pooled %>%
  mutate(cluster4 = factor(km4$cluster, labels = paste0("C", 1:5)))

stage_cols <- setNames(
  colorRampPalette(c("#2166ac", "brown", "yellow"))(length(stage_levels)),
  stage_levels
)
pca_df_pooled$stage<-stage_levels
p_pca_stage_k4 <- ggplot(
  pca_df_pooled,
  aes(PC1, PC2, color = stage, shape = cluster4)
) +
  geom_point(size = 3.5, stroke = 0.7) +
  geom_text_repel(
    aes(label = sample),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    show.legend = FALSE
  ) +
  labs(
    title = "ATAC-seq PCA (VST) + k-means (k=5)",
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = "Stage",
    shape = "Cluster"
  ) +
  scale_color_manual(values = stage_cols, drop = FALSE) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )
p_pca_stage_k4
ggsave(file.path(outdir, "PCA_PC1_PC2_pooled_stage_k5_labeled.pdf"),
       p_pca_stage_k4, width = 8, height = 6)

# Plot PCA (PC1 vs PC2)
p_pca_pooled <- ggplot(pca_df_pooled, aes(x = PC1, y = PC2, color = stage)) +
  geom_point(size = 3) +
  labs(
    title = "ATAC-seq PCA (VST, blind=TRUE) — pooled",
    x = paste0("PC1 (", round(100 * ve_pooled[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve_pooled[2], 1), "%)")
  ) +
  scale_color_manual(values = stage_cols, drop = FALSE) +
  theme_classic(base_size = 14)

ggsave(file.path(outdir_pooled, "PCA_PC1_PC2_pooled.pdf"), p_pca_pooled, width = 7, height = 5)

# Sample correlation heatmap
cors_pooled <- cor(vst_mat_pooled, method = "pearson")
pdf(file.path(outdir_pooled, "Sample_correlation_heatmap_pooled.pdf"), width = 8, height = 7)
pheatmap(cors_pooled, main = "Sample Pearson correlation (VST) — pooled")
dev.off()

# Write filtered counts matrix
write_tsv(
  as_tibble(counts_filt_pooled, rownames = "PeakID"),
  file.path(outdir_pooled, "counts_filtered_pooled.tsv")
)

# ------------------------------ RLE scale factors (POOLED) --------------------
dds_sf_pooled <- estimateSizeFactors(dds_pooled)

sf_pooled <- sizeFactors(dds_sf_pooled)
names(sf_pooled) <- colnames(counts_filt_pooled)

scaleFactor_pooled <- 1 / sf_pooled

write_tsv(
  tibble(
    sample = names(sf_pooled),
    DESeq2_sizeFactor = as.numeric(sf_pooled),
    scaleFactor_for_bamCoverage = as.numeric(scaleFactor_pooled)
  ),
  file.path(outdir_pooled, "BigWig_scaleFactors_DESeq2_RLE_pooled.tsv")
)

message("Done (pooled). Outputs written to: ", outdir_pooled)

