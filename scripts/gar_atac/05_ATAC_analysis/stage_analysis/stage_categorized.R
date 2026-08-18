#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
  library(chromVAR)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(IRanges)
  library(BiocParallel)
  library(motifmatchr)
  library(TFBSTools)
  library(ggplot2)
  library(BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2)
})

# ============================ CONFIG ============================
ATAC_STAGE_MEAN <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation/data/ATAC_VST_stageMean.tsv"

OUTDIR_DYNAMIC <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/stage_analysis/dynamic_peaks_vst_zscore"
OUTDIR_CHROMVAR <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/chromVAR_two_sets"
dir.create(OUTDIR_DYNAMIC, showWarnings = FALSE, recursive = TRUE)
dir.create(OUTDIR_CHROMVAR, showWarnings = FALSE, recursive = TRUE)

# Dynamic peak split
LATE_START_STAGE <- "30-31"
EARLY_Z_MAX <- -0.5
LATE_Z_MIN  <-  0.5
DELTA_Z_MIN <-  1.0

# Constitutive: high absolute + stable
ABS_Q  <- 0.75
SD_Q   <- 0.25

# Heatmap settings
N_HEATMAP <- 2000

# chromVAR inputs
COUNTS_FILTERED_RDS <- "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_RNA_correlation/chromVAR_counts/gar.chromVAR.counts.filtered.rds"
GENOME <- BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2

JASPAR_OPTS <- list(
  collection = "CORE",
  tax_group  = "vertebrates",
  all_versions = FALSE
)

N_WORKERS <- 8
register(MulticoreParam(workers = N_WORKERS))

# ============================ HELPERS ============================
read_atac_stage_mean <- function(path) {
  stopifnot(file.exists(path))
  df <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(ncol(df) >= 2)
  rn <- df[[1]]
  rownames(df) <- rn
  df <- df[, -1, drop = FALSE]
  mat <- as.matrix(df)
  suppressWarnings(mode(mat) <- "numeric")
  if (anyNA(mat)) stop("ATAC stage-mean matrix has NA after numeric coercion: ", path)
  mat
}

peakid_to_bed3 <- function(x) {
  tibble(
    chrom = sub(":.*", "", x),
    start = as.integer(sub(".*:(\\d+)-\\d+$", "\\1", x)) - 1L,
    end   = as.integer(sub(".*-(\\d+)$", "\\1", x))
  )
}

subsample_rows <- function(mat, n_max) {
  if (nrow(mat) <= n_max) return(mat)
  mat[sample(seq_len(nrow(mat)), n_max), , drop = FALSE]
}

# BED reader: accepts either BED3 or a single-column list of PeakIDs (chr:start-end)
read_bed_or_peakid_gr <- function(path) {
  stopifnot(file.exists(path))
  x <- readLines(path, n = 5)
  tab <- read.table(path, sep = "\t", stringsAsFactors = FALSE, header = FALSE)
  if (ncol(tab) >= 3) {
    colnames(tab)[1:3] <- c("chr", "start", "end")
    return(GRanges(seqnames = tab$chr, ranges = IRanges(start = tab$start + 1, end = tab$end)))
  }
  # otherwise treat as PeakID list
  peak_ids <- tab[[1]]
  bed <- peakid_to_bed3(peak_ids)
  GRanges(seqnames = bed$chrom, ranges = IRanges(start = bed$start + 1, end = bed$end))
}

subset_counts_by_gr <- function(se, gr) {
  rr <- rowRanges(se)
  hits <- findOverlaps(rr, gr, ignore.strand = TRUE)
  keep <- unique(queryHits(hits))
  se[keep, ]
}

load_jaspar_motifs <- function(opts) {
  if (requireNamespace("JASPAR2024", quietly = TRUE)) {
    if (!requireNamespace("RSQLite", quietly = TRUE)) {
      stop("Package 'RSQLite' is required to load motifs from JASPAR2024.")
    }

    jaspar2024 <- getExportedValue("JASPAR2024", "JASPAR2024")
    jaspar_db <- getExportedValue("JASPAR2024", "db")
    con <- RSQLite::dbConnect(RSQLite::SQLite(), jaspar_db(jaspar2024()))
    on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)

    message("[setup] using JASPAR2024 via SQLiteConnection")
    return(TFBSTools::getMatrixSet(con, opts))
  }

  if (requireNamespace("JASPAR2022", quietly = TRUE)) {
    message("[setup] using JASPAR2022 package object")
    return(TFBSTools::getMatrixSet(getExportedValue("JASPAR2022", "JASPAR2022"), opts))
  }

  if (requireNamespace("JASPAR2016", quietly = TRUE)) {
    message("[setup] using JASPAR2016 package object")
    return(TFBSTools::getMatrixSet(getExportedValue("JASPAR2016", "JASPAR2016"), opts))
  }

  stop(
    "No supported JASPAR data package is installed. ",
    "Install one of: JASPAR2024, JASPAR2022, or JASPAR2016."
  )
}

run_chromvar_set <- function(se_sub, motifs, genome, label, outdir) {
  message("[", label, "] peaks: ", nrow(se_sub), " ; samples: ", ncol(se_sub))
  
  message("[", label, "] matching motifs...")
  motif_ix <- matchMotifs(motifs, se_sub, genome = genome)
  
  message("[", label, "] computing deviations...")
  dev <- computeDeviations(object = se_sub, annotations = motif_ix)
  
  message("[", label, "] computing variability...")
  var <- computeVariability(dev)
  
  saveRDS(dev, file.path(outdir, paste0("chromVAR_deviations_", label, ".rds")))
  saveRDS(var, file.path(outdir, paste0("chromVAR_variability_", label, ".rds")))
  
  var_df <- as.data.frame(var) %>%
    tibble::rownames_to_column("motif") %>%
    arrange(desc(variability))
  write.csv(var_df, file.path(outdir, paste0("variability_", label, ".csv")), row.names = FALSE)
  
  topN <- var_df %>% slice_head(n = 30)
  p <- ggplot(topN, aes(x = reorder(motif, variability), y = variability)) +
    geom_col() +
    geom_errorbar(aes(ymin = bootstrap_lower_bound, ymax = bootstrap_upper_bound),
                  width = 0.25) +
    coord_flip() +
    theme_minimal(base_size = 12) +
    labs(title = paste0("Top motif variability: ", label),
         x = "Motif", y = "chromVAR variability")
  ggsave(file.path(outdir, paste0("top30_variability_", label, ".pdf")), p, width = 8.5, height = 7)
  
  invisible(list(dev = dev, var = var, var_df = var_df))
}

# ============================ PART A: DYNAMIC PEAKS ============================
message("[dynamic] reading: ", ATAC_STAGE_MEAN)
atac <- read_atac_stage_mean(ATAC_STAGE_MEAN)
stages <- colnames(atac)
message("[dynamic] stages: ", paste(stages, collapse = ", "))

stopifnot(LATE_START_STAGE %in% stages)
late_idx <- which(stages == LATE_START_STAGE)
early_stages <- stages[seq_len(late_idx - 1)]
late_stages  <- stages[late_idx:length(stages)]
message("[dynamic] early stages: ", paste(early_stages, collapse = ", "))
message("[dynamic] late  stages: ", paste(late_stages, collapse = ", "))

# Z-score per peak across stages
z_mat <- t(scale(t(atac)))
na_peaks <- rownames(z_mat)[!is.finite(z_mat[, 1])]
if (length(na_peaks) > 0) {
  message("[dynamic] dropping ", length(na_peaks), " peaks with zero variance across stages")
  keep <- setdiff(rownames(atac), na_peaks)
  atac <- atac[keep, , drop = FALSE]
  z_mat <- z_mat[keep, , drop = FALSE]
}

# Constitutive: high median and low SD (absolute VST space)
peak_median <- apply(atac, 1, median)
peak_sd     <- apply(atac, 1, sd)
abs_thr <- quantile(peak_median, ABS_Q, na.rm = TRUE)
sd_thr  <- quantile(peak_sd, 0.25, na.rm = TRUE)
CONSIST_Z_MIN <- -0.75 # try -0.25 for stricter

constitutive_flag <-  (peak_sd < sd_thr)
#constitutive_flag <- (peak_sd <= sd_thr)

constitutive_flag <- apply(z_mat, 1, function(z) min(z) >= CONSIST_Z_MIN)
constitutive_peaks <- rownames(atac)[constitutive_flag]
message("[dynamic] constitutive peaks: ", length(constitutive_peaks))

# Late-opening: shape in z space
early_mean_z <- rowMeans(z_mat[, early_stages, drop = FALSE])
late_mean_z  <- rowMeans(z_mat[, late_stages,  drop = FALSE])
delta_z      <- late_mean_z - early_mean_z

EARLY_Z_MAX <- -0.5
LATE_Z_MIN  <-  1
DELTA_Z_MIN <-  1.0
late_open_flag <- (early_mean_z <= EARLY_Z_MAX) & (late_mean_z >= LATE_Z_MIN) & (delta_z >= DELTA_Z_MIN)
late_open_peaks <- rownames(atac)[late_open_flag]
message("[dynamic] late-opening peaks: ", length(late_open_peaks))

EARLY_Z_MIN <- 0.5
LATE_Z_Max  <-  -1
DELTA_Z_MIN <-  1.0
early_open_flag <- (early_mean_z >= EARLY_Z_MIN) & (late_mean_z <= LATE_Z_Max) & (delta_z <= -1*DELTA_Z_MIN)
early_open_peaks <- rownames(atac)[early_open_flag]
message("[dynamic] early-opening peaks: ", length(early_open_peaks))
# Save score table
scores_df <- tibble(
  PeakID = rownames(atac),
  median_vst = peak_median,
  sd_vst = peak_sd,
  early_mean_z = early_mean_z,
  late_mean_z  = late_mean_z,
  delta_z = delta_z,
  is_constitutive = PeakID %in% constitutive_peaks,
  is_late_opening = PeakID %in% late_open_peaks,
  is_early_opening = PeakID %in% early_open_peaks,
)


write_tsv(scores_df, file.path(OUTDIR_DYNAMIC, "ATAC_peak_dynamic_scores.tsv"))

# Save PeakID lists
write_tsv(tibble(PeakID = constitutive_peaks), file.path(OUTDIR_DYNAMIC, "peaks_constitutive.list"))
write_tsv(tibble(PeakID = late_open_peaks),    file.path(OUTDIR_DYNAMIC, "peaks_late_opening.list"))

# Save BED3 (if PeakID looks like chr:start-end)
if (length(constitutive_peaks) > 0 && all(grepl(":\\d+-\\d+$", constitutive_peaks))) {
  bed_const <- peakid_to_bed3(constitutive_peaks)
  write.table(bed_const, file.path(OUTDIR_DYNAMIC, "peaks_constitutive.bed"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
if (length(late_open_peaks) > 0 && all(grepl(":\\d+-\\d+$", late_open_peaks))) {
  bed_late <- peakid_to_bed3(late_open_peaks)
  write.table(bed_late, file.path(OUTDIR_DYNAMIC, "peaks_late_opening.bed"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
if (length(early_open_peaks) > 0 && all(grepl(":\\d+-\\d+$", early_open_peaks))) {
  bed_early <- peakid_to_bed3(early_open_peaks)
  write.table(bed_early, file.path(OUTDIR_DYNAMIC, "peaks_early_opening.bed"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
# ================= Shared color scale (for z-scores) =================
Z_LIMIT <- 2.5   # adjust if needed (e.g. 2 or 3)

breaks_seq <- seq(-Z_LIMIT, Z_LIMIT, length.out = 101)

my_colors <- colorRampPalette(c("#2b6cb0", "white", "#d73027"))(100)

# ================= Heatmaps =================
if (length(constitutive_peaks) > 0) {
  mat_c <- subsample_rows(z_mat[constitutive_peaks, , drop = FALSE], N_HEATMAP)
  
  pdf(file.path(OUTDIR_DYNAMIC, "heatmap_constitutive_z.pdf"), width = 7, height = 8)
  pheatmap(mat_c,
           cluster_rows = TRUE,
           cluster_cols = FALSE,
           show_rownames = FALSE,
           color = my_colors,
           breaks = breaks_seq)
  dev.off()
}

if (length(late_open_peaks) > 0) {
  mat_l <- subsample_rows(z_mat[late_open_peaks, , drop = FALSE], N_HEATMAP)
  
  pdf(file.path(OUTDIR_DYNAMIC, "heatmap_late_opening_z.pdf"), width = 7, height = 8)
  pheatmap(mat_l,
           cluster_rows = TRUE,
           cluster_cols = FALSE,
           show_rownames = FALSE,
           color = my_colors,
           breaks = breaks_seq)
  dev.off()
}

if (length(early_open_peaks) > 0) {
  mat_e <- subsample_rows(z_mat[early_open_peaks, , drop = FALSE], N_HEATMAP)
  
  pdf(file.path(OUTDIR_DYNAMIC, "heatmap_early_opening_z.pdf"), width = 7, height = 8)
  pheatmap(mat_e,
           cluster_rows = TRUE,
           cluster_cols = FALSE,
           show_rownames = FALSE,
           color = my_colors,
           breaks = breaks_seq)
  dev.off()
}
# ============================ PART B: chromVAR ON TWO SETS ============================
#peaks_bed   <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/stage_analysis/dynamic_peaks_vst_zscore/peaks_early_opening.bed"

peaks_bed   <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/stage_analysis/dynamic_peaks_vst_zscore/peaks_late_opening.bed"
bams_dir    <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_mapped"
bam_pattern <- "*_sorted_no_mito_resorted_no_dup_uniq.bam"
out_prefix  <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/chromVAR_two_sets"
paired_reads <- TRUE        # TRUE for paired-end ATAC-seq
by_rg        <- FALSE       # TRUE only if you want per-read-group counts (requires RG tags)
n_workers    <- 8           # parallel threads for reading


dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)

message("[1/6] Collecting BAMs…")
bam_files <- list.files(bams_dir, pattern = glob2rx(bam_pattern), full.names = TRUE)
if (length(bam_files) == 0) stop("No BAMs found with pattern: ", bam_pattern)

# Ensure BAM indexes exist
missing_bai <- bam_files[!file.exists(paste0(bam_files, ".bai"))]
if (length(missing_bai) > 0) {
  stop("These BAMs are missing .bai indexes:\n", paste(missing_bai, collapse = "\n"),
       "\nIndex them with: samtools index <bam>")
}

message("[2/6] Loading peaks BED → GRanges…")
# chromVAR likes narrow peaks; if your BED lacks names, chromVAR will assign them
peaks <- getPeaks(peaks_bed, sort_peaks = TRUE) ### resized peaks to 250 bp
peaks <- resize(peaks, width = 250, fix = "center")
# Sample metadata (column data)
sample_names <- sub("\\.bam$", "", basename(bam_files))
colData <- DataFrame(sample = sample_names)
message("[3/6] Setting up parallel backend (", n_workers, " workers)…")
register(MulticoreParam(workers = n_workers))  # On ICER Linux nodes; use MulticoreParam
# If on Windows, use: register(SnowParam(workers = n_workers, type = "SOCK"))

message("[4/6] Reading fragment counts with chromVAR::getCounts()…")
# Notes:
# - format="bam" reads directly from BAMs
# - paired=TRUE treats properly paired reads as a single fragment
# - by_rg=TRUE splits columns by BAM read group (only use if your BAMs have RG tags and you want per-RG counts)
# - getCounts returns a SummarizedExperiment with a sparse (dgCMatrix) counts assay named "counts"
fragment_counts <- chromVAR::getCounts(
  alignment_files   = bam_files,
  peaks   = peaks,
  paired  = paired_reads,
  by_rg   = by_rg,
  format  = "bam",
  colData = colData
)

counts<-counts(fragment_counts)
counts_gcbiased <- addGCBias(fragment_counts, genome = GENOME)
counts_filtered <- filterPeaks(counts_gcbiased, non_overlapping = TRUE)


message("[5/6] Saving outputs…")
# Save the full SummarizedExperiment for chromVAR
rds_path <- paste0(out_prefix, ".chromVAR.late_phase_250bp.rds")
saveRDS(fragment_counts, rds_path)
motifs <- load_jaspar_motifs(JASPAR_OPTS)
motif_ix <- matchMotifs(motifs, counts_filtered, 
                        genome = GENOME)
dev <- computeDeviations(object = counts_filtered, annotations = motif_ix)
variability <- computeVariability(dev)

plotVariability(variability, use_plotly = TRUE) 
library(dplyr)
library(ggplot2)

# 1) Sort by variability (desc), add rank and flag top 20
df <- variability %>%
  arrange(desc(variability)) %>%
  mutate(rank = row_number(),
         top20 = rank <= 20)

# 2) Plot: most variable at left (rank = 1)
ggplot(df, aes(x = rank, y = variability, color = top20)) +
  geom_linerange(aes(ymin = bootstrap_lower_bound, ymax = bootstrap_upper_bound),
                 linewidth = 0.25, alpha = 0.8) +
  geom_point(size = 1.6) +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey30"),
                     labels = c(`TRUE` = "Top 20", `FALSE` = "Others"),
                     guide = guide_legend(title = NULL)) +
  labs(x = "Sorted TFs (most variable → least)",
       y = "Variability") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())
top20 <- df %>% slice_head(n = 20)

p<-ggplot(top20, aes(x = reorder(name, variability), y = variability)) +
  geom_col(fill = "firebrick") +
  geom_errorbar(aes(ymin = bootstrap_lower_bound, ymax = bootstrap_upper_bound),
                width = 0.25) +
  coord_flip() +
  labs(x = "TF motif", y = "Variability",
       title = "Top 20 most variable TF motifs") +
  theme_minimal(base_size = 13)
#ggsave("late_phase_motifs.jpg")

