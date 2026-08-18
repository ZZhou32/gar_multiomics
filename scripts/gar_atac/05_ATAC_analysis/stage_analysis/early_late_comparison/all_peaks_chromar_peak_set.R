#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(chromVAR)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(IRanges)
  library(BiocParallel)
  library(motifmatchr)
  library(TFBSTools)
  library(pheatmap)
  library(ggplot2)
  library(BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2)
})

  get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  
  if (length(file_arg) > 0) {
    return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
  }
  
  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(normalizePath(sys.frames()[[1]]$ofile, winslash = "/", mustWork = FALSE))
  }
  
  NULL
}

find_project_root <- function(start_dir = getwd()) {
  candidate <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
  
  repeat {
    has_markers <- dir.exists(file.path(candidate, "scripts")) &&
      dir.exists(file.path(candidate, "GAR_ATAC_analysis"))
    
    if (has_markers) {
      return(candidate)
    }
    
    parent <- dirname(candidate)
    if (identical(parent, candidate)) {
      break
    }
    
    candidate <- parent
  }
  
  stop(
    "Could not locate project root from: ", start_dir, ". ",
    "Expected a directory containing both 'scripts' and 'GAR_ATAC_analysis'."
  )
}

script_path <- get_script_path()
script_dir <- if (is.null(script_path)) {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  dirname(script_path)
}

project_root <- find_project_root(script_dir)

# ============================ CONFIG ============================

LABEL <- "all_noncoding"

PEAK_UNIVERSE_BED <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_peaks/genome_wide/Corces_peaks.NONCODING.pad50.wholePeaks.bed"

BAMS_DIR <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_mapped"
BAM_PATTERN <- "*_sorted_no_mito_resorted_no_dup_uniq.bam"
EXCLUDE_BAM_REGEX <- "^Gar_ATAC_head_heart_"

PAIRED_READS <- TRUE
BY_RG <- FALSE

OUTDIR <- file.path(script_dir, "output", "chromvar_all_noncoding")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

GENOME <- BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2

JASPAR_OPTS <- list(
  collection = "CORE",
  tax_group = "vertebrates",
  all_versions = FALSE
)

N_WORKERS <- 8
register(MulticoreParam(workers = N_WORKERS))

# Number of motifs to show in heatmaps
STAGE_HEATMAP_TOP_N <- 80

# Number of row clusters for final clustered heatmap
CLUSTER_K <- 6

# ============================ HELPERS ============================

extract_stage <- function(x) {
  x <- as.character(x)
  
  # Handles names like st_21_22, st-21-22, st_21_22_1, etc.
  m1 <- stringr::str_match(x, "st[_-]?([0-9]+)[_-]([0-9]+)")
  stage <- ifelse(
    !is.na(m1[, 1]),
    paste0(m1[, 2], "-", m1[, 3]),
    NA_character_
  )
  
  # Handles names already containing 21-22
  m2 <- stringr::str_match(x, "([0-9]+)-([0-9]+)")
  stage <- ifelse(
    is.na(stage) & !is.na(m2[, 1]),
    paste0(m2[, 2], "-", m2[, 3]),
    stage
  )
  
  stage
}

order_stage_levels <- function(stage_values) {
  unique_stages <- unique(stage_values[!is.na(stage_values)])
  
  if (length(unique_stages) == 0) {
    return(character(0))
  }
  
  stage_starts <- as.integer(sub("-.*$", "", unique_stages))
  unique_stages[order(stage_starts, unique_stages)]
}

get_stage_values_from_se <- function(se) {
  coldata_df <- as.data.frame(colData(se))
  
  candidate_fields <- c("stage", "Stage", "sample", "Sample")
  
  for (field in candidate_fields) {
    if (field %in% colnames(coldata_df)) {
      stage_values <- extract_stage(as.character(coldata_df[[field]]))
      
      if (length(stage_values) == ncol(se) && any(!is.na(stage_values))) {
        return(stage_values)
      }
    }
  }
  
  stage_values <- extract_stage(colnames(se))
  
  if (length(stage_values) == ncol(se) && any(!is.na(stage_values))) {
    return(stage_values)
  }
  
  rep(NA_character_, ncol(se))
}

row_zscore_matrix <- function(mat) {
  mat <- as.matrix(mat)
  
  z <- t(apply(mat, 1, function(x) {
    m <- mean(x, na.rm = TRUE)
    s <- sd(x, na.rm = TRUE)
    
    if (is.na(s) || s == 0) {
      rep(0, length(x))
    } else {
      (x - m) / s
    }
  }))
  
  rownames(z) <- rownames(mat)
  colnames(z) <- colnames(mat)
  
  z
}

impute_na_by_row_mean <- function(mat) {
  mat <- as.matrix(mat)
  
  for (i in seq_len(nrow(mat))) {
    x <- mat[i, ]
    
    if (all(is.na(x))) {
      mat[i, ] <- 0
    } else if (any(is.na(x))) {
      mat[i, is.na(x)] <- mean(x, na.rm = TRUE)
    }
  }
  
  mat
}

make_motif_labels <- function(name, motif_id) {
  labels <- ifelse(!is.na(name) & nzchar(name), name, motif_id)
  make.unique(labels, sep = "_")
}

# ============================ BUILD COUNTS ============================

build_counts_filtered <- function(
    peaks_bed,
    bams_dir,
    bam_pattern,
    genome,
    outdir,
    exclude_bam_regex = NULL,
    paired_reads = TRUE,
    by_rg = FALSE
) {
  stopifnot(file.exists(peaks_bed))
  stopifnot(dir.exists(bams_dir))
  
  message("[setup] collecting BAMs from: ", bams_dir)
  
  bam_files <- list.files(
    bams_dir,
    pattern = glob2rx(bam_pattern),
    full.names = TRUE
  )
  
  if (length(bam_files) == 0) {
    stop("No BAMs found in ", bams_dir, " matching pattern: ", bam_pattern)
  }
  
  if (!is.null(exclude_bam_regex) && nzchar(exclude_bam_regex)) {
    bam_files <- bam_files[!grepl(exclude_bam_regex, basename(bam_files))]
  }
  
  if (length(bam_files) == 0) {
    stop("No BAMs remain after applying exclude regex: ", exclude_bam_regex)
  }
  
  missing_bai <- bam_files[!file.exists(paste0(bam_files, ".bai"))]
  
  if (length(missing_bai) > 0) {
    stop(
      "These BAMs are missing .bai indexes:\n",
      paste(missing_bai, collapse = "\n"),
      "\nIndex them with: samtools index <bam>"
    )
  }
  
  message("[setup] loading all non-coding peaks from: ", peaks_bed)
  
  peaks <- getPeaks(peaks_bed, sort_peaks = TRUE)
  
  # chromVAR commonly uses fixed-width peaks centered on summits/peak centers
  peaks <- resize(peaks, width = 250, fix = "center")
  
  sample_names <- basename(bam_files)
  stage_values <- extract_stage(sample_names)
  
  if (any(is.na(stage_values))) {
    bad_samples <- sample_names[is.na(stage_values)]
    
    stop(
      "Could not extract stage from these sample names:\n",
      paste(bad_samples, collapse = "\n"),
      "\nExpected stage information like 21-22 or st_21_22."
    )
  }
  
  stage_levels <- order_stage_levels(stage_values)
  
  col_data <- DataFrame(
    sample = sample_names,
    stage = factor(stage_values, levels = stage_levels)
  )
  
  message("[setup] reading fragment counts with chromVAR::getCounts()")
  
  fragment_counts <- chromVAR::getCounts(
    alignment_files = bam_files,
    peaks = peaks,
    paired = paired_reads,
    by_rg = by_rg,
    format = "bam",
    colData = col_data
  )
  
  message("[setup] adding GC bias")
  
  counts_gcbiased <- addGCBias(fragment_counts, genome = genome)
  
  message("[setup] filtering peaks")
  
  counts_filtered <- filterPeaks(
    counts_gcbiased,
    non_overlapping = TRUE
  )
  
  saveRDS(
    fragment_counts,
    file.path(outdir, "gar.chromVAR.all_noncoding.counts.rds")
  )
  
  saveRDS(
    counts_filtered,
    file.path(outdir, "gar.chromVAR.all_noncoding.counts.filtered.rds")
  )
  
  summary_df <- tibble(
    object = c("fragment_counts", "counts_filtered"),
    n_peaks = c(nrow(fragment_counts), nrow(counts_filtered)),
    n_samples = c(ncol(fragment_counts), ncol(counts_filtered))
  )
  
  write_tsv(
    summary_df,
    file.path(outdir, "gar.chromVAR.all_noncoding.counts.summary.tsv")
  )
  
  counts_filtered
}

# ============================ LOAD MOTIFS ============================

load_jaspar_motifs <- function(opts) {
  if (requireNamespace("JASPAR2024", quietly = TRUE)) {
    if (!requireNamespace("RSQLite", quietly = TRUE)) {
      stop("Package 'RSQLite' is required to load motifs from JASPAR2024.")
    }
    
    jaspar2024 <- getExportedValue("JASPAR2024", "JASPAR2024")
    jaspar_db <- getExportedValue("JASPAR2024", "db")
    
    con <- RSQLite::dbConnect(
      RSQLite::SQLite(),
      jaspar_db(jaspar2024())
    )
    
    on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
    
    message("[setup] using JASPAR2024 via SQLiteConnection")
    
    return(TFBSTools::getMatrixSet(con, opts))
  }
  
  if (requireNamespace("JASPAR2022", quietly = TRUE)) {
    message("[setup] using JASPAR2022 package object")
    
    return(
      TFBSTools::getMatrixSet(
        getExportedValue("JASPAR2022", "JASPAR2022"),
        opts
      )
    )
  }
  
  if (requireNamespace("JASPAR2016", quietly = TRUE)) {
    message("[setup] using JASPAR2016 package object")
    
    return(
      TFBSTools::getMatrixSet(
        getExportedValue("JASPAR2016", "JASPAR2016"),
        opts
      )
    )
  }
  
  stop(
    "No supported JASPAR data package is installed. ",
    "Install one of: JASPAR2024, JASPAR2022, or JASPAR2016."
  )
}

# ============================ CHROMVAR ANALYSIS ============================

run_chromvar_all_noncoding <- function(se, motifs, genome, label, outdir) {
  message("[", label, "] peaks: ", nrow(se), " ; samples: ", ncol(se))
  
  message("[", label, "] matching motifs")
  motif_ix <- matchMotifs(motifs, se, genome = genome)
  
  message("[", label, "] computing deviations")
  dev <- computeDeviations(
    object = se,
    annotations = motif_ix
  )
  
  message("[", label, "] computing motif variability")
  var <- computeVariability(dev)
  
  saveRDS(
    dev,
    file.path(outdir, paste0("chromVAR_deviations_", label, ".rds"))
  )
  
  saveRDS(
    var,
    file.path(outdir, paste0("chromVAR_variability_", label, ".rds"))
  )
  
  # ----------------------------
  # Motif metadata
  # ----------------------------
  
  motif_meta <- as.data.frame(rowData(dev)) %>%
    tibble::rownames_to_column("motif_id")
  
  if (!"name" %in% colnames(motif_meta)) {
    motif_meta$name <- motif_meta$motif_id
  }
  
  # ----------------------------
  # Variability table
  # ----------------------------
  
  var_df <- as.data.frame(var) %>%
    tibble::rownames_to_column("motif_id")
  
  if (!"name" %in% colnames(var_df)) {
    var_df <- var_df %>%
      left_join(motif_meta %>% select(motif_id, name), by = "motif_id")
  }
  
  var_df <- var_df %>%
    arrange(desc(variability))
  
  write_tsv(
    var_df,
    file.path(outdir, paste0("variability_", label, ".tsv"))
  )
  
  # ----------------------------
  # Deviation score summary
  # ----------------------------
  
  dev_scores <- deviationScores(dev)
  
  dev_df <- tibble(
    motif_id = rownames(dev_scores),
    mean_deviation_z = rowMeans(dev_scores, na.rm = TRUE),
    median_deviation_z = apply(dev_scores, 1, median, na.rm = TRUE),
    sd_deviation_z = apply(dev_scores, 1, sd, na.rm = TRUE),
    max_abs_deviation_z = apply(abs(dev_scores), 1, max, na.rm = TRUE)
  ) %>%
    left_join(motif_meta %>% select(motif_id, name), by = "motif_id") %>%
    relocate(name, .after = motif_id) %>%
    arrange(desc(max_abs_deviation_z), desc(sd_deviation_z))
  
  write_tsv(
    dev_df,
    file.path(outdir, paste0("deviation_summary_", label, ".tsv"))
  )
  
  # ----------------------------
  # Stage-level mean deviation z-score
  # ----------------------------
  
  stage_values <- get_stage_values_from_se(se)
  
  if (all(is.na(stage_values)) || length(stage_values) != ncol(se)) {
    stop(
      "[", label, "] could not determine stage labels from chromVAR columns. ",
      "Expected stage information in colData or sample names like 21-22 or st_21_22."
    )
  }
  
  stage_levels <- order_stage_levels(stage_values)
  
  stage_score_mat <- sapply(stage_levels, function(stage) {
    rowMeans(
      dev_scores[, stage_values == stage, drop = FALSE],
      na.rm = TRUE
    )
  })
  
  stage_score_mat <- as.matrix(stage_score_mat)
  rownames(stage_score_mat) <- rownames(dev_scores)
  colnames(stage_score_mat) <- stage_levels
  
  write_tsv(
    as.data.frame(stage_score_mat) %>%
      tibble::rownames_to_column("motif_id"),
    file.path(outdir, paste0("stage_mean_deviation_matrix_", label, ".tsv"))
  )
  
  stage_summary_df <- as.data.frame(stage_score_mat) %>%
    tibble::rownames_to_column("motif_id") %>%
    left_join(motif_meta %>% select(motif_id, name), by = "motif_id") %>%
    mutate(
      max_stage_mean_deviation_z = apply(stage_score_mat, 1, max, na.rm = TRUE),
      min_stage_mean_deviation_z = apply(stage_score_mat, 1, min, na.rm = TRUE),
      abs_max_min_stage_mean_deviation_z =
        abs(max_stage_mean_deviation_z - min_stage_mean_deviation_z),
      max_abs_stage_mean_deviation_z = apply(abs(stage_score_mat), 1, max, na.rm = TRUE),
      mean_stage_mean_deviation_z = rowMeans(stage_score_mat, na.rm = TRUE),
      sd_stage_mean_deviation_z = apply(stage_score_mat, 1, sd, na.rm = TRUE)
    ) %>%
    relocate(name, .after = motif_id) %>%
    arrange(
      desc(abs_max_min_stage_mean_deviation_z),
      desc(max_abs_stage_mean_deviation_z)
    )
  
  write_tsv(
    stage_summary_df,
    file.path(outdir, paste0("mean_deviation_z_by_stage_", label, ".tsv"))
  )
  
  # ============================
  # Heatmap 1: raw chromVAR stage-mean deviation
  # ============================
  
  top_stage_summary <- stage_summary_df %>%
    slice_head(n = STAGE_HEATMAP_TOP_N) %>%
    mutate(row_label = make_motif_labels(name, motif_id))
  
  top_stage_ids <- top_stage_summary$motif_id
  
  top_stage_mat_raw <- stage_score_mat[top_stage_ids, , drop = FALSE]
  rownames(top_stage_mat_raw) <- top_stage_summary$row_label
  
  top_stage_mat_raw <- impute_na_by_row_mean(top_stage_mat_raw)
  
  pdf(
    file.path(
      outdir,
      paste0("top", STAGE_HEATMAP_TOP_N, "_motif_raw_stage_deviation_", label, ".pdf")
    ),
    width = max(7, ncol(top_stage_mat_raw) * 1.1),
    height = max(8, nrow(top_stage_mat_raw) * 0.22)
  )
  
  pheatmap(
    top_stage_mat_raw,
    color = colorRampPalette(c("#2b6cb0", "white", "#d73027"))(100),
    breaks = seq(-4, 4, length.out = 101),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    main = paste0(
      "Top ", STAGE_HEATMAP_TOP_N,
      " motifs by chromVAR stage deviation: ", label
    ),
    fontsize_row = 7,
    fontsize_col = 10,
    border_color = NA
  )
  
  dev.off()
  
  # ============================
  # Heatmap 2: clustered temporal-pattern heatmap
  # Row z-score across stages before clustering
  # ============================
  
  top_stage_mat_pattern <- row_zscore_matrix(top_stage_mat_raw)
  top_stage_mat_pattern <- impute_na_by_row_mean(top_stage_mat_pattern)
  
  if (nrow(top_stage_mat_pattern) >= 2) {
    row_cor <- cor(
      t(top_stage_mat_pattern),
      method = "pearson",
      use = "pairwise.complete.obs"
    )
    
    row_cor[is.na(row_cor)] <- 0
    
    row_dist <- as.dist(1 - row_cor)
    row_hclust <- hclust(row_dist, method = "average")
    
    cluster_k_use <- min(CLUSTER_K, nrow(top_stage_mat_pattern))
    motif_clusters <- cutree(row_hclust, k = cluster_k_use)
    
    annotation_row <- data.frame(
      cluster = factor(motif_clusters)
    )
    
    rownames(annotation_row) <- names(motif_clusters)
    
    cluster_df <- top_stage_summary %>%
      mutate(
        cluster = motif_clusters[row_label]
      ) %>%
      select(
        row_label,
        motif_id,
        name,
        cluster,
        abs_max_min_stage_mean_deviation_z,
        max_abs_stage_mean_deviation_z,
        sd_stage_mean_deviation_z
      ) %>%
      arrange(cluster, desc(abs_max_min_stage_mean_deviation_z))
    
    write_tsv(
      cluster_df,
      file.path(
        outdir,
        paste0("top", STAGE_HEATMAP_TOP_N, "_motif_stage_clusters_", label, ".tsv")
      )
    )
    
  } else {
    row_hclust <- FALSE
    annotation_row <- NULL
  }
  
  pdf(
    file.path(
      outdir,
      paste0("top", STAGE_HEATMAP_TOP_N, "_motif_clustered_temporal_pattern_", label, ".pdf")
    ),
    width = max(7, ncol(top_stage_mat_pattern) * 1.1),
    height = max(8, nrow(top_stage_mat_pattern) * 0.22)
  )
  
  pheatmap(
    top_stage_mat_pattern,
    color = colorRampPalette(c("#2b6cb0", "white", "#d73027"))(100),
    breaks = seq(-2.5, 2.5, length.out = 101),
    cluster_rows = row_hclust,
    cluster_cols = FALSE,
    annotation_row = annotation_row,
    show_rownames = TRUE,
    show_colnames = TRUE,
    main = paste0(
      "Clustered motif temporal patterns: ", label,
      "\nrow z-score of stage-mean chromVAR deviation"
    ),
    fontsize_row = 7,
    fontsize_col = 10,
    border_color = NA
  )
  
  dev.off()
  
  # ============================
  # Cluster-average line plot
  # ============================
  
  if (exists("cluster_df")) {
    cluster_profile_df <- top_stage_mat_pattern %>%
      as.data.frame() %>%
      tibble::rownames_to_column("row_label") %>%
      pivot_longer(
        cols = all_of(stage_levels),
        names_to = "stage",
        values_to = "row_z_deviation"
      ) %>%
      left_join(cluster_df %>% select(row_label, cluster), by = "row_label") %>%
      mutate(
        stage = factor(stage, levels = stage_levels),
        cluster = factor(cluster)
      ) %>%
      group_by(cluster, stage) %>%
      summarise(
        mean_row_z_deviation = mean(row_z_deviation, na.rm = TRUE),
        .groups = "drop"
      )
    
    p_cluster <- ggplot(
      cluster_profile_df,
      aes(
        x = stage,
        y = mean_row_z_deviation,
        group = cluster,
        color = cluster
      )
    ) +
      geom_line(linewidth = 1) +
      geom_point(size = 2) +
      theme_minimal(base_size = 12) +
      labs(
        title = paste0("Mean temporal profile of motif clusters: ", label),
        x = "Stage",
        y = "Mean row-z chromVAR deviation",
        color = "Cluster"
      ) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    
    ggsave(
      file.path(
        outdir,
        paste0("top", STAGE_HEATMAP_TOP_N, "_motif_cluster_mean_profiles_", label, ".pdf")
      ),
      p_cluster,
      width = 8.5,
      height = 5
    )
  }
  
  # ============================
  # Barplot: top variable motifs
  # ============================
  
  top_var <- var_df %>%
    slice_head(n = 30)
  
  p_var <- ggplot(top_var, aes(x = reorder(name, variability), y = variability)) +
    geom_col(fill = "steelblue") +
    coord_flip() +
    theme_minimal(base_size = 12) +
    labs(
      title = paste0("Top motif variability: ", label),
      x = "Motif",
      y = "chromVAR variability"
    )
  
  if (
    all(c("bootstrap_lower_bound", "bootstrap_upper_bound") %in% colnames(top_var))
  ) {
    p_var <- p_var +
      geom_errorbar(
        aes(
          ymin = bootstrap_lower_bound,
          ymax = bootstrap_upper_bound
        ),
        width = 0.25
      )
  }
  
  ggsave(
    file.path(outdir, paste0("top30_variability_", label, ".pdf")),
    p_var,
    width = 8.5,
    height = 7
  )
  
  # ============================
  # Barplot: top dynamic stage motifs
  # ============================
  
  top_dynamic <- stage_summary_df %>%
    slice_head(n = 30)
  
  p_dynamic <- ggplot(
    top_dynamic,
    aes(
      x = reorder(name, abs_max_min_stage_mean_deviation_z),
      y = abs_max_min_stage_mean_deviation_z
    )
  ) +
    geom_col(fill = "firebrick") +
    coord_flip() +
    theme_minimal(base_size = 12) +
    labs(
      title = paste0("Top dynamic motifs across stages: ", label),
      x = "Motif",
      y = "abs(max - min) stage-mean chromVAR deviation"
    )
  
  ggsave(
    file.path(outdir, paste0("top30_dynamic_stage_deviation_", label, ".pdf")),
    p_dynamic,
    width = 8.5,
    height = 7
  )
  
  invisible(
    list(
      dev = dev,
      var = var,
      var_df = var_df,
      dev_df = dev_df,
      stage_summary_df = stage_summary_df,
      stage_score_mat = stage_score_mat
    )
  )
}

# ============================ RUN ============================

message("[run] starting chromVAR analysis on all non-coding peaks")

counts_filtered <- build_counts_filtered(
  peaks_bed = PEAK_UNIVERSE_BED,
  bams_dir = BAMS_DIR,
  bam_pattern = BAM_PATTERN,
  genome = GENOME,
  outdir = OUTDIR,
  exclude_bam_regex = EXCLUDE_BAM_REGEX,
  paired_reads = PAIRED_READS,
  by_rg = BY_RG
)

message("[setup] loading JASPAR motifs")
motifs <- load_jaspar_motifs(JASPAR_OPTS)

result <- run_chromvar_all_noncoding(
  se = counts_filtered,
  motifs = motifs,
  genome = GENOME,
  label = LABEL,
  outdir = OUTDIR
)
