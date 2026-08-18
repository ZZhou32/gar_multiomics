#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(chromVAR)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(IRanges)
  library(BiocParallel)
  library(Matrix)
  library(motifmatchr)
  library(TFBSTools)
  library(pheatmap)
  library(JASPAR2022)
  library(ggplot2)
  library(BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2)
})

PEAK_SET_COLORS <- c(
  early_no_late = "#9ecae1",
  all_stages = "#d7301f",
  late_no_early = "#fdd0a2"
)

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
INPUT_DIR <- file.path(
  project_root,
  "GAR_ATAC_analysis",
  "stage_analysis",
  "output",
  "grouped_category_peak_lists"
)

INPUT_FILES <- c(
  early_no_late = file.path(INPUT_DIR, "all_early_no_late.tsv"),
  late_no_early = file.path(INPUT_DIR, "all_late_no_early.tsv"),
  all_stages = file.path(INPUT_DIR, "all_stages.tsv")
)

PEAK_UNIVERSE_BED <- file.path("/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_peaks/genome_wide/Corces_peaks.NONCODING.pad50.wholePeaks.bed"
)

BAMS_DIR <- file.path(project_root, "GAR_ATAC_mapped")
BAM_PATTERN <- "*_sorted_no_mito_resorted_no_dup_uniq.bam"
EXCLUDE_BAM_REGEX <- "^Gar_ATAC_head_heart_"
PAIRED_READS <- TRUE
BY_RG <- FALSE

OUTDIR <- file.path(script_dir, "output", "chromvar_peak_set_enrichment")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

GENOME <- BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2
JASPAR_OPTS <- list(
  collection = "CORE",
  tax_group = "vertebrates",
  all_versions = FALSE
)

N_WORKERS <- 8
STAGE_HEATMAP_TOP_N <- 30
register(MulticoreParam(workers = N_WORKERS))

# ============================ HELPERS ============================
extract_stage <- function(x) {
  stringr::str_match(x, "([0-9]+-[0-9]+)")[, 2]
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

read_peak_ids <- function(path) {
  stopifnot(file.exists(path))

  df <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (nrow(df) == 0) {
    stop("Peak list is empty: ", path)
  }

  peak_col <- intersect(c("peak_id", "PeakID"), colnames(df))
  if (length(peak_col) == 0) {
    peak_ids <- df[[1]]
  } else {
    peak_ids <- df[[peak_col[[1]]]]
  }

  peak_ids <- unique(peak_ids[!is.na(peak_ids) & nzchar(peak_ids)])
  if (length(peak_ids) == 0) {
    stop("No usable peak IDs found in: ", path)
  }

  peak_ids
}

peakid_to_gr <- function(peak_ids) {
  bad_ids <- peak_ids[!grepl("^[^:]+:\\d+-\\d+$", peak_ids)]
  if (length(bad_ids) > 0) {
    stop(
      "Found malformed peak IDs. Expected chr:start-end format.\n",
      paste(utils::head(bad_ids, 10), collapse = "\n")
    )
  }

  chrom <- sub(":.*$", "", peak_ids)
  start <- as.integer(sub("^.+:(\\d+)-\\d+$", "\\1", peak_ids))
  end <- as.integer(sub("^.+:\\d+-(\\d+)$", "\\1", peak_ids))

  GRanges(
    seqnames = chrom,
    ranges = IRanges(start = start, end = end),
    peak_id = peak_ids
  )
}

subset_counts_by_overlap <- function(se, peak_gr) {
  rr <- rowRanges(se)
  hits <- findOverlaps(rr, peak_gr, ignore.strand = TRUE)
  if (length(hits) == 0) {
    stop("No overlapping chromVAR peaks were found for this peak set.")
  }

  keep <- unique(queryHits(hits))
  matched_input <- unique(subjectHits(hits))

  subset_se <- se[keep, ]
  row_ranges <- rowRanges(subset_se)
  matched_peak_ids <- tibble(
    chromvar_peak = paste0(as.character(seqnames(row_ranges)), ":", start(row_ranges), "-", end(row_ranges)),
    seqnames = as.character(seqnames(row_ranges)),
    start = start(row_ranges),
    end = end(row_ranges)
  )

  list(
    se = subset_se,
    keep_idx = keep,
    n_input = length(peak_gr),
    n_matched_input = length(matched_input),
    n_chromvar_peaks = length(keep),
    matched_peak_ids = matched_peak_ids
  )
}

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
  bam_files <- list.files(bams_dir, pattern = glob2rx(bam_pattern), full.names = TRUE)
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

  message("[setup] loading peak universe BED: ", peaks_bed)
  peaks <- getPeaks(peaks_bed, sort_peaks = TRUE)
  peaks <- resize(peaks, width = 250, fix = "center")

  sample_names <- basename(bam_files)
  stage_values <- extract_stage(sample_names)
  if (any(is.na(stage_values))) {
    bad_samples <- sample_names[is.na(stage_values)]
    stop(
      "Could not extract stage from these sample names:\n",
      paste(bad_samples, collapse = "\n")
    )
  }

  stage_levels <- order_stage_levels(stage_values)
  col_data <- DataFrame(
    sample = sample_names,
    stage = factor(stage_values, levels = stage_levels)
  )

  message("[setup] reading fragment counts with chromVAR::getCounts()...")
  fragment_counts <- chromVAR::getCounts(
    alignment_files = bam_files,
    peaks = peaks,
    paired = paired_reads,
    by_rg = by_rg,
    format = "bam",
    colData = col_data
  )

  message("[setup] adding GC bias...")
  counts_gcbiased <- addGCBias(fragment_counts, genome = genome)

  message("[setup] filtering peaks...")
  counts_filtered <- filterPeaks(counts_gcbiased, non_overlapping = TRUE)

  saveRDS(fragment_counts, file.path(outdir, "gar.chromVAR.counts.rds"))
  saveRDS(counts_filtered, file.path(outdir, "gar.chromVAR.counts.filtered.rds"))

  summary_df <- tibble(
    object = c("fragment_counts", "counts_filtered"),
    n_peaks = c(nrow(fragment_counts), nrow(counts_filtered)),
    n_samples = c(ncol(fragment_counts), ncol(counts_filtered))
  )
  write_tsv(summary_df, file.path(outdir, "gar.chromVAR.counts.summary.tsv"))

  counts_filtered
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

build_motif_name_map <- function(jaspar_pfms) {
  setNames(
    nm = names(jaspar_pfms),
    object = vapply(
      names(jaspar_pfms),
      function(motif_id) tryCatch(name(jaspar_pfms[[motif_id]]), error = function(e) motif_id),
      character(1)
    )
  )
}

build_category_motif_annotations <- function(motif_match_matrix, keep_idx) {
  matched_subset <- motif_match_matrix[keep_idx, , drop = FALSE]
  keep_motifs <- Matrix::colSums(matched_subset) > 0
  if (!any(keep_motifs)) {
    stop("No motif matches were found within the selected peak set.")
  }

  annotation_mat <- Matrix::Matrix(
    FALSE,
    nrow = nrow(motif_match_matrix),
    ncol = sum(keep_motifs),
    sparse = TRUE,
    dimnames = list(rownames(motif_match_matrix), colnames(motif_match_matrix)[keep_motifs])
  )
  annotation_mat[keep_idx, ] <- matched_subset[, keep_motifs, drop = FALSE]
  annotation_mat
}

save_plot_variability <- function(var_df, label, outdir, top_n = 10) {
  plot_df <- var_df %>%
    filter(is.finite(variability), !is.na(variability)) %>%
    mutate(
      rank = row_number(),
      highlight = rank <= top_n
    )

  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  top_df <- plot_df %>%
    filter(highlight) %>%
    arrange(desc(variability))

  if (nrow(top_df) > 0) {
    min_gap <- max(plot_df$variability, na.rm = TRUE) * 0.035
    if (!is.finite(min_gap) || min_gap <= 0) {
      min_gap <- 0.2
    }

    top_df$label_y <- top_df$variability
    if (nrow(top_df) > 1) {
      for (i in 2:nrow(top_df)) {
        top_df$label_y[i] <- min(top_df$label_y[i], top_df$label_y[i - 1] - min_gap)
      }
    }
    top_df$label_y <- pmax(top_df$label_y, 0)
    top_df$label_x <- top_df$rank + max(plot_df$rank, na.rm = TRUE) * 0.03
  } else {
    top_df$label_y <- numeric(0)
    top_df$label_x <- numeric(0)
  }

  highlight_color <- unname(PEAK_SET_COLORS[label] %||% "#d7301f")

  p_var_ranked <- ggplot(plot_df, aes(x = rank, y = variability)) +
    geom_line(color = "black", linewidth = 0.35) +
    geom_point(color = "black", size = 1.1) +
    geom_point(
      data = top_df,
      color = highlight_color,
      size = 1.8
    ) +
    geom_segment(
      data = top_df,
      aes(xend = label_x, yend = label_y),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.25
    ) +
    geom_text(
      data = top_df,
      aes(x = label_x, y = label_y, label = name),
      inherit.aes = FALSE,
      hjust = 0,
      size = 3
    ) +
    labs(
      title = paste0("Motif variability: ", label),
      x = "ranked motifs",
      y = "accessibility variance"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.28))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 12) +
    theme(
      plot.margin = margin(10, 120, 10, 10),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black")
    )

  ggsave(
    file.path(outdir, paste0("plot_variability_", label, ".pdf")),
    p_var_ranked,
    width = 8.5,
    height = 7
  )
  ggsave(
    file.path(outdir, paste0("plot_variability_", label, ".png")),
    p_var_ranked,
    width = 8.5,
    height = 7,
    dpi = 300
  )
}

run_chromvar_set <- function(
  full_se,
  category_annotations,
  background_peaks,
  motif_name_map,
  label,
  outdir,
  n_selected_peaks
) {
  message("[", label, "] selected peaks: ", n_selected_peaks, " ; samples: ", ncol(full_se))

  message("[", label, "] computing deviations...")
  dev <- computeDeviations(
    object = full_se,
    annotations = category_annotations,
    background_peaks = background_peaks
  )

  message("[", label, "] computing variability...")
  var <- computeVariability(dev)

  saveRDS(dev, file.path(outdir, paste0("chromVAR_deviations_", label, ".rds")))
  saveRDS(var, file.path(outdir, paste0("chromVAR_variability_", label, ".rds")))

  var_df <- as.data.frame(var) %>%
    tibble::rownames_to_column("motif_id")
  if (!"name" %in% colnames(var_df)) {
    var_df$name <- unname(motif_name_map[var_df$motif_id])
  }
  missing_var_name <- is.na(var_df$name) | !nzchar(var_df$name)
  var_df$name[missing_var_name] <- var_df$motif_id[missing_var_name]
  var_df <- var_df %>% arrange(desc(variability))

  write_tsv(var_df, file.path(outdir, paste0("variability_", label, ".tsv")))
  save_plot_variability(var_df, label, outdir)

  dev_scores <- deviationScores(dev)
  dev_df <- tibble(
    motif_id = rownames(dev_scores),
    mean_deviation_z = rowMeans(dev_scores, na.rm = TRUE),
    median_deviation_z = apply(dev_scores, 1, median, na.rm = TRUE),
    sd_deviation_z = apply(dev_scores, 1, sd, na.rm = TRUE),
    max_abs_deviation_z = apply(abs(dev_scores), 1, max, na.rm = TRUE)
  )

  motif_meta <- tibble(
    motif_id = rownames(dev_scores),
    name = unname(motif_name_map[rownames(dev_scores)])
  ) %>%
    mutate(name = if_else(is.na(name) | !nzchar(name), motif_id, name))

  dev_df <- dev_df %>%
    left_join(motif_meta %>% select(motif_id, name), by = "motif_id") %>%
    relocate(name, .after = motif_id) %>%
    arrange(desc(mean_deviation_z))

  write_tsv(dev_df, file.path(outdir, paste0("mean_deviation_z_", label, ".tsv")))

  stage_values <- get_stage_values_from_se(full_se)
  if (all(is.na(stage_values)) || length(stage_values) != ncol(full_se)) {
    stop(
      "[", label, "] could not determine stage labels from chromVAR columns. ",
      "Expected stage information in colData or sample names like '21-22'."
    )
  }

  stage_levels <- order_stage_levels(stage_values)
  stage_score_mat <- sapply(stage_levels, function(stage) {
    rowMeans(dev_scores[, stage_values == stage, drop = FALSE], na.rm = TRUE)
  })
  stage_score_mat <- as.matrix(stage_score_mat)
  rownames(stage_score_mat) <- rownames(dev_scores)
  colnames(stage_score_mat) <- stage_levels

  stage_summary_df <- as.data.frame(stage_score_mat) %>%
    tibble::rownames_to_column("motif_id") %>%
    left_join(motif_meta %>% select(motif_id, name), by = "motif_id") %>%
    mutate(
      max_stage_mean_deviation_z = apply(stage_score_mat, 1, max, na.rm = TRUE),
      mean_stage_mean_deviation_z = rowMeans(stage_score_mat, na.rm = TRUE)
    ) %>%
    relocate(name, .after = motif_id) %>%
    arrange(desc(max_stage_mean_deviation_z), desc(mean_stage_mean_deviation_z))

  write_tsv(
    stage_summary_df,
    file.path(outdir, paste0("mean_deviation_z_by_stage_", label, ".tsv"))
  )

  top_stage_summary <- stage_summary_df %>% slice_head(n = STAGE_HEATMAP_TOP_N)
  top_stage_ids <- top_stage_summary$motif_id
  top_stage_mat <- stage_score_mat[top_stage_ids, , drop = FALSE]

  row_labels <- top_stage_summary$name
  missing_name <- is.na(row_labels) | !nzchar(row_labels)
  row_labels[missing_name] <- top_stage_summary$motif_id[missing_name]
  dupes <- duplicated(row_labels)
  row_labels[dupes] <- paste0(row_labels[dupes], " (", top_stage_summary$motif_id[dupes], ")")
  rownames(top_stage_mat) <- row_labels

  pdf(
    file.path(outdir, paste0("top", STAGE_HEATMAP_TOP_N, "_motif_by_stage_", label, ".pdf")),
    width = max(7, ncol(top_stage_mat) * 1.1),
    height = max(8, nrow(top_stage_mat) * 0.22)
  )
  pheatmap(
    top_stage_mat,
    color = colorRampPalette(c("#2b6cb0", "white", "#d73027"))(100),
    breaks = seq(-4, 4, length.out = 101),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    main = paste0(
      "Top ", STAGE_HEATMAP_TOP_N,
      " motifs by stage-mean deviation z-score: ", label
    ),
    fontsize_row = 8,
    fontsize_col = 10,
    border_color = NA
  )
  dev.off()

  top_var <- var_df %>% slice_head(n = 30)
  p_var <- ggplot(top_var, aes(x = reorder(name, variability), y = variability)) +
    geom_col(fill = "steelblue") +
    geom_errorbar(aes(ymin = bootstrap_lower_bound, ymax = bootstrap_upper_bound), width = 0.25) +
    coord_flip() +
    theme_minimal(base_size = 12) +
    labs(
      title = paste0("Top motif variability: ", label),
      x = "Motif",
      y = "chromVAR variability"
    )
  ggsave(file.path(outdir, paste0("top30_variability_", label, ".pdf")), p_var, width = 8.5, height = 7)

  top_mean <- dev_df %>% slice_head(n = 30)
  p_mean <- ggplot(top_mean, aes(x = reorder(name, mean_deviation_z), y = mean_deviation_z)) +
    geom_col(fill = "firebrick") +
    coord_flip() +
    theme_minimal(base_size = 12) +
    labs(
      title = paste0("Top mean deviation z-score motifs: ", label),
      x = "Motif",
      y = "Mean deviation z-score"
    )
  ggsave(file.path(outdir, paste0("top30_mean_deviation_z_", label, ".pdf")), p_mean, width = 8.5, height = 7)

  invisible(list(dev = dev, var = var, var_df = var_df, dev_df = dev_df))
}

# ============================ RUN ============================
counts_filtered <- build_counts_filtered(
  peaks_bed = PEAK_UNIVERSE_BED,
  bams_dir = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_mapped",
  bam_pattern = BAM_PATTERN,
  genome = GENOME,
  outdir = OUTDIR,
  exclude_bam_regex = EXCLUDE_BAM_REGEX,
  paired_reads = PAIRED_READS,
  by_rg = BY_RG
)

message("[setup] loading JASPAR motifs...")
motifs <- load_jaspar_motifs(JASPAR_OPTS)
motif_name_map <- build_motif_name_map(motifs)

message("[setup] computing background peaks across the full non-coding universe...")
background_peaks <- getBackgroundPeaks(object = counts_filtered)
saveRDS(background_peaks, file.path(OUTDIR, "gar.chromVAR.background_peaks.full_noncoding.rds"))

message("[setup] matching motifs across the full non-coding universe...")
motif_ix_full <- matchMotifs(motifs, counts_filtered, genome = GENOME)
motif_match_matrix <- motifMatches(motif_ix_full)
motif_match_matrix <- as(motif_match_matrix, "lgCMatrix")
rownames(motif_match_matrix) <- paste0(
  as.character(seqnames(rowRanges(counts_filtered))),
  ":",
  start(rowRanges(counts_filtered)),
  "-",
  end(rowRanges(counts_filtered))
)

mapping_summary <- vector("list", length(INPUT_FILES))
names(mapping_summary) <- names(INPUT_FILES)

for (label in names(INPUT_FILES)) {
  infile <- INPUT_FILES[[label]]
  message("[", label, "] reading peak IDs: ", infile)

  peak_ids <- read_peak_ids(infile)
  peak_gr <- peakid_to_gr(peak_ids)
  subset_info <- subset_counts_by_overlap(counts_filtered, peak_gr)

  write_tsv(
    subset_info$matched_peak_ids,
    file.path(OUTDIR, paste0("matched_chromvar_peaks_", label, ".tsv"))
  )

  mapping_summary[[label]] <- tibble(
    peak_set = label,
    input_peak_ids = subset_info$n_input,
    matched_input_peak_ids = subset_info$n_matched_input,
    chromvar_peak_rows = subset_info$n_chromvar_peaks
  )

  run_chromvar_set(
    full_se = counts_filtered,
    category_annotations = build_category_motif_annotations(
      motif_match_matrix = motif_match_matrix,
      keep_idx = subset_info$keep_idx
    ),
    background_peaks = background_peaks,
    motif_name_map = motif_name_map,
    label = label,
    outdir = OUTDIR,
    n_selected_peaks = subset_info$n_chromvar_peaks
  )
}

mapping_summary_df <- bind_rows(mapping_summary)
write_tsv(mapping_summary_df, file.path(OUTDIR, "peak_set_mapping_summary.tsv"))

message("[done] outputs written to: ", OUTDIR)
