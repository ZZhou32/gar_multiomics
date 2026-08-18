#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
  library(motifmatchr)
  library(TFBSTools)
  library(BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2)
})

parse_args <- function(args) {
  defaults <- list(
    input_dir = NULL,
    peak_universe_table = NULL,
    peak_universe_bed = NULL,
    outdir = NULL
  )

  if (length(args) == 0) {
    return(defaults)
  }

  parsed <- defaults
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop("Unexpected argument: ", key)
    }
    if (i == length(args)) {
      stop("Missing value for argument: ", key)
    }

    value <- args[[i + 1L]]
    key_name <- sub("^--", "", key)
    key_name <- gsub("-", "_", key_name)

    if (!key_name %in% names(parsed)) {
      stop("Unknown argument: ", key)
    }

    parsed[[key_name]] <- value
    i <- i + 2L
  }

  parsed
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

PEAK_SET_COLORS <- c(
  early_no_late = "#9ecae1",
  all_stages = "#d7301f",
  late_no_early = "#fdd0a2"
)

PEAK_SET_LABELS <- c(
  early_no_late = "All Early, No Late",
  all_stages = "All Stages",
  late_no_early = "All Late, No Early"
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

write_tsv_base <- function(df, path) {
  utils::write.table(
    df,
    file = path,
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE
  )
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

read_peak_ids <- function(path) {
  stopifnot(file.exists(path))

  df <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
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

read_universe_bed <- function(path) {
  stopifnot(file.exists(path))

  df <- utils::read.delim(
    path,
    sep = "\t",
    header = FALSE,
    comment.char = "#",
    stringsAsFactors = FALSE
  )
  if (ncol(df) < 3) {
    stop("Peak universe BED must have at least 3 columns: ", path)
  }

  colnames(df)[1:3] <- c("chr", "start", "end")
  df <- data.frame(
    chr = as.character(df$chr),
    start = as.integer(df$start),
    end = as.integer(df$end),
    peak_id = paste0(as.character(df$chr), ":", as.integer(df$start), "-", as.integer(df$end)),
    stringsAsFactors = FALSE
  )
  df <- df[!duplicated(df$peak_id), , drop = FALSE]

  if (any(is.na(df$start)) || any(is.na(df$end))) {
    stop("Universe BED contains missing start/end coordinates: ", path)
  }

  df
}

read_universe_table <- function(path) {
  stopifnot(file.exists(path))

  df <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_cols <- c("chr", "start", "end", "peak_id")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(
      "Universe table is missing required columns: ",
      paste(missing_cols, collapse = ", "),
      "\nPath: ", path
    )
  }

  out <- data.frame(
    chr = as.character(df$chr),
    start = as.integer(df$start),
    end = as.integer(df$end),
    peak_id = as.character(df$peak_id),
    stringsAsFactors = FALSE
  )
  out <- out[!duplicated(out$peak_id), , drop = FALSE]

  if (nrow(out) == 0) {
    stop("Universe table is empty after deduplicating peak_id values: ", path)
  }
  if (any(is.na(out$chr)) || any(is.na(out$start)) || any(is.na(out$end)) || any(is.na(out$peak_id))) {
    stop("Universe table contains missing chr/start/end/peak_id values: ", path)
  }

  out
}

make_peak_granges <- function(peak_df) {
  GRanges(
    seqnames = peak_df$chr,
    ranges = IRanges(start = peak_df$start, end = peak_df$end),
    peak_id = peak_df$peak_id
  )
}

fisher_enrichment_for_comparison <- function(
  comparison_label,
  selected_ids,
  background_ids,
  motif_match_matrix,
  motif_name_map
) {
  all_peak_ids <- rownames(motif_match_matrix)
  selected_flag <- all_peak_ids %in% selected_ids
  background_flag <- all_peak_ids %in% background_ids

  selected_n <- sum(selected_flag)
  background_n <- sum(background_flag)

  if (selected_n == 0) {
    stop("Selected peak set is empty for comparison: ", comparison_label)
  }
  if (background_n == 0) {
    stop("Background peak set is empty for comparison: ", comparison_label)
  }
  if (any(selected_flag & background_flag)) {
    stop("Selected and background peaks overlap for comparison: ", comparison_label)
  }

  result_list <- lapply(seq_len(ncol(motif_match_matrix)), function(j) {
    motif_id <- colnames(motif_match_matrix)[j]
    tf_name <- motif_name_map[motif_id]
    if (is.na(tf_name) || !nzchar(tf_name)) {
      tf_name <- motif_id
    }

    motif_present <- motif_match_matrix[, j]

    in_selected_and_motif <- sum(selected_flag & motif_present)
    in_selected_no_motif <- sum(selected_flag & !motif_present)
    in_background_and_motif <- sum(background_flag & motif_present)
    in_background_no_motif <- sum(background_flag & !motif_present)

    fisher_mat <- matrix(
      c(
        in_selected_and_motif,
        in_selected_no_motif,
        in_background_and_motif,
        in_background_no_motif
      ),
      nrow = 2,
      byrow = TRUE
    )
    fisher_res <- suppressWarnings(fisher.test(fisher_mat, alternative = "greater"))

    data.frame(
      comparison = comparison_label,
      motif_id = motif_id,
      tf_name = tf_name,
      selected_peaks = selected_n,
      background_peaks = background_n,
      selected_with_motif = in_selected_and_motif,
      selected_without_motif = in_selected_no_motif,
      background_with_motif = in_background_and_motif,
      background_without_motif = in_background_no_motif,
      selected_fraction = in_selected_and_motif / selected_n,
      background_fraction = in_background_and_motif / background_n,
      fraction_difference = (in_selected_and_motif / selected_n) - (in_background_and_motif / background_n),
      odds_ratio = unname(fisher_res$estimate),
      p_value = fisher_res$p.value,
      stringsAsFactors = FALSE
    )
  })

  result_df <- do.call(rbind, result_list)
  result_df$fdr <- p.adjust(result_df$p_value, method = "BH")
  result_df$log2_odds_ratio <- log2(result_df$odds_ratio)
  result_df[order(result_df$fdr, -result_df$odds_ratio, -result_df$selected_with_motif), , drop = FALSE]
}

plot_top_motifs <- function(enrichment_df, title_text, out_prefix, top_n = 20) {
  keep <- is.finite(enrichment_df$fdr) & !is.na(enrichment_df$fdr) & enrichment_df$selected_with_motif > 0
  plot_df <- enrichment_df[keep, , drop = FALSE]
  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  plot_df$fdr_plot <- pmax(plot_df$fdr, .Machine$double.xmin)
  plot_df$score <- -log10(plot_df$fdr_plot)
  plot_df$display_name <- paste0(plot_df$tf_name, " (", plot_df$motif_id, ")")
  plot_df <- plot_df[order(plot_df$fdr, -plot_df$odds_ratio, -plot_df$selected_with_motif), , drop = FALSE]
  plot_df <- utils::head(plot_df, top_n)

  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  draw_plot <- function() {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par), add = TRUE)

    y_positions <- seq_len(nrow(plot_df))
    point_cex <- 0.7 + 2.3 * (plot_df$selected_with_motif / max(plot_df$selected_with_motif))
    point_col <- ifelse(plot_df$fraction_difference >= 0, "#b22222", "#2b6cb0")

    par(mar = c(5.1, 16.1, 4.1, 2.1))
    plot(
      plot_df$score,
      y_positions,
      pch = 16,
      cex = point_cex,
      col = point_col,
      yaxt = "n",
      ylab = "",
      xlab = expression(-log[10]("FDR")),
      main = title_text
    )
    axis(2, at = y_positions, labels = plot_df$display_name, las = 2, cex.axis = 0.7)
    abline(v = -log10(0.05), lty = 2, col = "grey60")
  }

  grDevices::png(paste0(out_prefix, ".png"), width = 1400, height = 1000, res = 150)
  draw_plot()
  grDevices::dev.off()

  grDevices::pdf(paste0(out_prefix, ".pdf"), width = 10, height = 7)
  draw_plot()
  grDevices::dev.off()
}

plot_ranked_category_enrichment <- function(enrichment_df, peak_set_name, out_prefix, top_n = 10) {
  plot_df <- enrichment_df[
    is.finite(enrichment_df$fdr) &
      !is.na(enrichment_df$fdr) &
      is.finite(enrichment_df$odds_ratio) &
      !is.na(enrichment_df$odds_ratio) &
      enrichment_df$selected_with_motif > 0,
    ,
    drop = FALSE
  ]
  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  plot_df$fdr_plot <- pmax(plot_df$fdr, .Machine$double.xmin)
  plot_df$score <- -log10(plot_df$fdr_plot)
  plot_df$tf_name[is.na(plot_df$tf_name) | !nzchar(plot_df$tf_name)] <- plot_df$motif_id[
    is.na(plot_df$tf_name) | !nzchar(plot_df$tf_name)
  ]
  plot_df <- plot_df[
    order(-plot_df$score, -plot_df$odds_ratio, -plot_df$fraction_difference, plot_df$tf_name),
    ,
    drop = FALSE
  ]
  plot_df$rank <- seq_len(nrow(plot_df))
  plot_df$highlight <- plot_df$rank <= top_n

  top_df <- plot_df[plot_df$highlight, , drop = FALSE]
  if (nrow(top_df) > 0) {
    min_gap <- max(plot_df$score, na.rm = TRUE) * 0.035
    if (!is.finite(min_gap) || min_gap <= 0) {
      min_gap <- 0.2
    }

    top_df$label_y <- top_df$score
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

  highlight_color <- unname(PEAK_SET_COLORS[peak_set_name] %||% "#d7301f")
  title_label <- unname(PEAK_SET_LABELS[peak_set_name] %||% peak_set_name)

  p <- ggplot(plot_df, aes(x = rank, y = score)) +
    geom_line(color = "black", linewidth = 0.35) +
    geom_point(color = "black", size = 1.1) +
    geom_point(
      data = top_df,
      color = highlight_color,
      size =3
    ) +
    geom_segment(
      data = top_df,
      aes(x = rank, y = score, xend = label_x, yend = label_y),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.25
    ) +
    geom_text(
      data = top_df,
      aes(x = label_x, y = label_y, label = tf_name),
      inherit.aes = FALSE,
      hjust = 0,
      size =6
    ) +
    labs(
      title = paste0("Motif enrichment vs non-coding background: ", title_label),
      x = "ranked motifs",
      y = expression(-log[10]("FDR"))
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

  ggplot2::ggsave(
    paste0(out_prefix, ".pdf"),
    p,
    width = 8.5,
    height = 7
  )
  ggplot2::ggsave(
    paste0(out_prefix, ".png"),
    p,
    width = 8.5,
    height = 7,
    dpi = 300
  )
}

script_path <- get_script_path()
script_dir <- if (is.null(script_path)) {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  dirname(script_path)
}
project_root <- find_project_root(script_dir)
cli_args <- parse_args(commandArgs(trailingOnly = TRUE))

input_dir <- cli_args$input_dir %||% file.path(
  project_root,
  "GAR_ATAC_analysis",
  "stage_analysis",
  "output",
  "grouped_category_peak_lists"
)

input_files <- c(
  early_no_late = file.path(input_dir, "all_early_no_late.tsv"),
  late_no_early = file.path(input_dir, "all_late_no_early.tsv"),
  all_stages = file.path(input_dir, "all_stages.tsv")
)

peak_universe_table <- cli_args$peak_universe_table %||% file.path(
  project_root,
  "GAR_ATAC_analysis",
  "stage_analysis",
  "output",
  "Gar_ATAC_whole_embryo_NONCODING_presence_absence_matrix.tsv"
)

peak_universe_bed <- cli_args$peak_universe_bed %||% file.path(
  project_root,
  "GAR_ATAC_peaks",
  "genome_wide",
  "Corces_peaks.NONCODING.pad50.wholePeaks.bed"
)

outdir <- cli_args$outdir %||% file.path(project_root, "output", "stage_peak_set_motif_enrichment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

genome_obj <- BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2::BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2
jaspar_opts <- list(
  collection = "CORE",
  tax_group = "vertebrates",
  all_versions = FALSE
)

if (file.exists(peak_universe_table)) {
  message("[setup] reading universe peaks from noncoding presence matrix: ", peak_universe_table)
  universe_df <- read_universe_table(peak_universe_table)
  universe_source <- peak_universe_table
} else {
  message("[setup] reading universe peaks from BED fallback: ", peak_universe_bed)
  universe_df <- read_universe_bed(peak_universe_bed)
  universe_source <- peak_universe_bed
}

universe_peak_ids <- universe_df$peak_id
universe_gr <- make_peak_granges(universe_df)

message("[setup] reading grouped peak sets from: ", input_dir)
peak_sets <- lapply(input_files, read_peak_ids)

grouped_mtimes <- file.info(input_files)$mtime
if (file.exists(universe_source)) {
  universe_mtime <- file.info(universe_source)$mtime
  if (any(grouped_mtimes < universe_mtime, na.rm = TRUE)) {
    warning(
      "Some grouped peak-set files are older than the chosen universe source.\n",
      "This often means the grouped files were not regenerated after the peak universe changed.\n",
      "Universe source: ", universe_source, " (", universe_mtime, ")\n",
      paste(
        paste0(names(grouped_mtimes), ": ", grouped_mtimes),
        collapse = "\n"
      )
    )
  }
}

missing_by_set <- lapply(peak_sets, function(ids) setdiff(ids, universe_peak_ids))
bad_sets <- names(which(vapply(missing_by_set, length, integer(1)) > 0))
if (length(bad_sets) > 0) {
  bad_msg <- vapply(
    bad_sets,
    function(set_name) {
      missing_preview <- head(missing_by_set[[set_name]], 10)
      paste0(
        set_name, " missing peaks (showing up to 10): ",
        paste(missing_preview, collapse = ", ")
      )
    },
    character(1)
  )
  stop("Some grouped peak sets contain IDs missing from the universe.\n", paste(bad_msg, collapse = "\n"))
}

peak_set_size_df <- data.frame(
  peak_set = names(peak_sets),
  n_peaks = vapply(peak_sets, length, integer(1)),
  stringsAsFactors = FALSE
)
write_tsv_base(peak_set_size_df, file.path(outdir, "peak_set_sizes.tsv"))

overlap_df <- expand.grid(
  peak_set_a = names(peak_sets),
  peak_set_b = names(peak_sets),
  stringsAsFactors = FALSE
)
overlap_df$n_overlap <- mapply(
  function(a, b) length(intersect(peak_sets[[a]], peak_sets[[b]])),
  overlap_df$peak_set_a,
  overlap_df$peak_set_b
)
write_tsv_base(overlap_df, file.path(outdir, "peak_set_overlap_counts.tsv"))

message("[setup] loading JASPAR motifs...")
motif_pfms <- load_jaspar_motifs(jaspar_opts)
motif_name_map <- build_motif_name_map(motif_pfms)

message("[setup] matching motifs against the universe peak set...")
motif_ix <- motifmatchr::matchMotifs(motif_pfms, universe_gr, genome = genome_obj)
motif_match_matrix <- motifmatchr::motifMatches(motif_ix)
motif_match_matrix <- as.matrix(motif_match_matrix)
rownames(motif_match_matrix) <- universe_peak_ids

motif_universe_summary <- data.frame(
  motif_id = colnames(motif_match_matrix),
  tf_name = unname(motif_name_map[colnames(motif_match_matrix)]),
  universe_with_motif = colSums(motif_match_matrix),
  universe_fraction = colSums(motif_match_matrix) / nrow(motif_match_matrix),
  stringsAsFactors = FALSE
)
write_tsv_base(motif_universe_summary, file.path(outdir, "motif_universe_presence_summary.tsv"))

comparison_specs <- list(
  list(
    label = "early_no_late_vs_universe_rest",
    selected_name = "early_no_late",
    background_name = "universe_rest",
    selected_ids = peak_sets$early_no_late,
    background_ids = setdiff(universe_peak_ids, peak_sets$early_no_late)
  ),
  list(
    label = "late_no_early_vs_universe_rest",
    selected_name = "late_no_early",
    background_name = "universe_rest",
    selected_ids = peak_sets$late_no_early,
    background_ids = setdiff(universe_peak_ids, peak_sets$late_no_early)
  ),
  list(
    label = "all_stages_vs_universe_rest",
    selected_name = "all_stages",
    background_name = "universe_rest",
    selected_ids = peak_sets$all_stages,
    background_ids = setdiff(universe_peak_ids, peak_sets$all_stages)
  ),
  list(
    label = "early_no_late_vs_late_no_early",
    selected_name = "early_no_late",
    background_name = "late_no_early",
    selected_ids = peak_sets$early_no_late,
    background_ids = peak_sets$late_no_early
  ),
  list(
    label = "early_no_late_vs_all_stages",
    selected_name = "early_no_late",
    background_name = "all_stages",
    selected_ids = peak_sets$early_no_late,
    background_ids = peak_sets$all_stages
  ),
  list(
    label = "late_no_early_vs_all_stages",
    selected_name = "late_no_early",
    background_name = "all_stages",
    selected_ids = peak_sets$late_no_early,
    background_ids = peak_sets$all_stages
  )
)

comparison_metadata <- data.frame(
  comparison = vapply(comparison_specs, `[[`, character(1), "label"),
  selected_name = vapply(comparison_specs, `[[`, character(1), "selected_name"),
  background_name = vapply(comparison_specs, `[[`, character(1), "background_name"),
  selected_n_peaks = vapply(comparison_specs, function(x) length(x$selected_ids), integer(1)),
  background_n_peaks = vapply(comparison_specs, function(x) length(x$background_ids), integer(1)),
  stringsAsFactors = FALSE
)
write_tsv_base(comparison_metadata, file.path(outdir, "comparison_metadata.tsv"))

message("[run] testing motif enrichment across ", length(comparison_specs), " comparisons...")
comparison_results <- lapply(comparison_specs, function(spec) {
  message("[run] ", spec$label)
  res <- fisher_enrichment_for_comparison(
    comparison_label = spec$label,
    selected_ids = spec$selected_ids,
    background_ids = spec$background_ids,
    motif_match_matrix = motif_match_matrix,
    motif_name_map = motif_name_map
  )
  res <- cbind(
    data.frame(
      selected_name = spec$selected_name,
      background_name = spec$background_name,
      stringsAsFactors = FALSE
    ),
    res
  )

  out_table <- file.path(outdir, paste0("motif_enrichment_", spec$label, ".tsv"))
  write_tsv_base(res, out_table)

  plot_top_motifs(
    enrichment_df = res,
    title_text = paste0("Motif enrichment: ", spec$label),
    out_prefix = file.path(outdir, paste0("top20_motif_enrichment_", spec$label))
  )

  if (identical(spec$background_name, "universe_rest")) {
    plot_ranked_category_enrichment(
      enrichment_df = res,
      peak_set_name = spec$selected_name,
      out_prefix = file.path(outdir, paste0("plot_variability_", spec$selected_name))
    )
  }

  res
})

combined_results <- do.call(rbind, comparison_results)
write_tsv_base(combined_results, file.path(outdir, "motif_enrichment_all_comparisons.tsv"))

summary_split <- split(combined_results, combined_results$comparison)
summary_list <- lapply(summary_split, function(df) {
  data.frame(
    comparison = df$comparison[1],
    selected_name = df$selected_name[1],
    background_name = df$background_name[1],
    motifs_tested = nrow(df),
    motifs_fdr_lt_0_05 = sum(df$fdr < 0.05, na.rm = TRUE),
    motifs_fdr_lt_0_10 = sum(df$fdr < 0.10, na.rm = TRUE),
    top_motif_id = df$motif_id[1],
    top_tf_name = df$tf_name[1],
    top_odds_ratio = df$odds_ratio[1],
    top_fdr = df$fdr[1],
    stringsAsFactors = FALSE
  )
})
summary_df <- do.call(rbind, summary_list)
write_tsv_base(summary_df, file.path(outdir, "motif_enrichment_comparison_summary.tsv"))

run_metadata <- data.frame(
  key = c(
    "input_dir",
    "peak_universe_source",
    "peak_universe_bed_fallback",
    "output_dir",
    "n_universe_peaks",
    "n_peak_sets",
    "n_comparisons",
    "n_motifs_tested"
  ),
  value = c(
    input_dir,
    universe_source,
    peak_universe_bed,
    outdir,
    as.character(nrow(universe_df)),
    as.character(length(peak_sets)),
    as.character(length(comparison_specs)),
    as.character(ncol(motif_match_matrix))
  ),
  stringsAsFactors = FALSE
)
write_tsv_base(run_metadata, file.path(outdir, "run_metadata.tsv"))

message("[done] motif enrichment outputs written to: ", outdir)
