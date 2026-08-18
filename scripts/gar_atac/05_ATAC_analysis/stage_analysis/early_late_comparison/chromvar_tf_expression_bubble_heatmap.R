#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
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
PEAK_SET_LABELS <- c("early_no_late", "all_stages", "late_no_early")

RNA_TPM_PATH <- file.path(
  project_root,
  "GAR_RNA_analysis",
  "output",
  "gar_symbol_stage_TPM.csv"
)

CHROMVAR_SUMMARY_DIR_CANDIDATES <- c(
  file.path(project_root, "output", "chromvar_peak_set_enrichment"),
  file.path(project_root, "GAR_ATAC_analysis", "stage_analysis", "output", "chromvar_peak_set_enrichment"),
  file.path(script_dir, "output", "chromvar_peak_set_enrichment")
)

OUTDIR <- file.path(
  project_root,
  "GAR_ATAC_analysis",
  "stage_analysis",
  "chromvar_tf_expression_bubble"
)
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

TOP_N_MOTIFS <- 30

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

locate_chromvar_summary_dir <- function(candidates, peak_set_labels) {
  for (candidate in candidates) {
    needed_files <- file.path(candidate, paste0("mean_deviation_z_by_stage_", peak_set_labels, ".tsv"))
    if (all(file.exists(needed_files))) {
      return(candidate)
    }
  }

  stop(
    "Could not find all required `mean_deviation_z_by_stage_*.tsv` files.\n",
    "Checked:\n",
    paste(candidates, collapse = "\n")
  )
}

read_rna_tpm <- function(path) {
  stopifnot(file.exists(path))

  readr::read_csv(path, show_col_types = FALSE) %>%
    mutate(gene_symbol = as.character(gene_symbol)) %>%
    pivot_longer(
      cols = -gene_symbol,
      names_to = "stage_raw",
      values_to = "tpm"
    ) %>%
    mutate(
      stage = gsub("^st_", "", stage_raw),
      stage = gsub("_", "-", stage),
      gene_symbol_upper = toupper(gene_symbol)
    ) %>%
    group_by(gene_symbol_upper, stage) %>%
    summarise(
      tpm = mean(tpm, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(gene_symbol_upper) %>%
    mutate(
      expr_z = if (dplyr::n() < 2 || sd(tpm, na.rm = TRUE) == 0) {
        0
      } else {
        as.numeric(scale(tpm))
      }
    )
}

split_motif_genes <- function(motif_name) {
  motif_clean <- gsub("\\s*\\(.*\\)$", "", motif_name)
  motif_parts <- unlist(strsplit(motif_clean, "::", fixed = TRUE))
  motif_parts <- trimws(motif_parts)
  motif_parts <- motif_parts[nzchar(motif_parts)]
  unique(toupper(motif_parts))
}

build_motif_gene_map <- function(motif_df) {
  purrr::map2_dfr(motif_df$motif_id, motif_df$name, function(motif_id, motif_name) {
    tf_genes <- split_motif_genes(motif_name)
    if (length(tf_genes) == 0) {
      return(tibble(motif_id = motif_id, gene_symbol_upper = NA_character_))
    }
    tibble(motif_id = motif_id, gene_symbol_upper = tf_genes)
  })
}

read_stage_summary_tsv <- function(path, label) {
  stopifnot(file.exists(path))

  summary_df <- readr::read_tsv(path, show_col_types = FALSE)
  required_cols <- c("motif_id", "name", "max_stage_mean_deviation_z", "mean_stage_mean_deviation_z")
  missing_cols <- setdiff(required_cols, colnames(summary_df))
  if (length(missing_cols) > 0) {
    stop(
      "Stage summary file is missing required columns: ",
      paste(missing_cols, collapse = ", "),
      "\nFile: ", path
    )
  }

  stage_cols <- setdiff(
    colnames(summary_df),
    c("motif_id", "name", "max_stage_mean_deviation_z", "mean_stage_mean_deviation_z")
  )
  stage_cols <- order_stage_levels(stage_cols)

  summary_df %>%
    arrange(desc(max_stage_mean_deviation_z), desc(mean_stage_mean_deviation_z)) %>%
    slice_head(n = TOP_N_MOTIFS) %>%
    select(motif_id, name, max_stage_mean_deviation_z, mean_stage_mean_deviation_z, all_of(stage_cols)) %>%
    pivot_longer(
      cols = all_of(stage_cols),
      names_to = "stage",
      values_to = "stage_mean_deviation_z"
    ) %>%
    mutate(peak_set = label)
}

ranked_plot_levels <- function(df) {
  df %>%
    distinct(peak_set, motif_label_plot, rank_metric, mean_rank_metric) %>%
    arrange(peak_set, desc(rank_metric), desc(mean_rank_metric), motif_label_plot) %>%
    pull(motif_label_plot)
}

# ============================ RUN ============================
message("[setup] locating chromVAR stage-summary TSV files...")
chromvar_summary_dir <- locate_chromvar_summary_dir(
  CHROMVAR_SUMMARY_DIR_CANDIDATES,
  PEAK_SET_LABELS
)
message("[setup] using chromVAR summaries from: ", chromvar_summary_dir)

message("[setup] reading RNA TPM matrix...")

rna_long <- read_rna_tpm(RNA_TPM_PATH)

plot_data <- lapply(PEAK_SET_LABELS, function(label) {
  message("[", label, "] reading saved stage-summary TSV...")
  stage_summary_path <- file.path(
    chromvar_summary_dir,
    paste0("mean_deviation_z_by_stage_", label, ".tsv")
  )

  stage_plot_df <- read_stage_summary_tsv(stage_summary_path, label)

  motif_gene_map <- build_motif_gene_map(
    stage_plot_df %>%
      distinct(motif_id, name)
  )

  expr_long <- motif_gene_map %>%
    filter(!is.na(gene_symbol_upper)) %>%
    inner_join(rna_long, by = "gene_symbol_upper") %>%
    group_by(motif_id, stage) %>%
    summarise(
      expr_tpm = mean(tpm, na.rm = TRUE),
      expr_z = mean(expr_z, na.rm = TRUE),
      n_genes_matched = n_distinct(gene_symbol_upper),
      .groups = "drop"
    )

  out_df <- stage_plot_df %>%
    left_join(expr_long, by = c("motif_id", "stage")) %>%
    mutate(
      expr_tpm = replace_na(expr_tpm, 0),
      expr_z = replace_na(expr_z, 0),
      peak_set_label = dplyr::recode(
        peak_set,
        early_no_late = "All Early, No Late",
        all_stages = "All Stages",
        late_no_early = "All Late, No Early",
        .default = peak_set
      )
    )

  write_tsv(
    out_df,
    file.path(OUTDIR, paste0("motif_stage_expression_", label, ".tsv"))
  )

  out_df
})

plot_df <- bind_rows(plot_data) %>%
  mutate(
    motif_label = if_else(is.na(name) | !nzchar(name), motif_id, name),
    motif_label_plot = paste(motif_label, peak_set, sep = "___"),
    rank_metric = max_stage_mean_deviation_z,
    mean_rank_metric = mean_stage_mean_deviation_z,
    stage = factor(stage, levels = order_stage_levels(stage)),
    peak_set_label = factor(
      peak_set_label,
      levels = c("All Early, No Late", "All Stages", "All Late, No Early")
    )
  )

plot_levels <- ranked_plot_levels(plot_df)
plot_df$motif_label_plot <- factor(plot_df$motif_label_plot, levels = rev(plot_levels))

bubble_plot <- ggplot(
  plot_df,
  aes(
    x = stage,
    y = motif_label_plot,
    fill = stage_mean_deviation_z,
    size = expr_z
  )
) +
  geom_point(shape = 21, color = "grey20", stroke = 0.2) +
  facet_grid(peak_set_label ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  scale_fill_gradient2(
    low = "#2b6cb0",
    mid = "white",
    high = "#d73027",
    midpoint = 0,
    name = "Stage-mean\nchromVAR\n deviation z"
  ) +
  scale_size_continuous(
    range = c(1.5, 10),
    name = "RNA expression\nz-score"
  ) +
  labs(
    title = "Stage-mean chromVAR deviation with TF expression overlay",
    subtitle = "Color = saved stage-mean chromVAR deviation z-score; point size = stage-specific RNA expression z-score",
    x = "Stage",
    y = "Motif / TF"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_line(color = "grey92"),
    panel.grid.minor = element_blank(),
    strip.text.y = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 7)
  )

ggsave(
  file.path(OUTDIR, "chromvar_tf_expression_bubble_heatmap.all_peak_sets.pdf"),
  bubble_plot,
  width = 12,
  height = 16
)

ggsave(
  file.path(OUTDIR, "chromvar_tf_expression_bubble_heatmap.all_peak_sets.png"),
  bubble_plot,
  width = 12,
  height = 16,
  dpi = 300
)

message("[done] outputs written to: ", OUTDIR)
