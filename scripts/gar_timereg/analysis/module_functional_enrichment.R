#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)

# Example:
# Rscript run_module_clusterprofiler_by_ontology.R 27-28
stage_of_interest <- ifelse(length(args) >= 1, args[1], "28-29")

# ============================================================
# Input files
# ============================================================

eggnog_file <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output/mfuzz_vst_eggnog_combined.csv"
module_target_dir <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/output"
background_file <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_clusterProfiler/background_genes.txt"
term2gene_file <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_clusterProfiler/term2gene_GO.tsv"
term2name_file <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_clusterProfiler/term2name_GO.tsv"

stage_outdir <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/output/module_clusterprofiler",
  paste0("stage_", stage_of_interest)
)

dir.create(stage_outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Parameters
# ============================================================

ontologies_to_run <- c("BP", "CC", "MF")

# Keep all module genes with specificity score > this threshold
specificity_min <- 20

min_module_size <- 10
min_gs_size <- 10
max_gs_size <- 5000

top_n <- 20
plot_show_n <- 10
cnet_show_n <- 5

# Return all enrichment rows, then filter significance later.
# This avoids losing exploratory terms before writing tables.
enricher_pvalue_cutoff <- 1
enricher_qvalue_cutoff <- 1

fdr_cutoff <- 0.05

# Circular plot settings
top_go_per_module_for_circle <- 4
score_col_for_plot <- "p.adjust"

# ============================================================
# Utility functions
# ============================================================

clean_gene_ids <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x[x == "NA"] <- NA_character_
  x[x == "na"] <- NA_character_
  x[x == "NaN"] <- NA_character_
  x
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  x
}

extract_module_number <- function(path) {
  basename_path <- basename(path)
  sub("^.*_module([0-9]+)_Target\\.txt$", "\\1", basename_path)
}

check_required_files <- function(files) {
  missing_files <- files[!file.exists(files)]
  
  if (length(missing_files) > 0) {
    stop(
      "Missing input file(s): ",
      paste(missing_files, collapse = ", "),
      call. = FALSE
    )
  }
}

# ============================================================
# Check files
# ============================================================

check_required_files(c(
  eggnog_file,
  background_file,
  term2gene_file,
  term2name_file
))

# ============================================================
# Read EggNOG name matcher
# gar module Symbol / vst_gene -> final_mapped_gene
# ============================================================

message("Reading EggNOG name matcher: ", eggnog_file)

eggnog <- readr::read_csv(
  eggnog_file,
  show_col_types = FALSE
)

required_eggnog_cols <- c("vst_gene", "final_mapped_gene")
missing_eggnog_cols <- setdiff(required_eggnog_cols, colnames(eggnog))

if (length(missing_eggnog_cols) > 0) {
  stop(
    "EggNOG file is missing required column(s): ",
    paste(missing_eggnog_cols, collapse = ", "),
    call. = FALSE
  )
}

name_matcher <- eggnog %>%
  transmute(
    vst_gene = clean_gene_ids(vst_gene),
    final_mapped_gene = clean_gene_ids(final_mapped_gene)
  ) %>%
  filter(
    !is.na(vst_gene),
    !is.na(final_mapped_gene)
  ) %>%
  distinct()

if (nrow(name_matcher) == 0) {
  stop(
    "No valid vst_gene to final_mapped_gene pairs were recovered from the EggNOG file.",
    call. = FALSE
  )
}

duplicated_vst <- name_matcher %>%
  count(vst_gene, name = "n_final_mapped_gene") %>%
  filter(n_final_mapped_gene > 1)

if (nrow(duplicated_vst) > 0) {
  warning(
    "Some vst_gene values map to multiple final_mapped_gene values. ",
    "All mappings will be retained. Check name_matcher_duplicated_vst_gene.csv."
  )
  
  write.csv(
    duplicated_vst,
    file.path(stage_outdir, "name_matcher_duplicated_vst_gene.csv"),
    row.names = FALSE
  )
}

write.csv(
  name_matcher,
  file.path(stage_outdir, "name_matcher_used_vst_gene_to_final_mapped_gene.csv"),
  row.names = FALSE
)

# ============================================================
# Find module files
# ============================================================

module_pattern <- paste0(
  "^gar_whole_embryo_",
  gsub("([.\\+*?\\^$(){}|\\[\\]\\\\])", "\\\\\\1", stage_of_interest),
  "_module[0-9]+_Target\\.txt$"
)

module_files <- list.files(
  module_target_dir,
  pattern = module_pattern,
  full.names = TRUE
)

module_files <- module_files[order(as.integer(extract_module_number(module_files)))]

if (length(module_files) == 0) {
  stop(
    "No module target files found for stage ",
    stage_of_interest,
    " in ",
    module_target_dir,
    call. = FALSE
  )
}

# ============================================================
# Read module target files and map gar genes to final_mapped_gene
# ============================================================

read_module_target_file <- function(path, stage_label, specificity_min, name_matcher) {
  df <- read.delim(
    path,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  score_col <- NULL
  
  if ("Specifcity_score" %in% colnames(df)) {
    score_col <- "Specifcity_score"
  }
  
  if ("specificity_score" %in% colnames(df)) {
    score_col <- "specificity_score"
  }
  
  if (!"Symbol" %in% colnames(df) || is.null(score_col)) {
    stop(
      "Module file is missing required columns 'Symbol' and specificity score: ",
      path,
      call. = FALSE
    )
  }
  
  df$Symbol <- clean_gene_ids(df$Symbol)
  df[[score_col]] <- suppressWarnings(as.numeric(df[[score_col]]))
  
  df <- df[!is.na(df$Symbol), , drop = FALSE]
  df <- df[!is.na(df[[score_col]]), , drop = FALSE]
  
  # Keep all genes with specificity score larger than threshold
  df <- df[df[[score_col]] > specificity_min, , drop = FALSE]
  df <- df[order(df[[score_col]], decreasing = TRUE), , drop = FALSE]
  
  df$input_stage <- rep(stage_label, nrow(df))
  df$module <- rep(extract_module_number(path), nrow(df))
  df$source_file <- rep(path, nrow(df))
  df$selected_rank <- seq_len(nrow(df))
  
  # Module Symbol is in gar/vst_gene namespace.
  # GO enrichment uses final_mapped_gene namespace.
  df <- df %>%
    mutate(
      vst_gene = Symbol
    ) %>%
    left_join(
      name_matcher,
      by = "vst_gene"
    ) %>%
    mutate(
      gene_for_enrichment = final_mapped_gene
    )
  
  df
}

module_top_tables <- lapply(
  module_files,
  read_module_target_file,
  stage_label = stage_of_interest,
  specificity_min = specificity_min,
  name_matcher = name_matcher
)

module_top_df <- do.call(rbind, module_top_tables)

if (is.null(module_top_df) || nrow(module_top_df) == 0) {
  stop("No genes were recovered from the module target files.", call. = FALSE)
}

write.csv(
  module_top_df,
  file.path(
    stage_outdir,
    paste0("specificity_gt_", specificity_min, "_genes_all_modules_with_name_mapping.csv")
  ),
  row.names = FALSE
)

unmapped_df <- module_top_df %>%
  filter(is.na(gene_for_enrichment)) %>%
  select(
    input_stage,
    module,
    source_file,
    selected_rank,
    Symbol,
    vst_gene
  ) %>%
  distinct()

write.csv(
  unmapped_df,
  file.path(
    stage_outdir,
    paste0("specificity_gt_", specificity_min, "_unmapped_vst_genes.csv")
  ),
  row.names = FALSE
)

# ============================================================
# Read and map background genes
# background file is gar/vst_gene namespace
# TERM2GENE is final_mapped_gene namespace
# ============================================================

message("Reading background genes: ", background_file)

background_genes_raw <- read.delim(
  background_file,
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(background_genes_raw) <- "vst_gene"

background_genes_raw <- background_genes_raw %>%
  mutate(
    vst_gene = clean_gene_ids(vst_gene)
  ) %>%
  filter(!is.na(vst_gene)) %>%
  distinct(vst_gene)

background_genes_mapped <- background_genes_raw %>%
  left_join(
    name_matcher,
    by = "vst_gene"
  ) %>%
  mutate(
    background_gene_for_enrichment = final_mapped_gene
  )

write.csv(
  background_genes_mapped,
  file.path(stage_outdir, "background_genes_mapped_vst_gene_to_final_mapped_gene.csv"),
  row.names = FALSE
)

background_unmapped <- background_genes_mapped %>%
  filter(is.na(background_gene_for_enrichment)) %>%
  distinct(vst_gene)

write.csv(
  background_unmapped,
  file.path(stage_outdir, "background_genes_unmapped_vst_gene.csv"),
  row.names = FALSE
)

background_genes <- unique(
  background_genes_mapped$background_gene_for_enrichment[
    !is.na(background_genes_mapped$background_gene_for_enrichment)
  ]
)

# ============================================================
# Read GO TERM2GENE and TERM2NAME
# ============================================================

message("Reading TERM2GENE: ", term2gene_file)

term2gene_all <- read.delim(
  term2gene_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

required_term2gene_cols <- c("term", "gene")
missing_term2gene_cols <- setdiff(required_term2gene_cols, colnames(term2gene_all))

if (length(missing_term2gene_cols) > 0) {
  stop(
    "TERM2GENE file is missing required column(s): ",
    paste(missing_term2gene_cols, collapse = ", "),
    call. = FALSE
  )
}

term2gene_all <- term2gene_all %>%
  transmute(
    term = trimws(as.character(term)),
    gene = clean_gene_ids(gene)
  ) %>%
  filter(
    !is.na(term),
    !is.na(gene)
  ) %>%
  distinct()

message("Reading TERM2NAME: ", term2name_file)

term2name_all <- read.delim(
  term2name_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

required_term2name_cols <- c("term", "name", "ontology")
missing_term2name_cols <- setdiff(required_term2name_cols, colnames(term2name_all))

if (length(missing_term2name_cols) > 0) {
  stop(
    "TERM2NAME file is missing required column(s): ",
    paste(missing_term2name_cols, collapse = ", "),
    call. = FALSE
  )
}

term2name_all <- term2name_all %>%
  transmute(
    term = trimws(as.character(term)),
    name = trimws(as.character(name)),
    ontology = trimws(as.character(ontology))
  ) %>%
  filter(
    !is.na(term),
    !is.na(name),
    !is.na(ontology)
  ) %>%
  distinct()

cat("GO ontology terms available in TERM2NAME:\n")
print(table(term2name_all$ontology, useNA = "ifany"))

# ============================================================
# Plot functions
# ============================================================

write_module_plots <- function(enrich_res, ontology_label, plot_dir, plot_show_n, cnet_show_n, fdr_cutoff) {
  full_result <- as.data.frame(enrich_res)
  
  if (nrow(full_result) == 0) {
    return(invisible(NULL))
  }
  
  stage_label <- full_result$input_stage[1]
  module_label <- full_result$module[1]
  title_prefix <- paste0(ontology_label, " Module ", module_label, " (", stage_label, ")")
  
  # Significant-only object
  enrich_res_sig <- enrich_res
  enrich_res_sig@result <- enrich_res_sig@result %>%
    filter(!is.na(p.adjust), p.adjust < fdr_cutoff)
  
  if (nrow(enrich_res_sig@result) > 0) {
    n_show_bar <- min(plot_show_n, nrow(enrich_res_sig@result))
    n_show_cnet <- min(cnet_show_n, nrow(enrich_res_sig@result))
    
    p_bar_sig <- tryCatch(
      {
        barplot(
          enrich_res_sig,
          showCategory = n_show_bar
        ) +
          ggtitle(paste0(title_prefix, " enrichment, FDR < ", fdr_cutoff)) +
          theme_bw(base_size = 12)
      },
      error = function(e) {
        message("Significant barplot failed for ", title_prefix, ": ", conditionMessage(e))
        NULL
      }
    )
    
    if (!is.null(p_bar_sig)) {
      ggsave(
        filename = file.path(
          plot_dir,
          paste0("module_", safe_filename(module_label), "_", ontology_label, "_barplot_FDR005.png")
        ),
        plot = p_bar_sig,
        width = 10,
        height = 6,
        dpi = 300
      )
    }
    
    p_cnet_sig <- tryCatch(
      {
        enrichplot::cnetplot(
          enrich_res_sig,
          showCategory = n_show_cnet,
          circular = FALSE,
          color.params = list(edge = TRUE),
          node_label = "all"
        ) +
          ggtitle(paste0(title_prefix, " cnetplot, FDR < ", fdr_cutoff))
      },
      error = function(e) {
        message("Significant cnetplot failed for ", title_prefix, ": ", conditionMessage(e))
        NULL
      }
    )
    
    if (!is.null(p_cnet_sig)) {
      ggsave(
        filename = file.path(
          plot_dir,
          paste0("module_", safe_filename(module_label), "_", ontology_label, "_cnetplot_FDR005.png")
        ),
        plot = p_cnet_sig,
        width = 12,
        height = 10,
        dpi = 300
      )
    }
  } else {
    message(
      "No significant ", ontology_label,
      " terms for module ", module_label,
      " at FDR < ", fdr_cutoff,
      "; significant-only plots skipped."
    )
  }
  
  # Exploratory top-term plot, clearly labeled
  n_show_all <- min(plot_show_n, nrow(enrich_res@result))
  
  p_bar_all <- tryCatch(
    {
      barplot(
        enrich_res,
        showCategory = n_show_all
      ) +
        ggtitle(paste0(title_prefix, " enrichment, exploratory top terms")) +
        theme_bw(base_size = 12)
    },
    error = function(e) {
      message("Exploratory barplot failed for ", title_prefix, ": ", conditionMessage(e))
      NULL
    }
  )
  
  if (!is.null(p_bar_all)) {
    ggsave(
      filename = file.path(
        plot_dir,
        paste0("module_", safe_filename(module_label), "_", ontology_label, "_barplot_exploratory_top_terms.png")
      ),
      plot = p_bar_all,
      width = 10,
      height = 6,
      dpi = 300
    )
  }
  
  invisible(NULL)
}

write_combined_circular_plot <- function(results_df, ontology_label, ontology_outdir, stage_of_interest) {
  combined_plot_dir <- file.path(ontology_outdir, "combined_GO_plots")
  dir.create(combined_plot_dir, recursive = TRUE, showWarnings = FALSE)
  
  if (is.null(results_df) || nrow(results_df) == 0) {
    message("No results available for combined circular plot for ", ontology_label)
    return(invisible(NULL))
  }
  
  if (!score_col_for_plot %in% colnames(results_df)) {
    message("Cannot make circular plot: missing score column ", score_col_for_plot)
    return(invisible(NULL))
  }
  
  if ("Description" %in% colnames(results_df)) {
    results_df$term_name_for_plot <- results_df$Description
  } else if ("term_name" %in% colnames(results_df)) {
    results_df$term_name_for_plot <- results_df$term_name
  } else if ("name" %in% colnames(results_df)) {
    results_df$term_name_for_plot <- results_df$name
  } else {
    results_df$term_name_for_plot <- results_df$ID
  }
  
  circle_go_df <- results_df %>%
    mutate(
      module = as.character(module),
      score_value = .data[[score_col_for_plot]],
      score_value = ifelse(is.na(score_value), 1, score_value),
      score_value = pmax(score_value, .Machine$double.xmin),
      neglog10_score = -log10(score_value),
      neglog10_score_capped = pmin(neglog10_score, 20),
      Count = suppressWarnings(as.numeric(Count)),
      Count = ifelse(is.na(Count), 1, Count),
      term_label_raw = paste0(ID, " | ", term_name_for_plot),
      term_label = stringr::str_wrap(term_label_raw, width = 28)
    ) %>%
    group_by(module) %>%
    arrange(score_value, pvalue, .by_group = TRUE) %>%
    slice_head(n = top_go_per_module_for_circle) %>%
    ungroup()
  
  if (nrow(circle_go_df) == 0) {
    message("No terms available for combined circular plot for ", ontology_label)
    return(invisible(NULL))
  }
  
  term_order_df <- circle_go_df %>%
    group_by(ID, term_label, ontology) %>%
    summarise(
      best_score_value = min(score_value, na.rm = TRUE),
      max_neglog10_score = max(neglog10_score_capped, na.rm = TRUE),
      max_count = max(Count, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(best_score_value)
  
  circle_go_df <- circle_go_df %>%
    mutate(
      term_label = factor(term_label, levels = term_order_df$term_label),
      module = factor(module, levels = sort(unique(as.character(module)))),
      module_ring = as.numeric(module)
    )
  
  module_levels <- levels(circle_go_df$module)
  
  module_colors <- setNames(
    grDevices::hcl.colors(length(module_levels), palette = "Dark 3"),
    module_levels
  )
  
  ontology_colors <- c(
    "BP" = "#D55E00",
    "CC" = "#0072B2",
    "MF" = "#009E73"
  )
  
  ring_background_df <- tidyr::expand_grid(
    term_label = factor(term_order_df$term_label, levels = term_order_df$term_label),
    module = factor(module_levels, levels = module_levels)
  ) %>%
    mutate(
      module_ring = as.numeric(module)
    )
  
  ontology_ring_df <- term_order_df %>%
    mutate(
      term_label = factor(term_label, levels = term_order_df$term_label),
      ontology_ring = length(module_levels) + 0.75
    )
  
  p_circle <- ggplot() +
    geom_tile(
      data = ring_background_df,
      aes(
        x = term_label,
        y = module_ring
      ),
      width = 0.95,
      height = 0.75,
      fill = "grey95",
      color = "white",
      linewidth = 0.15
    ) +
    geom_tile(
      data = circle_go_df,
      aes(
        x = term_label,
        y = module_ring,
        fill = module,
        alpha = neglog10_score_capped
      ),
      width = 0.95,
      height = 0.75,
      color = "white",
      linewidth = 0.2
    ) +
    geom_point(
      data = circle_go_df,
      aes(
        x = term_label,
        y = module_ring,
        size = Count
      ),
      shape = 21,
      fill = "white",
      color = "black",
      stroke = 0.25
    ) +
    geom_tile(
      data = ontology_ring_df,
      aes(
        x = term_label,
        y = ontology_ring,
        color = ontology
      ),
      width = 0.95,
      height = 0.22,
      fill = "white",
      linewidth = 1.2
    ) +
    coord_polar(start = 0) +
    scale_fill_manual(
      values = module_colors,
      name = "Module"
    ) +
    scale_color_manual(
      values = ontology_colors,
      name = "Ontology"
    ) +
    scale_alpha_continuous(
      range = c(0.35, 1),
      name = paste0("-log10(", score_col_for_plot, ")")
    ) +
    scale_size_continuous(
      range = c(1.5, 5),
      name = "Gene count"
    ) +
    scale_y_continuous(
      limits = c(0.25, length(module_levels) + 1.1),
      breaks = seq_along(module_levels),
      labels = paste0("M", module_levels)
    ) +
    labs(
      title = paste0(ontology_label, " enrichment across modules, stage ", stage_of_interest),
      subtitle = paste0(
        "Top ",
        top_go_per_module_for_circle,
        " ",
        ontology_label,
        " terms per module; fill = module, opacity = -log10(",
        score_col_for_plot,
        "), point size = gene count"
      ),
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_text(size = 10, face = "bold"),
      axis.text.x = element_text(size = 6),
      axis.title = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "right"
    )
  
  ggsave(
    filename = file.path(
      combined_plot_dir,
      paste0("combined_", ontology_label, "_circular_top", top_go_per_module_for_circle, "_per_module.png")
    ),
    plot = p_circle,
    width = 12,
    height = 12,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(
      combined_plot_dir,
      paste0("combined_", ontology_label, "_circular_top", top_go_per_module_for_circle, "_per_module.pdf")
    ),
    plot = p_circle,
    width = 12,
    height = 12
  )
  
  write.csv(
    circle_go_df,
    file.path(
      combined_plot_dir,
      paste0("combined_", ontology_label, "_circular_top", top_go_per_module_for_circle, "_per_module_source_table.csv")
    ),
    row.names = FALSE
  )
  
  message("Combined circular ", ontology_label, " plot written to: ", combined_plot_dir)
  
  invisible(NULL)
}

# ============================================================
# Main ontology-specific analysis function
# ============================================================

run_one_ontology <- function(ontology_label) {
  message("============================================================")
  message("Running ontology: ", ontology_label)
  message("============================================================")
  
  ontology_outdir <- file.path(stage_outdir, ontology_label)
  dir.create(ontology_outdir, recursive = TRUE, showWarnings = FALSE)
  
  term2name_ont <- term2name_all %>%
    filter(ontology == ontology_label) %>%
    distinct(term, name, ontology)
  
  terms_to_keep <- unique(term2name_ont$term)
  
  term2gene_ont <- term2gene_all %>%
    filter(term %in% terms_to_keep) %>%
    distinct(term, gene)
  
  annotated_universe <- intersect(
    background_genes,
    unique(term2gene_ont$gene)
  )
  
  write.csv(
    term2name_ont,
    file.path(ontology_outdir, paste0("term2name_", ontology_label, "_used.csv")),
    row.names = FALSE
  )
  
  write.csv(
    term2gene_ont,
    file.path(ontology_outdir, paste0("term2gene_", ontology_label, "_used.csv")),
    row.names = FALSE
  )
  
  cat("Ontology:", ontology_label, "\n")
  cat("GO terms in ontology:", length(terms_to_keep), "\n")
  cat("TERM2GENE rows in ontology:", nrow(term2gene_ont), "\n")
  cat("Mapped background gene count:", length(background_genes), "\n")
  cat("Annotated universe size for", ontology_label, ":", length(annotated_universe), "\n")
  
  if (length(annotated_universe) == 0) {
    warning(
      "Annotated universe size is 0 for ontology ",
      ontology_label,
      ". Skipping this ontology."
    )
    return(NULL)
  }
  
  module_keys <- unique(module_top_df[, c("input_stage", "module", "source_file")])
  
  module_results <- list()
  module_summary <- list()
  
  for (i in seq_len(nrow(module_keys))) {
    one_stage <- module_keys$input_stage[i]
    one_module <- module_keys$module[i]
    one_source_file <- module_keys$source_file[i]
    
    module_raw_df <- module_top_df[
      module_top_df$input_stage == one_stage &
        module_top_df$module == one_module,
      ,
      drop = FALSE
    ]
    
    selected_vst_genes <- unique(module_raw_df$vst_gene)
    selected_gene_n <- length(selected_vst_genes)
    
    mapped_gene_vec <- unique(
      module_raw_df$gene_for_enrichment[!is.na(module_raw_df$gene_for_enrichment)]
    )
    
    mapped_gene_n <- length(mapped_gene_vec)
    
    module_gene_vec <- intersect(
      mapped_gene_vec,
      annotated_universe
    )
    
    module_gene_n <- length(module_gene_vec)
    
    module_unmapped_n <- length(
      unique(module_raw_df$vst_gene[is.na(module_raw_df$gene_for_enrichment)])
    )
    
    module_not_in_universe_n <- length(
      setdiff(mapped_gene_vec, annotated_universe)
    )
    
    cat(
      "Running clusterProfiler for ontology", ontology_label,
      "stage", one_stage,
      "module", one_module,
      "with", module_gene_n, "annotated final_mapped_gene values;",
      mapped_gene_n, "mapped from",
      selected_gene_n, "vst_gene values with specificity >", specificity_min, ";",
      module_unmapped_n, "unmapped vst_gene values;",
      module_not_in_universe_n, "mapped genes not in", ontology_label, "annotated universe\n"
    )
    
    write.csv(
      module_raw_df,
      file.path(
        ontology_outdir,
        paste0("module_", safe_filename(one_module), "_specificity_gt_", specificity_min, "_genes_with_name_mapping.csv")
      ),
      row.names = FALSE
    )
    
    module_not_in_universe_df <- module_raw_df %>%
      filter(
        !is.na(gene_for_enrichment),
        !gene_for_enrichment %in% annotated_universe
      ) %>%
      select(
        input_stage,
        module,
        source_file,
        selected_rank,
        Symbol,
        vst_gene,
        final_mapped_gene,
        gene_for_enrichment
      ) %>%
      distinct()
    
    write.csv(
      module_not_in_universe_df,
      file.path(
        ontology_outdir,
        paste0("module_", safe_filename(one_module), "_mapped_genes_not_in_", ontology_label, "_annotated_universe.csv")
      ),
      row.names = FALSE
    )
    
    if (module_gene_n < min_module_size) {
      module_summary[[length(module_summary) + 1]] <- data.frame(
        ontology = ontology_label,
        input_stage = one_stage,
        module = one_module,
        source_file = one_source_file,
        selected_gene_n = selected_gene_n,
        mapped_gene_n = mapped_gene_n,
        unmapped_vst_gene_n = module_unmapped_n,
        mapped_not_in_annotated_universe_n = module_not_in_universe_n,
        module_gene_n = module_gene_n,
        n_terms = 0,
        n_sig_terms_FDR005 = 0,
        best_pvalue = NA_real_,
        best_p_adjust = NA_real_,
        status = "skipped_small_module",
        stringsAsFactors = FALSE
      )
      next
    }
    
    enrich_res <- clusterProfiler::enricher(
      gene = module_gene_vec,
      universe = annotated_universe,
      TERM2GENE = term2gene_ont[, c("term", "gene")],
      TERM2NAME = term2name_ont[, c("term", "name")],
      pAdjustMethod = "BH",
      pvalueCutoff = enricher_pvalue_cutoff,
      qvalueCutoff = enricher_qvalue_cutoff,
      minGSSize = min_gs_size,
      maxGSSize = max_gs_size
    )
    
    enrich_df <- as.data.frame(enrich_res)
    
    if (nrow(enrich_df) == 0) {
      cat(
        "No", ontology_label, "enrichment rows for stage", one_stage,
        "module", one_module,
        "- no plots will be generated.\n"
      )
      
      module_summary[[length(module_summary) + 1]] <- data.frame(
        ontology = ontology_label,
        input_stage = one_stage,
        module = one_module,
        source_file = one_source_file,
        selected_gene_n = selected_gene_n,
        mapped_gene_n = mapped_gene_n,
        unmapped_vst_gene_n = module_unmapped_n,
        mapped_not_in_annotated_universe_n = module_not_in_universe_n,
        module_gene_n = module_gene_n,
        n_terms = 0,
        n_sig_terms_FDR005 = 0,
        best_pvalue = NA_real_,
        best_p_adjust = NA_real_,
        status = "no_enrichment_rows",
        stringsAsFactors = FALSE
      )
      next
    }
    
    term_name_lookup <- term2name_ont %>%
      select(
        term,
        term_name = name
      ) %>%
      distinct()
    
    enrich_df <- enrich_df %>%
      left_join(
        term_name_lookup,
        by = c("ID" = "term")
      ) %>%
      mutate(
        ontology = ontology_label,
        input_stage = one_stage,
        module = one_module,
        source_file = one_source_file,
        selected_gene_n = selected_gene_n,
        mapped_gene_n = mapped_gene_n,
        unmapped_vst_gene_n = module_unmapped_n,
        mapped_not_in_annotated_universe_n = module_not_in_universe_n,
        module_gene_n = module_gene_n
      )
    
    module_results[[length(module_results) + 1]] <- enrich_df
    
    n_sig_terms <- sum(!is.na(enrich_df$p.adjust) & enrich_df$p.adjust < fdr_cutoff)
    
    module_summary[[length(module_summary) + 1]] <- data.frame(
      ontology = ontology_label,
      input_stage = one_stage,
      module = one_module,
      source_file = one_source_file,
      selected_gene_n = selected_gene_n,
      mapped_gene_n = mapped_gene_n,
      unmapped_vst_gene_n = module_unmapped_n,
      mapped_not_in_annotated_universe_n = module_not_in_universe_n,
      module_gene_n = module_gene_n,
      n_terms = nrow(enrich_df),
      n_sig_terms_FDR005 = n_sig_terms,
      best_pvalue = min(enrich_df$pvalue, na.rm = TRUE),
      best_p_adjust = min(enrich_df$p.adjust, na.rm = TRUE),
      status = "ok",
      stringsAsFactors = FALSE
    )
    
    module_plot_dir <- file.path(
      ontology_outdir,
      paste0("module_", safe_filename(one_stage), "_", safe_filename(one_module))
    )
    
    dir.create(module_plot_dir, recursive = TRUE, showWarnings = FALSE)
    
    enrich_res@result <- enrich_res@result %>%
      mutate(
        ontology = ontology_label,
        input_stage = one_stage,
        module = one_module
      )
    
    write_module_plots(
      enrich_res = enrich_res,
      ontology_label = ontology_label,
      plot_dir = module_plot_dir,
      plot_show_n = plot_show_n,
      cnet_show_n = cnet_show_n,
      fdr_cutoff = fdr_cutoff
    )
  }
  
  summary_df <- do.call(rbind, module_summary)
  
  write.csv(
    summary_df,
    file.path(ontology_outdir, paste0("clusterprofiler_", ontology_label, "_module_summary.csv")),
    row.names = FALSE
  )
  
  if (length(module_results) == 0) {
    cat("No clusterProfiler enrichment rows were returned for ontology ", ontology_label, ".\n", sep = "")
    cat("Summary and mapping QC files were still written to:", ontology_outdir, "\n")
    return(NULL)
  }
  
  results_df <- do.call(rbind, module_results)
  
  results_df <- results_df %>%
    mutate(
      ontology = ontology_label,
      module_numeric = suppressWarnings(as.integer(module))
    ) %>%
    arrange(
      ontology,
      input_stage,
      module_numeric,
      p.adjust,
      pvalue
    ) %>%
    select(-module_numeric)
  
  top_results_df <- do.call(
    rbind,
    lapply(
      split(results_df, paste(results_df$input_stage, results_df$module, sep = "__")),
      function(x) {
        x[seq_len(min(nrow(x), top_n)), , drop = FALSE]
      }
    )
  )
  
  sig_results_df <- results_df[
    !is.na(results_df$p.adjust) &
      results_df$p.adjust < fdr_cutoff,
    ,
    drop = FALSE
  ]
  
  write.csv(
    results_df,
    file.path(ontology_outdir, paste0("clusterprofiler_", ontology_label, "_by_module.csv")),
    row.names = FALSE
  )
  
  write.csv(
    top_results_df,
    file.path(ontology_outdir, paste0("clusterprofiler_", ontology_label, "_top", top_n, "_by_module.csv")),
    row.names = FALSE
  )
  
  write.csv(
    sig_results_df,
    file.path(ontology_outdir, paste0("clusterprofiler_", ontology_label, "_significant_FDR005_by_module.csv")),
    row.names = FALSE
  )
  
  write_combined_circular_plot(
    results_df = results_df,
    ontology_label = ontology_label,
    ontology_outdir = ontology_outdir,
    stage_of_interest = stage_of_interest
  )
  
  cat("Done ontology:", ontology_label, "\n")
  cat("Results written to:", ontology_outdir, "\n")
  
  results_df
}

# ============================================================
# Run BP, CC, and MF separately
# ============================================================

cat("Stage:", stage_of_interest, "\n")
cat("Module files found:", length(module_files), "\n")
cat("Selected rows across all modules:", nrow(module_top_df), "\n")
cat("Unique selected vst_gene values:", length(unique(module_top_df$vst_gene)), "\n")
cat("Mapped selected final_mapped_gene values:", length(unique(module_top_df$gene_for_enrichment[!is.na(module_top_df$gene_for_enrichment)])), "\n")
cat("Unmapped selected rows:", nrow(unmapped_df), "\n")
cat("Raw background gar/vst_gene count:", nrow(background_genes_raw), "\n")
cat("Mapped background final_mapped_gene count:", length(background_genes), "\n")
cat("Unmapped background gar/vst_gene count:", nrow(background_unmapped), "\n")

all_ontology_results <- lapply(
  ontologies_to_run,
  run_one_ontology
)

names(all_ontology_results) <- ontologies_to_run

# ============================================================
# Combine all ontology result tables into one file
# ============================================================

non_null_results <- all_ontology_results[
  !vapply(all_ontology_results, is.null, logical(1))
]

if (length(non_null_results) > 0) {
  all_results_df <- do.call(rbind, non_null_results)
  
  all_results_df <- all_results_df %>%
    mutate(
      module_numeric = suppressWarnings(as.integer(module))
    ) %>%
    arrange(
      ontology,
      input_stage,
      module_numeric,
      p.adjust,
      pvalue
    ) %>%
    select(-module_numeric)
  
  write.csv(
    all_results_df,
    file.path(stage_outdir, "clusterprofiler_BP_CC_MF_all_results_combined.csv"),
    row.names = FALSE
  )
  
  all_sig_results_df <- all_results_df[
    !is.na(all_results_df$p.adjust) &
      all_results_df$p.adjust < fdr_cutoff,
    ,
    drop = FALSE
  ]
  
  write.csv(
    all_sig_results_df,
    file.path(stage_outdir, "clusterprofiler_BP_CC_MF_significant_FDR005_combined.csv"),
    row.names = FALSE
  )
}

cat("All ontology analyses finished.\n")
cat("Stage-level results written to:", stage_outdir, "\n")
