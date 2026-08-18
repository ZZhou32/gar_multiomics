# Cluster -> GO -> peak correlation -> motif workflow
#
# RStudio OnDemand usage:
# 1. In the RStudio Terminal, run:
#    source ~/.bashrc
#    use_r_amr186
#    export XDG_CACHE_HOME=/tmp/$USER-r-cache
#    mkdir -p "$XDG_CACHE_HOME"
#    R --vanilla
# 2. In that clean R session, run:
#    source("scripts/gar_atac_rna/cluster_eigengene_go_chromvar_interactive.R")
#
# This file is a pure-R version of the bash-wrapped workflow so it can be
# sourced section-by-section in RStudio. It should not be sourced from a
# project-renv session.

# =============================================================================
# Cluster -> GO -> peak correlation -> motif workflow
#
# This script is written so it can be run section-by-section in RStudio.
# Core inputs are:
#   1) GAR_RNA_analysis/data/gar_mfuzz_gene_clusters.csv
#   2) Gar_ATAC_RNA_correlation/correlation_empnull_nonexon/PEAK_GENE_map_from_HOMER_nonExon.csv
#   3) Gar_ATAC_RNA_correlation/data/ATAC_VST_stageMean.tsv
#
# Two additional local resources are used only for GO and chromVAR:
#   - GAR_Zebrafish_comparison/homologous/data/gar_zeb_ortho_refseq_inTPM.tsv
#   - GAR_genome_files/{gar_tx2gene.csv, zebrafish_tx2gene.csv}
#
# Important assumptions to revisit before final analysis:
#   - MFuzz stage "st_25_25" is treated as ATAC stage "25-26".
#   - MFuzz stage "st_29_29" is treated as ATAC stage "28-29".
#   - GO enrichment is done after mapping gar genes to zebrafish gene symbols.
# =============================================================================


# =============================================================================
# Section 1: User settings
# =============================================================================
library(ggplot2)
project_root <- Sys.getenv("PROJECT_ROOT", unset = "")
if (!nzchar(project_root)) {
  project_root <- getwd()
}
project_root <- normalizePath(project_root, mustWork = FALSE)
gar_atac_rna_correlation_root <- Sys.getenv(
  "GAR_ATAC_RNA_CORRELATION_ROOT",
  unset = "/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation"
)
gar_atac_rna_correlation_root <- normalizePath(
  gar_atac_rna_correlation_root,
  mustWork = FALSE
)
message("Using Gar_ATAC_RNA_correlation root: ", gar_atac_rna_correlation_root)

mfuzz_path <- file.path(
  project_root, "GAR_RNA_analysis", "data", "gar_mfuzz_gene_clusters_24.csv"
)
peak_gene_map_path <- file.path(
  gar_atac_rna_correlation_root, "correlation_empnull_nonexon",
  "PEAK_GENE_map_from_HOMER_nonExon.csv"
)
atac_stage_mean_path <- file.path(
  gar_atac_rna_correlation_root, "data", "ATAC_VST_stageMean.tsv"
)
# Optional local resources used in later sections.
gar_tx2gene_path <- file.path(project_root, "GAR_genome_files", "gar_tx2gene.csv")
zeb_tx2gene_path <- file.path(project_root, "GAR_genome_files", "zebrafish_tx2gene.csv")
gar_zeb_ortholog_path <- file.path(
  project_root, "GAR_Zebrafish_comparison", "homologous", "data",
  "gar_zeb_ortho_refseq_inTPM.tsv"
)
atac_raw_counts_path <- file.path(
  project_root, "GAR_ATAC_analysis", "pca", "matrix", "noncoding_ATAC_raw_counts_matrix.tsv"
)

output_root <- file.path(
  gar_atac_rna_correlation_root, "analysis", "cluster_mean_profile_workflow"
)
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(output_root)) {
  stop("Failed to create output_root: ", output_root)
}

# Choose one cluster by numeric ID or set cluster_label_to_use instead.
cluster_id_env <- Sys.getenv("CLUSTER_ID_TO_USE", unset = "")
cluster_id_to_use <- if (nzchar(cluster_id_env)) as.integer(cluster_id_env) else 3
if (!is.na(cluster_id_to_use) && !nzchar(cluster_id_env)) {
  cluster_id_to_use <- 3
}
if (nzchar(cluster_id_env) && is.na(cluster_id_to_use)) {
  stop("CLUSTER_ID_TO_USE must be a single integer when set.")
}
cluster_label_to_use <- NULL

# Correlation settings for peak vs cluster mean profile.
cor_method <- "spearman"
peak_direction <- "both"  # one of: "positive", "negative", "both"
# Correlation threshold mode:
# - "fixed": use min_abs_cor_fixed directly.
# - "sd_abs": use mean(abs(rho)) + cor_sd_multiplier * sd(abs(rho)) from observed peak-profile correlations.
cor_threshold_mode <- "sd_abs"  # one of: "fixed", "sd_abs"
min_abs_cor_fixed <- 0.70
cor_sd_multiplier <- 1.0
min_abs_cor_floor <- 0.0
min_abs_cor_ceiling <- 0.99
sd_multiplier_diagnostic_values <- c(0.5, 1.0, 1.5)
# Peak subset selection is now based on abs(rho) only (no peak-level significance filter).
# FDR thresholds are applied only at the final motif-level combined filtering step.
peak_significance_column <- "fdr"  # retained for compatibility in downstream reporting columns
max_peak_significance <- 0.10      # retained but no longer used for peak subset selection

# GO settings.
run_go <- FALSE
go_ontology <- "BP"
go_show_n <- 15

# chromVAR settings.
run_chromvar <- TRUE
run_direct_motif_enrichment <- TRUE
motif_show_n <- 20
chromvar_subset_names <- c("neg", "pos")  # run chromVAR on both sign-specific subsets
force_serial_chromvar <- TRUE
min_selected_peaks_for_chromvar <- 2
# Offline JASPAR option:
# Set JASPAR_SQLITE_PATH to a downloaded JASPAR sqlite file (e.g., JASPAR2022.sqlite)
# to avoid any network access during package loading.
jaspar_sqlite_default <- file.path(
  gar_atac_rna_correlation_root, "data", "jaspar", "JASPAR2022.sqlite"
)
jaspar_sqlite_path <- Sys.getenv("JASPAR_SQLITE_PATH", unset = jaspar_sqlite_default)

# Cross-test overlap settings: motif enrichment + chromVAR
motif_enrichment_overlap_fdr_cutoff <- 0.10
chromvar_overlap_fdr_cutoff <- 0.10

# Standardized non-red/blue lollipop palette for adjusted p-values (FDR/q-value).
fdr_color_low <- "#117A65"   # lower FDR (more significant)
fdr_color_high <- "#E7D8A8"  # higher FDR (less significant)
fdr_color_na <- "grey80"


# =============================================================================
# Section 2: Helpers
# =============================================================================

require_section_packages <- function(pkgs, section_name) {
  installed_pkgs <- rownames(installed.packages())
  missing_pkgs <- setdiff(pkgs, installed_pkgs)
  if (length(missing_pkgs) > 0) {
    stop(
      section_name, " requires missing packages: ",
      paste(missing_pkgs, collapse = ", "),
      "\nInstall them first, then rerun this section."
    )
  }
  invisible(TRUE)
}

probe_package_loads <- function(pkgs) {
  rscript_bin <- file.path(R.home("bin"), "Rscript")
  probe_file <- tempfile(fileext = ".R")
  on.exit(unlink(probe_file), add = TRUE)

  expr <- c(
    paste0(
      "pkgs <- c(",
      paste(sprintf('\"%s\"', pkgs), collapse = ", "),
      ")"
    ),
    "for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))"
  )
  writeLines(expr, probe_file)

  probe_out <- suppressWarnings(
    system2(
      rscript_bin,
      c("--vanilla", probe_file),
      stdout = TRUE,
      stderr = TRUE
    )
  )

  status <- attr(probe_out, "status")
  list(
    ok = is.null(status) || identical(status, 0L),
    output = paste(probe_out, collapse = "\n")
  )
}

ensure_loadable_packages <- function(pkgs, section_name) {
  require_section_packages(pkgs, section_name)

  probe_res <- probe_package_loads(pkgs)
  if (!probe_res$ok) {
    stop(
      section_name, " packages are installed but could not be loaded in a clean R subprocess.\n",
      "This usually means one of their compiled dependencies is incompatible with the current machine.\n",
      "Probe output:\n",
      probe_res$output
    )
  }

  invisible(TRUE)
}

read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
}

read_numeric_matrix <- function(path) {
  df <- read_table_auto(path)
  stopifnot(ncol(df) >= 2)
  row_ids <- df[[1]]
  rownames(df) <- row_ids
  df <- df[, -1, drop = FALSE]
  mat <- as.matrix(df)
  suppressWarnings(storage.mode(mat) <- "numeric")
  if (anyNA(mat)) {
    stop("Numeric coercion produced NA values in: ", path)
  }
  mat
}

strip_version <- function(x) {
  sub("\\.[0-9]+$", "", trimws(as.character(x)))
}

sanitize_for_path <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x
}

parse_ratio <- function(x) {
  pieces <- strsplit(as.character(x), "/", fixed = TRUE)
  vapply(
    pieces,
    function(parts) as.numeric(parts[1]) / as.numeric(parts[2]),
    numeric(1)
  )
}

peak_id_to_bed3 <- function(peak_ids) {
  data.frame(
    chrom = sub(":.*", "", peak_ids),
    start = as.integer(sub(".*:(\\d+)-\\d+$", "\\1", peak_ids)) - 1L,
    end = as.integer(sub(".*-(\\d+)$", "\\1", peak_ids)),
    stringsAsFactors = FALSE
  )
}

peak_id_to_ranges_df <- function(peak_ids) {
  data.frame(
    seqnames = sub(":.*", "", peak_ids),
    start = as.integer(sub(".*:(\\d+)-\\d+$", "\\1", peak_ids)),
    end = as.integer(sub(".*-(\\d+)$", "\\1", peak_ids)),
    stringsAsFactors = FALSE
  )
}

extract_stage <- function(sample_names) {
  out <- sub(".*?([0-9]+-[0-9]+).*", "\\1", sample_names)
  out[!grepl("^[0-9]+-[0-9]+$", out)] <- NA_character_
  out
}

stage_rename_map <- c(
  st_21_22 = "21-22",
  st_22_23 = "22-23",
  st_24_25 = "24-25",
  st_25_25 = "25-26",
  st_25_26 = "25-26",
  st_27_28 = "27-28",
  st_28_29 = "28-29",
  st_29_29 = "28-29",
  st_30_31 = "30-31",
  st_31_32 = "31-32",
  st_32_33 = "32-33",
  st_33_34 = "33-34"
)

harmonize_stage_names <- function(x) {
  out <- unname(stage_rename_map[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

pick_cluster_rows <- function(cluster_df, cluster_id = NULL, cluster_label = NULL) {
  if (!is.null(cluster_id)) {
    out <- cluster_df %>% filter(Cluster == cluster_id)
  } else if (!is.null(cluster_label)) {
    out <- cluster_df %>% filter(Label == cluster_label)
  } else {
    stop("Provide either cluster_id or cluster_label.")
  }

  if (nrow(out) == 0) {
    stop("No rows found for the selected cluster.")
  }

  out
}

compute_cluster_mean_profile <- function(cluster_matrix) {
  colMeans(cluster_matrix)
}

correlate_peaks_to_profile <- function(atac_matrix, profile, method = "spearman") {
  stopifnot(ncol(atac_matrix) == length(profile))

  res <- lapply(seq_len(nrow(atac_matrix)), function(i) {
    peak_values <- as.numeric(atac_matrix[i, ])
    test <- suppressWarnings(
      cor.test(peak_values, profile, method = method, exact = FALSE)
    )

    data.frame(
      peak_id = rownames(atac_matrix)[i],
      rho = unname(test$estimate),
      p_value = test$p.value,
      stringsAsFactors = FALSE
    )
  })

  bind_rows(res) %>%
    mutate(
      fdr = p.adjust(p_value, method = "BH"),
      abs_rho = abs(rho)
    ) %>%
    arrange(desc(abs_rho), fdr)
}

build_gar_to_zeb_symbol_map <- function(gar_tx2gene_path,
                                        gar_zeb_ortholog_path,
                                        zeb_tx2gene_path) {
  gar_tx2gene <- read.csv(
    gar_tx2gene_path, stringsAsFactors = FALSE, check.names = FALSE
  ) %>%
    transmute(
      gar_gene = gene_id,
      gar_tx = strip_version(transcript_id)
    ) %>%
    filter(!is.na(gar_gene), !is.na(gar_tx), gar_gene != "", gar_tx != "") %>%
    distinct()

  gar_zeb_ortholog <- read.delim(
    gar_zeb_ortholog_path, stringsAsFactors = FALSE, check.names = FALSE
  ) %>%
    transmute(
      gar_tx = strip_version(gar_refseq),
      zeb_tx = strip_version(Zebrafish_symbol)
    ) %>%
    filter(!is.na(gar_tx), !is.na(zeb_tx), gar_tx != "", zeb_tx != "") %>%
    distinct()

  zeb_tx2gene <- read.csv(
    zeb_tx2gene_path, stringsAsFactors = FALSE, check.names = FALSE
  ) %>%
    transmute(
      zeb_tx = strip_version(TXNAME),
      zeb_gene = GENEID
    ) %>%
    filter(!is.na(zeb_tx), !is.na(zeb_gene), zeb_tx != "", zeb_gene != "") %>%
    distinct()

  gar_tx2gene %>%
    inner_join(gar_zeb_ortholog, by = "gar_tx") %>%
    inner_join(zeb_tx2gene, by = "zeb_tx") %>%
    distinct(gar_gene, zeb_gene)
}

extract_motif_tf_name <- function(motif_id, jaspar_pfms) {
  # Extract TF name from JASPAR motif ID
  # Format is typically: MA0001.1 -> retrieves the name from the motif object
  tryCatch(
    {
      # Try to get the motif name from the PFM matrix
      if (motif_id %in% names(jaspar_pfms)) {
        name <- name(jaspar_pfms[[motif_id]])
        return(name)
      } else {
        return(motif_id)
      }
    },
    error = function(e) motif_id
  )
}

build_motif_name_map <- function(jaspar_pfms) {
  # Build a mapping from JASPAR ID to TF name
  name_map <- setNames(
    nm = names(jaspar_pfms),
    object = vapply(
      names(jaspar_pfms),
      function(mid) tryCatch(
        name(jaspar_pfms[[mid]]),
        error = function(e) mid
      ),
      character(1)
    )
  )
  name_map
}

safe_profile_cor_test <- function(x, y, method = "spearman", min_finite = 3) {
  keep <- is.finite(x) & is.finite(y)
  n_finite <- sum(keep)

  if (n_finite < min_finite) {
    return(list(
      rho = NA_real_,
      p_value = NA_real_,
      note = paste0("not enough finite observations (n=", n_finite, ")")
    ))
  }

  x_use <- x[keep]
  y_use <- y[keep]

  if (length(unique(x_use)) < 2 || length(unique(y_use)) < 2) {
    return(list(
      rho = NA_real_,
      p_value = NA_real_,
      note = "constant profile after filtering finite observations"
    ))
  }

  test <- tryCatch(
    suppressWarnings(cor.test(x_use, y_use, method = method, exact = FALSE)),
    error = function(e) e
  )

  if (inherits(test, "error")) {
    return(list(
      rho = NA_real_,
      p_value = NA_real_,
      note = conditionMessage(test)
    ))
  }

  list(
    rho = unname(test$estimate),
    p_value = test$p.value,
    note = "ok"
  )
}

peak_direction_to_subset <- c(
  positive = "pos",
  negative = "neg",
  both = "both"
)

peak_subset_title_map <- c(
  pos = "positively correlated peaks",
  neg = "negatively correlated peaks",
  both = "all threshold-passing peaks"
)

peak_hist_color_map <- c(
  neg = "#d73027",
  mid = "grey70",
  pos = "#4575b4"
)

classify_peak_correlation_group <- function(rho, min_abs_cor) {
  out <- ifelse(
    rho >= min_abs_cor,
    "pos",
    ifelse(rho <= -min_abs_cor, "neg", "mid")
  )
  factor(out, levels = c("neg", "mid", "pos"))
}

make_peak_hist_breaks <- function(x, min_abs_cor, n_bins = 40) {
  hist_range <- range(x, na.rm = TRUE)
  pretty_breaks <- pretty(hist_range, n = n_bins)
  sort(unique(c(
    hist_range[1],
    pretty_breaks,
    -min_abs_cor,
    min_abs_cor,
    hist_range[2]
  )))
}

build_peak_subsets <- function(peak_cor_df,
                               min_abs_cor,
                               significance_column,
                               max_peak_significance) {
  # Peak subset selection intentionally uses correlation cutoff only.
  # Significance thresholds are applied later at the combined motif-level filtering step.
  list(
    pos = peak_cor_df %>% filter(rho >= min_abs_cor),
    neg = peak_cor_df %>% filter(rho <= -min_abs_cor),
    both = peak_cor_df %>% filter(abs_rho >= min_abs_cor)
  )
}

compute_min_abs_cor <- function(peak_cor_df,
                                threshold_mode = "fixed",
                                min_abs_cor_fixed = 0.70,
                                cor_sd_multiplier = 1.0,
                                min_abs_cor_floor = 0.0,
                                min_abs_cor_ceiling = 0.99) {
  if (!threshold_mode %in% c("fixed", "sd_abs")) {
    stop("cor_threshold_mode must be one of: fixed, sd_abs")
  }

  if (threshold_mode == "fixed") {
    return(list(
      min_abs_cor = min_abs_cor_fixed,
      method = "fixed",
      details = paste0("fixed cutoff = ", signif(min_abs_cor_fixed, 4))
    ))
  }

  abs_rho <- peak_cor_df$abs_rho
  finite_abs_rho <- abs_rho[is.finite(abs_rho)]
  if (length(finite_abs_rho) == 0) {
    stop("Cannot compute sd_abs threshold: no finite abs(rho) values found.")
  }

  abs_mean <- mean(finite_abs_rho)
  abs_sd <- stats::sd(finite_abs_rho)
  if (!is.finite(abs_sd)) {
    abs_sd <- 0
  }

  dynamic_cutoff <- abs_mean + cor_sd_multiplier * abs_sd
  bounded_cutoff <- min(max(dynamic_cutoff, min_abs_cor_floor), min_abs_cor_ceiling)

  list(
    min_abs_cor = bounded_cutoff,
    method = "sd_abs",
    details = paste0(
      "mean(abs(rho)) + ", cor_sd_multiplier, " * sd(abs(rho)) = ",
      signif(abs_mean, 4), " + ", cor_sd_multiplier, " * ", signif(abs_sd, 4),
      " -> raw ", signif(dynamic_cutoff, 4),
      ", bounded to ", signif(bounded_cutoff, 4),
      " [", min_abs_cor_floor, ", ", min_abs_cor_ceiling, "]"
    )
  )
}

build_sd_multiplier_diagnostic <- function(peak_cor_df,
                                           sd_multiplier_values,
                                           min_abs_cor_floor = 0.0,
                                           min_abs_cor_ceiling = 0.99) {
  n_total <- nrow(peak_cor_df)
  if (n_total == 0) {
    return(data.frame(
      sd_multiplier = numeric(),
      min_abs_cor = numeric(),
      n_total = integer(),
      n_pos = integer(),
      n_neg = integer(),
      n_both = integer(),
      pct_both_of_total = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(lapply(sd_multiplier_values, function(mult) {
    threshold_info_i <- compute_min_abs_cor(
      peak_cor_df = peak_cor_df,
      threshold_mode = "sd_abs",
      cor_sd_multiplier = mult,
      min_abs_cor_floor = min_abs_cor_floor,
      min_abs_cor_ceiling = min_abs_cor_ceiling
    )

    subsets_i <- build_peak_subsets(
      peak_cor_df = peak_cor_df,
      min_abs_cor = threshold_info_i$min_abs_cor,
      significance_column = NULL,
      max_peak_significance = NULL
    )

    data.frame(
      sd_multiplier = mult,
      min_abs_cor = threshold_info_i$min_abs_cor,
      n_total = n_total,
      n_pos = nrow(subsets_i$pos),
      n_neg = nrow(subsets_i$neg),
      n_both = nrow(subsets_i$both),
      pct_both_of_total = 100 * nrow(subsets_i$both) / n_total,
      stringsAsFactors = FALSE
    )
  }))
}

make_lollipop_plot <- function(df,
                               x_col,
                               y_col,
                               size_col,
                               color_col,
                               title,
                               x_label,
                               y_label) {
  ggplot(df, aes(x = .data[[x_col]], y = reorder(.data[[y_col]], .data[[x_col]]))) +
    geom_segment(
      aes(x = 0, xend = .data[[x_col]], yend = .data[[y_col]]),
      linewidth = 0.5,
      color = "grey70"
    ) +
    geom_point(
      aes(size = .data[[size_col]], color = .data[[color_col]])
    ) +
    labs(
      title = title,
      x = x_label,
      y = y_label,
      size = size_col,
      color = color_col
    ) +
    theme_bw(base_size = 12)
}

add_fdr_color_scale <- function(label = "Adjusted p-value") {
  scale_color_gradient(
    low = fdr_color_low,
    high = fdr_color_high,
    trans = "reverse",
    na.value = fdr_color_na,
    name = label
  )
}

add_rho_size_scale <- function(label = "abs_rho") {
  scale_args <- list(
    name = label,
    limits = c(0.5, 1.0),
    range = c(2.5, 8)
  )
  if ("oob" %in% names(formals(ggplot2::scale_size_continuous))) {
    scale_args$oob <- scales::squish
  }
  do.call(ggplot2::scale_size_continuous, scale_args)
}


# =============================================================================
# Section 3: Read and harmonize the three main inputs
# =============================================================================

mfuzz_df <- read.csv(mfuzz_path, stringsAsFactors = FALSE, check.names = FALSE)
peak_gene_map_df <- read.csv(
  peak_gene_map_path, stringsAsFactors = FALSE, check.names = FALSE
)

atac_stage_mean <- read_numeric_matrix(atac_stage_mean_path)

if ("X" %in% names(mfuzz_df)) {
  mfuzz_df <- mfuzz_df %>% select(-X)
}
if ("" %in% names(mfuzz_df)) {
  mfuzz_df <- mfuzz_df[, names(mfuzz_df) != "", drop = FALSE]
}

stage_cols_mfuzz <- names(mfuzz_df)[grepl("^st_", names(mfuzz_df))]
if (length(stage_cols_mfuzz) == 0) {
  stop("Could not find MFuzz stage columns.")
}

stage_cols_mfuzz_harmonized <- harmonize_stage_names(stage_cols_mfuzz)
names(mfuzz_df)[match(stage_cols_mfuzz, names(mfuzz_df))] <- stage_cols_mfuzz_harmonized

common_stages <- intersect(colnames(atac_stage_mean), stage_cols_mfuzz_harmonized)
if (length(common_stages) < 3) {
  stop("Too few common stages between MFuzz and ATAC after harmonization.")
}

stage_order <- colnames(atac_stage_mean)[colnames(atac_stage_mean) %in% common_stages]
library(dplyr)
mfuzz_df <- mfuzz_df %>%
  mutate(
    Cluster = as.integer(Cluster),
    Label = as.character(Label),
    Gene = as.character(Gene)
  )

peak_gene_map_df <- peak_gene_map_df %>%
  transmute(
    peak_id = as.character(peak_id),
    gene_id = as.character(gene_id)
  ) %>%
  filter(!is.na(peak_id), !is.na(gene_id), peak_id != "", gene_id != "") %>%
  distinct()

if (!peak_significance_column %in% c("p_value", "fdr")) {
  stop("peak_significance_column must be either 'p_value' or 'fdr'.")
}


# =============================================================================
# Section 4: Select one cluster and compute its mean profile
# =============================================================================
library(ggplot2)
cluster_rows <- pick_cluster_rows(
  mfuzz_df,
  cluster_id = cluster_id_to_use,
  cluster_label = cluster_label_to_use
)

cluster_label_final <- unique(cluster_rows$Label)
cluster_id_final <- unique(cluster_rows$Cluster)

if (length(cluster_label_final) != 1 || length(cluster_id_final) != 1) {
  stop("Selected cluster rows map to multiple labels or IDs.")
}

cluster_dir <- file.path(
  output_root,
  paste0(
    "cluster_",
    sprintf("%02d", cluster_id_final),
    "_",
    sanitize_for_path(cluster_label_final)
  )
)
dir.create(cluster_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(cluster_dir)) {
  stop("Failed to create cluster_dir: ", cluster_dir)
}

cluster_matrix <- cluster_rows %>%
  select(Gene, all_of(stage_order)) %>%
  distinct(Gene, .keep_all = TRUE)

rownames(cluster_matrix) <- cluster_matrix$Gene
cluster_matrix <- as.matrix(cluster_matrix[, stage_order, drop = FALSE])
storage.mode(cluster_matrix) <- "numeric"

mean_profile_vec <- compute_cluster_mean_profile(cluster_matrix)
profile_df <- data.frame(
  stage = stage_order,
  mean_profile = as.numeric(mean_profile_vec[stage_order]),
  stringsAsFactors = FALSE
)

write.csv(
  data.frame(
    cluster_id = cluster_id_final,
    cluster_label = cluster_label_final,
    n_genes = nrow(cluster_matrix)
  ),
  file.path(cluster_dir, "cluster_summary.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(gene_id = rownames(cluster_matrix), stringsAsFactors = FALSE),
  file.path(cluster_dir, "cluster_gene_list.csv"),
  row.names = FALSE
)
write.csv(profile_df, file.path(cluster_dir, "cluster_mean_profile.csv"), row.names = FALSE)

p_mean_profile <- ggplot(
  profile_df,
  aes(x = factor(stage, levels = stage_order), y = mean_profile, group = 1)
) +
  geom_line(linewidth = 1.1, color = "#e31a1c") +
  geom_point(size = 2, color = "#e31a1c") +
  labs(
    title = paste0(
      "Cluster ", cluster_id_final, " (", cluster_label_final, ") mean profile"
    ),
    x = "Stage",
    y = "Mean MFuzz z-score"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path(cluster_dir, "cluster_mean_profile.png"),
  plot = p_mean_profile,
  width = 7.5,
  height = 4.5,
  dpi = 300
)


# =============================================================================
# Section 5: Collect peaks assigned to genes in the selected cluster
# =============================================================================

cluster_genes <- rownames(cluster_matrix)

cluster_peak_map <- peak_gene_map_df %>%
  filter(gene_id %in% cluster_genes) %>%
  distinct()

cluster_peak_ids <- unique(cluster_peak_map$peak_id)

write.csv(cluster_peak_map, file.path(cluster_dir, "cluster_peak_gene_map.csv"), row.names = FALSE)

if (length(cluster_peak_ids) == 0) {
  stop("No peaks were assigned to genes in the selected cluster.")
}

cluster_peak_bed <- peak_id_to_bed3(cluster_peak_ids)
# cluster_assigned_peaks.bed output is intentionally skipped to reduce redundant files.


# =============================================================================
# Section 6: Correlate peak accessibility with the cluster mean profile
# =============================================================================

peak_matrix <- atac_stage_mean[cluster_peak_ids, stage_order, drop = FALSE]
peak_matrix <- peak_matrix[rownames(peak_matrix) %in% cluster_peak_ids, , drop = FALSE]

peak_cor_df <- correlate_peaks_to_profile(
  atac_matrix = peak_matrix,
  profile = profile_df$mean_profile,
  method = cor_method
) %>%
  left_join(
    cluster_peak_map %>%
      group_by(peak_id) %>%
      summarise(
        mapped_genes = paste(sort(unique(gene_id)), collapse = ";"),
        .groups = "drop"
      ),
    by = "peak_id"
  )

threshold_info <- compute_min_abs_cor(
  peak_cor_df = peak_cor_df,
  threshold_mode = cor_threshold_mode,
  min_abs_cor_fixed = min_abs_cor_fixed,
  cor_sd_multiplier = cor_sd_multiplier,
  min_abs_cor_floor = min_abs_cor_floor,
  min_abs_cor_ceiling = min_abs_cor_ceiling
)
min_abs_cor <- threshold_info$min_abs_cor

selected_peak_subset <- unname(peak_direction_to_subset[peak_direction])
if (is.na(selected_peak_subset)) {
  stop("peak_direction must be one of: positive, negative, both")
}

peak_subset_df_list <- build_peak_subsets(
  peak_cor_df = peak_cor_df,
  min_abs_cor = min_abs_cor,
  significance_column = peak_significance_column,
  max_peak_significance = max_peak_significance
)
selected_peak_df <- peak_subset_df_list[[selected_peak_subset]]

write.csv(
  peak_cor_df,
  file.path(cluster_dir, "peak_mean_profile_correlations_all.csv"),
  row.names = FALSE
)
writeLines(
  c(
    paste0("cor_threshold_mode: ", cor_threshold_mode),
    paste0("effective_min_abs_cor: ", signif(min_abs_cor, 6)),
    paste0("threshold_details: ", threshold_info$details)
  ),
  con = file.path(cluster_dir, "peak_correlation_threshold_summary.txt")
)

sd_diag_df <- build_sd_multiplier_diagnostic(
  peak_cor_df = peak_cor_df,
  sd_multiplier_values = sd_multiplier_diagnostic_values,
  min_abs_cor_floor = min_abs_cor_floor,
  min_abs_cor_ceiling = min_abs_cor_ceiling
)
write.csv(
  sd_diag_df,
  file.path(cluster_dir, "peak_correlation_sd_multiplier_diagnostic.csv"),
  row.names = FALSE
)
if (nrow(sd_diag_df) > 0) {
  p_sd_diag <- ggplot(sd_diag_df, aes(x = sd_multiplier, y = n_both)) +
    geom_line(color = "#1b9e77", linewidth = 1) +
    geom_point(color = "#1b9e77", size = 2.5) +
    geom_text(
      aes(label = paste0("cutoff=", signif(min_abs_cor, 3))),
      nudge_y = max(1, 0.03 * max(sd_diag_df$n_both, na.rm = TRUE)),
      size = 3
    ) +
    scale_x_continuous(breaks = sd_multiplier_diagnostic_values) +
    labs(
      title = paste0(
        "Peaks passing filter across SD multipliers: cluster ", cluster_id_final,
        " (", cluster_label_final, ")"
      ),
      x = "SD multiplier for mean(abs(rho)) + k*sd(abs(rho))",
      y = "Number of passing peaks (|rho| threshold only)"
    ) +
    theme_bw(base_size = 12)

  ggsave(
    filename = file.path(cluster_dir, "peak_correlation_sd_multiplier_diagnostic.png"),
    plot = p_sd_diag,
    width = 7.5,
    height = 4.5,
    dpi = 300
  )
}
for (subset_name in names(peak_subset_df_list)) {
  subset_df <- peak_subset_df_list[[subset_name]]

  if (identical(subset_name, selected_peak_subset)) {
    write.csv(
      subset_df,
      file.path(
        cluster_dir,
        paste0(
          "peak_mean_profile_correlations_subset_",
          subset_name,
          "_rho",
          format(min_abs_cor, trim = TRUE),
          "_sdOnly",
          ".csv"
        )
      ),
      row.names = FALSE
    )
  }

  if (nrow(subset_df) > 0) {
    subset_peak_bed <- peak_id_to_bed3(subset_df$peak_id)
    write.table(
      subset_peak_bed,
      file = file.path(
        cluster_dir,
        paste0("mean_profile_correlated_peaks_subset_", subset_name, ".bed")
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE
    )
  }
}

peak_cor_hist_df <- peak_cor_df %>%
  mutate(correlation_group = classify_peak_correlation_group(rho, min_abs_cor))
hist_breaks <- make_peak_hist_breaks(peak_cor_hist_df$rho, min_abs_cor = min_abs_cor)

p_cor_hist <- ggplot(peak_cor_hist_df, aes(x = rho, fill = correlation_group)) +
  geom_histogram(breaks = hist_breaks, color = "white") +
  scale_fill_manual(
    values = peak_hist_color_map,
    breaks = c("neg", "mid", "pos"),
    labels = c("Negative", "Intermediate", "Positive"),
    name = "Peak subset"
  ) +
  geom_vline(xintercept = c(-min_abs_cor, min_abs_cor), linetype = "dashed", color = "firebrick") +
  labs(
    title = paste0(
      "Peak vs cluster mean-profile correlations: cluster ", cluster_id_final,
      " (", cluster_label_final, ")"
    ),
    x = paste0("Correlation (", cor_method, ")"),
    y = "Number of peaks"
  ) +
  theme_bw(base_size = 12)

ggsave(
  filename = file.path(cluster_dir, "peak_mean_profile_correlation_histogram_signed.png"),
  plot = p_cor_hist,
  width = 7,
  height = 4.5,
  dpi = 300
)


# =============================================================================
# Section 7: Optional GO enrichment for the cluster gene set 
# It is not working so far...
# =============================================================================

if (run_go) {
  ensure_loadable_packages(
    c("clusterProfiler", "org.Dr.eg.db", "AnnotationDbi"),
    "GO section"
  )

  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Dr.eg.db)
  })

  gar_to_zeb_map <- build_gar_to_zeb_symbol_map(
    gar_tx2gene_path = gar_tx2gene_path,
    gar_zeb_ortholog_path = gar_zeb_ortholog_path,
    zeb_tx2gene_path = zeb_tx2gene_path
  )

  cluster_go_map <- gar_to_zeb_map %>%
    filter(gar_gene %in% cluster_genes)

  gene_universe <- unique(gar_to_zeb_map$zeb_gene)
  cluster_go_genes <- unique(cluster_go_map$zeb_gene)

  write.csv(gar_to_zeb_map, file.path(cluster_dir, "gar_to_zeb_gene_map_all.csv"), row.names = FALSE)
  write.csv(cluster_go_map, file.path(cluster_dir, "gar_to_zeb_gene_map_cluster.csv"), row.names = FALSE)

  if (length(cluster_go_genes) < 10) {
    stop(
      "Too few mapped zebrafish genes for GO enrichment: ",
      length(cluster_go_genes)
    )
  }

  go_res <- clusterProfiler::enrichGO(
    gene = cluster_go_genes,
    universe = gene_universe,
    OrgDb = org.Dr.eg.db::org.Dr.eg.db,
    keyType = "SYMBOL",
    ont = go_ontology,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  go_df <- as.data.frame(go_res)
  write.csv(go_df, file.path(cluster_dir, paste0("go_enrichment_", go_ontology, ".csv")), row.names = FALSE)

  if (nrow(go_df) > 0) {
    go_plot_df <- go_df %>%
      mutate(gene_ratio_numeric = parse_ratio(GeneRatio)) %>%
      arrange(p.adjust, desc(Count)) %>%
      slice_head(n = go_show_n)

    p_go <- make_lollipop_plot(
      df = go_plot_df,
      x_col = "gene_ratio_numeric",
      y_col = "Description",
      size_col = "Count",
      color_col = "p.adjust",
      title = paste0(
        "GO ", go_ontology, " enrichment for cluster ",
        cluster_id_final, " (", cluster_label_final, ")"
      ),
      x_label = "Gene ratio",
      y_label = "GO term"
    ) +
      add_fdr_color_scale("GO FDR")

    ggsave(
      filename = file.path(cluster_dir, paste0("go_lollipop_", go_ontology, ".png")),
      plot = p_go,
      width = 9,
      height = 5.5,
      dpi = 300
    )
  }
}


# =============================================================================
# Section 8: Optional chromVAR on mean-profile-correlated peaks
# =============================================================================

chromvar_status_path <- file.path(cluster_dir, "chromvar_status_report.txt")
chromvar_status_lines <- character()
# Force sign-specific chromVAR subsets at runtime, even in interactive partial reruns.
chromvar_subset_names_runtime <- c("neg", "pos")

append_chromvar_status <- function(...) {
  chromvar_status_lines <<- c(chromvar_status_lines, paste0(...))
}

append_chromvar_status("cluster_id: ", cluster_id_final)
append_chromvar_status("cluster_label: ", cluster_label_final)
append_chromvar_status("chromvar_peak_subsets: ", paste(chromvar_subset_names_runtime, collapse = ","))
append_chromvar_status("selected_peaks_before_chromvar_pos: ", nrow(peak_subset_df_list$pos))
append_chromvar_status("selected_peaks_before_chromvar_neg: ", nrow(peak_subset_df_list$neg))
append_chromvar_status(
  "motif_overlap_filters: motif_fdr<", motif_enrichment_overlap_fdr_cutoff,
  ", chromvar_fdr<", chromvar_overlap_fdr_cutoff
)
append_chromvar_status("force_serial_chromvar: ", force_serial_chromvar)

if (run_chromvar) {
  tryCatch(
    {
      if (!nzchar(jaspar_sqlite_path) || !file.exists(jaspar_sqlite_path)) {
        stop(
          "Local JASPAR sqlite is required but not found.\n",
          "Expected path: ", jaspar_sqlite_path, "\n",
          "Set JASPAR_SQLITE_PATH to a valid local sqlite file."
        )
      }

      chromvar_pkgs <- c(
        "chromVAR",
        "SummarizedExperiment",
        "GenomicRanges",
        "IRanges",
        "BiocParallel",
        "motifmatchr",
        "TFBSTools",
        "ggplot2",
        "BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2",
        "DBI",
        "RSQLite"
      )
      ensure_loadable_packages(chromvar_pkgs, "chromVAR section")

      suppressPackageStartupMessages({
        library(chromVAR)
        library(SummarizedExperiment)
        library(GenomicRanges)
        library(IRanges)
        library(BiocParallel)
        library(motifmatchr)
        library(TFBSTools)
        library(BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2)
        library(DBI)
        library(RSQLite)
      })
      if (isTRUE(force_serial_chromvar)) {
        options(mc.cores = 1L)
        BiocParallel::register(BiocParallel::SerialParam(progressbar = FALSE), default = TRUE)
        append_chromvar_status("chromvar_execution_mode: serial")
      }

      if ((nrow(peak_subset_df_list$pos) + nrow(peak_subset_df_list$neg)) == 0) {
        append_chromvar_status("chromvar_skipped: no mean-profile-correlated peaks passed the current threshold in pos/neg subsets")
      } else {
        counts_df <- read.delim(
          atac_raw_counts_path,
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
        rownames(counts_df) <- counts_df[[1]]
        counts_df <- counts_df[, -1, drop = FALSE]

        counts_mat <- as.matrix(counts_df)
        storage.mode(counts_mat) <- "numeric"
        counts_mat <- round(counts_mat)
        storage.mode(counts_mat) <- "integer"

        row_ranges_df <- peak_id_to_ranges_df(rownames(counts_mat))
        row_gr <- GenomicRanges::GRanges(
          seqnames = row_ranges_df$seqnames,
          ranges = IRanges::IRanges(start = row_ranges_df$start, end = row_ranges_df$end)
        )
        names(row_gr) <- rownames(counts_mat)

        sample_stage <- extract_stage(colnames(counts_mat))
        if (anyNA(sample_stage)) {
          stop("Could not parse one or more stages from the ATAC raw count sample names.")
        }

        col_data <- S4Vectors::DataFrame(
          sample = colnames(counts_mat),
          stage = sample_stage,
          row.names = colnames(counts_mat)
        )

        se_counts <- SummarizedExperiment::SummarizedExperiment(
          assays = list(counts = counts_mat),
          rowRanges = row_gr,
          colData = col_data
        )

        genome_obj <- BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2::BSgenome.LepisosteusOculatus.NCBI.fLepOcu1hap2
        se_gc <- chromVAR::addGCBias(se_counts, genome = genome_obj)
        se_filtered <- chromVAR::filterPeaks(se_gc, non_overlapping = TRUE)
        append_chromvar_status("peaks_after_chromvar_filtering: ", nrow(se_filtered))

        jaspar_opts <- list(
          collection = "CORE",
          tax_group = "vertebrates",
          all_versions = FALSE
        )
        append_chromvar_status("jaspar_source: local_sqlite")
        append_chromvar_status("jaspar_sqlite_path: ", jaspar_sqlite_path)
        jaspar_con <- DBI::dbConnect(RSQLite::SQLite(), jaspar_sqlite_path)
        on.exit(try(DBI::dbDisconnect(jaspar_con), silent = TRUE), add = TRUE)
        motif_pfms <- TFBSTools::getMatrixSet(jaspar_con, jaspar_opts)
        DBI::dbDisconnect(jaspar_con)
        motif_name_map <- build_motif_name_map(motif_pfms)
        motif_ix <- motifmatchr::matchMotifs(motif_pfms, se_filtered, genome = genome_obj)
        motif_match_matrix <- motifmatchr::motifMatches(motif_ix)
        motif_match_matrix <- as.matrix(motif_match_matrix)
        peak_subset_keep_list <- lapply(
          peak_subset_df_list[chromvar_subset_names_runtime],
          function(subset_df) rownames(se_filtered) %in% subset_df$peak_id
        )

        motif_peak_gene_exports <- list()
        motif_chromvar_joined_exports <- list()
        motif_chromvar_filtered_exports <- list()
        motif_overlap_all_exports <- list()
        motif_overlap_sig_exports <- list()
        any_subset_ran <- FALSE

        for (subset_name in names(peak_subset_keep_list)) {
          selected_flag <- peak_subset_keep_list[[subset_name]]
          selected_peak_ids <- rownames(se_filtered)[selected_flag]
          append_chromvar_status(
            "selected_peaks_after_chromvar_filtering_", subset_name, ": ", sum(selected_flag)
          )

          motif_cor_df <- data.frame(
            motif_id = character(),
            tf_name = character(),
            rho = numeric(),
            p_value = numeric(),
            note = character(),
            fdr = numeric(),
            abs_rho = numeric(),
            stringsAsFactors = FALSE
          )

          n_selected_peaks <- sum(selected_flag)
          if (n_selected_peaks == 0) {
            append_chromvar_status(
              "chromvar_skipped_", subset_name, ": no selected peaks remained after chromVAR peak filtering"
            )
            dev_stage_mean <- matrix(
              nrow = 0,
              ncol = length(stage_order),
              dimnames = list(character(), stage_order)
            )
          } else if (n_selected_peaks < min_selected_peaks_for_chromvar) {
            append_chromvar_status(
              "chromvar_skipped_", subset_name, ": too few selected peaks for chromVAR deviations (n=",
              n_selected_peaks, ", min_required=", min_selected_peaks_for_chromvar, ")"
            )
            dev_stage_mean <- matrix(
              nrow = 0,
              ncol = length(stage_order),
              dimnames = list(character(), stage_order)
            )
          } else {
            any_subset_ran <- TRUE
            se_selected <- se_filtered[selected_flag, ]
            motif_ix_selected <- motif_ix[selected_flag, ]
            dev <- chromVAR::computeDeviations(object = se_selected, annotations = motif_ix_selected)
            dev_z <- SummarizedExperiment::assay(dev, "z")

            dev_stage_mean <- sapply(stage_order, function(stg) {
              cols <- which(SummarizedExperiment::colData(dev)$stage == stg)
              if (length(cols) == 0) {
                rep(NA_real_, nrow(dev_z))
              } else if (length(cols) == 1) {
                dev_z[, cols]
              } else {
                rowMeans(dev_z[, cols, drop = FALSE], na.rm = TRUE)
              }
            })
            dev_stage_mean <- as.matrix(dev_stage_mean)

            if (nrow(dev_stage_mean) > 0) {
              motif_cor_df <- lapply(seq_len(nrow(dev_stage_mean)), function(i) {
                motif_id <- rownames(dev_stage_mean)[i]
                tf_name <- motif_name_map[motif_id]
                if (is.na(tf_name)) tf_name <- motif_id

                cor_res <- safe_profile_cor_test(
                  x = as.numeric(dev_stage_mean[i, ]),
                  y = profile_df$mean_profile,
                  method = "spearman"
                )

                data.frame(
                  motif_id = motif_id,
                  tf_name = tf_name,
                  rho = cor_res$rho,
                  p_value = cor_res$p_value,
                  note = cor_res$note,
                  stringsAsFactors = FALSE
                )
              }) %>%
                bind_rows() %>%
                mutate(
                  fdr = p.adjust(p_value, method = "BH"),
                  abs_rho = abs(rho)
                ) %>%
                arrange(desc(abs_rho), fdr)
            } else {
              append_chromvar_status(
                "chromvar_skipped_", subset_name, ": no motifs available after deviation calculation"
              )
            }
          }

          append_chromvar_status("motifs_tested_", subset_name, ": ", nrow(motif_cor_df))
          append_chromvar_status(
            "motifs_with_unusable_profiles_", subset_name, ": ",
            sum(motif_cor_df$note != "ok", na.rm = TRUE)
          )

          write.csv(
            as.data.frame(dev_stage_mean),
            file.path(
              cluster_dir,
              paste0("chromvar_motif_deviation_stage_mean_subset_", subset_name, ".csv")
            ),
            row.names = TRUE
          )

          write.csv(
            motif_cor_df,
            file.path(
              cluster_dir,
              paste0("chromvar_motif_mean_profile_correlations_subset_", subset_name, ".csv")
            ),
            row.names = FALSE
          )

          motif_cor_plot_df <- motif_cor_df %>%
            filter(!is.na(rho), !is.na(fdr)) %>%
            mutate(display_name = paste0(tf_name, " (", motif_id, ")")) %>%
            slice_head(n = motif_show_n)

          if (nrow(motif_cor_plot_df) > 0) {
            p_motif_cor <- make_lollipop_plot(
              df = motif_cor_plot_df,
              x_col = "rho",
              y_col = "display_name",
              size_col = "abs_rho",
              color_col = "fdr",
              title = paste0(
                "chromVAR motif deviations vs cluster mean profile (", subset_name, "): ",
                cluster_id_final, " (", cluster_label_final, ")"
              ),
              x_label = "Spearman rho",
              y_label = "TF Motif"
            ) +
              add_fdr_color_scale("chromVAR FDR") +
              add_rho_size_scale("abs(rho)")

            ggsave(
              filename = file.path(
                cluster_dir,
                paste0("chromvar_motif_mean_profile_lollipop_subset_", subset_name, ".png")
              ),
              plot = p_motif_cor,
              width = 9,
              height = 6.5,
              dpi = 300
            )
          } else {
            append_chromvar_status(
              "chromvar_plot_skipped_", subset_name, ": no motifs had enough finite data for correlation plotting"
            )
          }

          motif_enrichment_df <- data.frame(
            subset = character(),
            motif_id = character(),
            tf_name = character(),
            selected_with_motif = integer(),
            selected_without_motif = integer(),
            background_with_motif = integer(),
            background_without_motif = integer(),
            odds_ratio = numeric(),
            p_value = numeric(),
            fdr = numeric(),
            stringsAsFactors = FALSE
          )

          if (run_direct_motif_enrichment) {
            if (sum(selected_flag) == 0) {
              append_chromvar_status(
                "motif_enrichment_skipped_", subset_name, ": no peaks in this subset after chromVAR filtering"
              )
            } else {
              enrichment_list <- lapply(seq_len(ncol(motif_match_matrix)), function(j) {
                motif_id <- colnames(motif_match_matrix)[j]
                tf_name <- motif_name_map[motif_id]
                if (is.na(tf_name)) tf_name <- motif_id

                motif_present <- motif_match_matrix[, j]
                in_selected_and_motif <- sum(selected_flag & motif_present)
                in_selected_no_motif <- sum(selected_flag & !motif_present)
                in_background_and_motif <- sum(!selected_flag & motif_present)
                in_background_no_motif <- sum(!selected_flag & !motif_present)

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
                  subset = subset_name,
                  motif_id = motif_id,
                  tf_name = tf_name,
                  selected_with_motif = in_selected_and_motif,
                  selected_without_motif = in_selected_no_motif,
                  background_with_motif = in_background_and_motif,
                  background_without_motif = in_background_no_motif,
                  odds_ratio = unname(fisher_res$estimate),
                  p_value = fisher_res$p.value,
                  stringsAsFactors = FALSE
                )
              })

              motif_enrichment_df <- bind_rows(enrichment_list) %>%
                mutate(fdr = p.adjust(p_value, method = "BH")) %>%
                arrange(fdr, desc(selected_with_motif))
            }

            cluster_key <- paste0(
              "cluster_",
              sprintf("%02d", cluster_id_final),
              "_",
              sanitize_for_path(cluster_label_final)
            )
            motif_enrichment_df <- motif_enrichment_df %>%
              mutate(
                cluster_id = cluster_id_final,
                cluster_label = cluster_label_final,
                cluster_key = cluster_key,
                .before = 1
              )

            write.csv(
              motif_enrichment_df,
              file.path(
                cluster_dir,
                paste0("motif_enrichment_peak_subset_", subset_name, ".csv")
              ),
              row.names = FALSE
            )

            subset_peak_df <- peak_subset_df_list[[subset_name]] %>%
              dplyr::select(peak_id, rho, p_value, fdr)
            subset_peak_gene_map <- cluster_peak_map %>%
              filter(peak_id %in% selected_peak_ids)

            motif_peak_gene_list_all <- lapply(seq_len(nrow(motif_enrichment_df)), function(i) {
              motif_id_i <- motif_enrichment_df$motif_id[i]
              motif_col_i <- match(motif_id_i, colnames(motif_match_matrix))

              if (is.na(motif_col_i)) {
                return(NULL)
              }

              motif_peak_ids <- selected_peak_ids[motif_match_matrix[selected_flag, motif_col_i]]
              if (length(motif_peak_ids) == 0) {
                return(NULL)
              }

              motif_peak_gene_i <- subset_peak_gene_map %>%
                filter(peak_id %in% motif_peak_ids) %>%
                left_join(subset_peak_df, by = "peak_id") %>%
                mutate(
                  subset = subset_name,
                  motif_id = motif_id_i,
                  tf_name = motif_enrichment_df$tf_name[i],
                  motif_p_value = motif_enrichment_df$p_value[i],
                  motif_fdr = motif_enrichment_df$fdr[i],
                  .before = 1
                ) %>%
                dplyr::select(
                  subset, motif_id, tf_name, motif_p_value, motif_fdr,
                  peak_id, rho, p_value, fdr, gene_id
                ) %>%
                dplyr::rename(
                  peak_rho = rho,
                  peak_p_value = p_value,
                  peak_fdr = fdr
                ) %>%
                distinct()

              motif_peak_gene_i
            })

            motif_peak_gene_all_df <- bind_rows(motif_peak_gene_list_all)
            if (
              nrow(motif_peak_gene_all_df) == 0 ||
              !all(c("motif_fdr", "motif_id", "peak_id", "gene_id") %in% names(motif_peak_gene_all_df))
            ) {
              motif_peak_gene_all_df <- data.frame(
                subset = character(),
                motif_id = character(),
                tf_name = character(),
                motif_p_value = numeric(),
                motif_fdr = numeric(),
                peak_id = character(),
                peak_rho = numeric(),
                peak_p_value = numeric(),
                peak_fdr = numeric(),
                gene_id = character(),
                stringsAsFactors = FALSE
              )
            } else {
              motif_peak_gene_all_df <- motif_peak_gene_all_df %>%
                arrange(motif_fdr, motif_id, peak_id, gene_id)
            }

            # Per-subset motif_peak_gene_map files are intentionally skipped to reduce redundancy.
            motif_peak_gene_exports[[subset_name]] <- motif_peak_gene_all_df

            if (nrow(motif_enrichment_df) > 0) {
              motif_enrichment_plot_df <- motif_enrichment_df %>%
                mutate(
                  selected_fraction = selected_with_motif / (selected_with_motif + selected_without_motif),
                  display_name = paste0(tf_name, " (", motif_id, ")")
                ) %>%
                slice_head(n = motif_show_n)

              p_motif_enrich <- make_lollipop_plot(
                df = motif_enrichment_plot_df,
                x_col = "selected_fraction",
                y_col = "display_name",
                size_col = "selected_with_motif",
                color_col = "fdr",
                title = paste0(
                  "Motif enrichment in ", peak_subset_title_map[subset_name], ": ",
                  cluster_id_final, " (", cluster_label_final, ")"
                ),
                x_label = "Fraction of selected peaks with motif",
                y_label = "TF Motif"
              ) +
                add_fdr_color_scale("Motif enrichment FDR")

              ggsave(
                filename = file.path(
                  cluster_dir,
                  paste0("motif_enrichment_peak_subset_", subset_name, "_lollipop.png")
                ),
                plot = p_motif_enrich,
                width = 9,
                height = 6.5,
                dpi = 300
              )
            }
          }

          if (run_direct_motif_enrichment) {
            motif_chromvar_joined_df <- full_join(
              motif_enrichment_df,
              motif_cor_df,
              by = c("motif_id", "tf_name"),
              suffix = c("_motif_enrichment", "_chromvar")
            ) %>%
              arrange(fdr_motif_enrichment, desc(abs_rho))

            motif_chromvar_filtered_df <- motif_chromvar_joined_df %>%
              filter(
                !is.na(fdr_motif_enrichment), fdr_motif_enrichment < motif_enrichment_overlap_fdr_cutoff,
                !is.na(fdr_chromvar), fdr_chromvar < chromvar_overlap_fdr_cutoff
              )

            # Explicit overlap view: motifs present in both tests (inner join).
            motif_overlap_all_df <- inner_join(
              motif_enrichment_df %>%
                dplyr::select(motif_id, tf_name, p_value, fdr, odds_ratio),
              motif_cor_df %>%
                dplyr::select(motif_id, tf_name, rho, abs_rho, p_value, fdr, note),
              by = c("motif_id", "tf_name"),
              suffix = c("_motif_enrichment", "_chromvar")
            ) %>%
              mutate(
                motif_pass = !is.na(fdr_motif_enrichment) & fdr_motif_enrichment < motif_enrichment_overlap_fdr_cutoff,
                chromvar_pass = !is.na(fdr_chromvar) & fdr_chromvar < chromvar_overlap_fdr_cutoff,
                overlap_pass = motif_pass & chromvar_pass
              ) %>%
              arrange(desc(overlap_pass), fdr_motif_enrichment, desc(abs_rho))

            motif_overlap_sig_df <- motif_overlap_all_df %>%
              filter(overlap_pass)

            # Legacy per-subset motif overlap and joined files are intentionally skipped.
            write.csv(
              motif_overlap_all_df,
              file.path(
                cluster_dir,
                paste0("motif_step1_chromvar_step2_enrichment_combined_subset_", subset_name, "_all.csv")
              ),
              row.names = FALSE
            )
            write.csv(
              motif_overlap_sig_df,
              file.path(
                cluster_dir,
                paste0("motif_step1_chromvar_step2_enrichment_combined_subset_", subset_name, "_filtered_by_fdr.csv")
              ),
              row.names = FALSE
            )

            append_chromvar_status("motif_overlap_all_", subset_name, ": ", nrow(motif_overlap_all_df))
            append_chromvar_status("motif_overlap_significant_", subset_name, ": ", nrow(motif_overlap_sig_df))

            motif_chromvar_joined_exports[[subset_name]] <- motif_chromvar_joined_df
            motif_chromvar_filtered_exports[[subset_name]] <- motif_chromvar_filtered_df
            motif_overlap_all_exports[[subset_name]] <- motif_overlap_all_df
            motif_overlap_sig_exports[[subset_name]] <- motif_overlap_sig_df
          }
        }

        if (!any_subset_ran) {
          append_chromvar_status("chromvar_skipped: no selected peaks remained in pos/neg after chromVAR peak filtering")
        }

        if (run_direct_motif_enrichment) {
          motif_peak_gene_combined_df <- dplyr::bind_rows(motif_peak_gene_exports)
          if (
            nrow(motif_peak_gene_combined_df) == 0 ||
            !all(c("subset", "motif_fdr", "motif_id", "peak_id", "gene_id") %in% names(motif_peak_gene_combined_df))
          ) {
            motif_peak_gene_combined_df <- data.frame(
              subset = character(),
              motif_id = character(),
              tf_name = character(),
              motif_fdr = numeric(),
              peak_id = character(),
              peak_rho = numeric(),
              peak_p_value = numeric(),
              peak_fdr = numeric(),
              gene_id = character(),
              stringsAsFactors = FALSE
            )
          } else {
            motif_peak_gene_combined_df <- motif_peak_gene_combined_df %>%
              dplyr::arrange(subset, motif_fdr, motif_id, peak_id, gene_id)
          }

          write.csv(
            motif_peak_gene_combined_df,
            file.path(cluster_dir, "motif_peak_gene_map_pos_neg_all_motifs.csv"),
            row.names = FALSE
          )

          motif_chromvar_joined_combined_df <- dplyr::bind_rows(motif_chromvar_joined_exports) %>%
            dplyr::arrange(subset, fdr_motif_enrichment, desc(abs_rho))
          motif_chromvar_filtered_combined_df <- dplyr::bind_rows(motif_chromvar_filtered_exports) %>%
            dplyr::arrange(subset, fdr_motif_enrichment, desc(abs_rho))

          write.csv(
            motif_chromvar_joined_combined_df,
            file.path(cluster_dir, "motif_chromvar_joined_pos_neg_raw.csv"),
            row.names = FALSE
          )
          write.csv(
            motif_chromvar_filtered_combined_df,
            file.path(
              cluster_dir,
              "motif_chromvar_joined_pos_neg_filtered_motifFDR0.1_chromvarFDR0.1.csv"
            ),
            row.names = FALSE
          )

          motif_overlap_all_combined_df <- dplyr::bind_rows(motif_overlap_all_exports, .id = "subset") %>%
            dplyr::arrange(subset, desc(overlap_pass), fdr_motif_enrichment, desc(abs_rho))
          motif_overlap_sig_combined_df <- dplyr::bind_rows(motif_overlap_sig_exports, .id = "subset") %>%
            dplyr::arrange(subset, fdr_motif_enrichment, desc(abs_rho))

          # Explicit step1(step chromVAR) + step2(motif enrichment) combined exports.
          write.csv(
            motif_overlap_all_combined_df,
            file.path(cluster_dir, "motif_step1_chromvar_step2_enrichment_combined_all.csv"),
            row.names = FALSE
          )
          write.csv(
            motif_overlap_sig_combined_df,
            file.path(cluster_dir, "motif_step1_chromvar_step2_enrichment_combined_filtered_by_fdr.csv"),
            row.names = FALSE
          )
        }
      }

      append_chromvar_status("chromvar_completed: TRUE")
    },
    error = function(e) {
      append_chromvar_status("chromvar_error: ", conditionMessage(e))
    }
  )
} else {
  append_chromvar_status("chromvar_skipped: run_chromvar is FALSE")
}

writeLines(chromvar_status_lines, chromvar_status_path)



message("Cluster workflow outputs written to: ", cluster_dir)
message("Selected cluster ID: ", cluster_id_final)
message("Selected cluster label: ", cluster_label_final)
message("Genes in cluster: ", nrow(cluster_matrix))
message("Peaks assigned to cluster genes: ", length(cluster_peak_ids))
message(
  "Peak selection filter: ", peak_direction,
  ", abs(rho) >= ", signif(min_abs_cor, 6),
  " (SD-based; no peak-level significance filter)"
)
message("Correlation threshold mode: ", cor_threshold_mode)
message("Correlation threshold details: ", threshold_info$details)
message(
  "Peak subsets passing filter: pos=",
  nrow(peak_subset_df_list$pos),
  ", neg=",
  nrow(peak_subset_df_list$neg),
  ", both=",
  nrow(peak_subset_df_list$both)
)
message("chromVAR subsets used for deviation analysis: ", paste(chromvar_subset_names_runtime, collapse = ", "))
message(
  "Peaks passing mean-profile correlation threshold for chromVAR: pos=",
  nrow(peak_subset_df_list$pos),
  ", neg=",
  nrow(peak_subset_df_list$neg)
)
