
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# -----------------------------
# User settings for RStudio
# -----------------------------
gene_query <- "tbx18"
project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

gar_tpm_input <- file.path(project_root, "GAR_RNA_analysis", "data", "gar_stage_gene_TPM.csv") # nolint
zeb_tpm_input <- file.path(project_root, "GAR_RNA_analysis", "data", "zebrafish_stage_transcript_TPM.tsv")
out_plot <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Zebrafish_comparison/orthologous",
  "output",
  paste0(gsub("[^A-Za-z0-9_.-]", "_", gene_query), "_gar_zeb_zscore_tpm.png")
)

# -----------------------------
# Small helper functions
# -----------------------------
strip_version <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

strip_rna_prefix <- function(x) {
  sub("^rna-", "", x, ignore.case = TRUE)
}

clean_identifier <- function(x) {
  x <- trimws(as.character(x))
  strip_rna_prefix(x)
}

normalize_refseq <- function(x) {
  strip_version(clean_identifier(x))
}

read_delim_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
}

read_tx2gene <- function(path, tx_col, gene_col) {
  df <- read_delim_auto(path)
  names(df) <- trimws(names(df))

  keep <- c(tx_col, gene_col)
  if (!all(keep %in% names(df))) {
    stop(sprintf("Missing required columns in %s. Needed: %s", path, paste(keep, collapse = ", ")))
  }

  out <- df %>%
    select(all_of(keep)) %>%
    rename(transcript = all_of(tx_col), gene = all_of(gene_col)) %>%
    filter(!is.na(transcript), !is.na(gene), transcript != "", gene != "") %>%
    distinct()

  out$transcript_clean <- clean_identifier(out$transcript)
  out$transcript_refseq <- normalize_refseq(out$transcript)
  out$gene_clean <- trimws(as.character(out$gene))
  out
}

read_tpm_matrix <- function(path) {
  df <- read_delim_auto(path)

  if (ncol(df) < 2) {
    stop(sprintf("TPM file %s must have an ID column and >=1 TPM columns.", path))
  }

  preferred_id_cols <- c("refseq", "transcript_id", "transcript", "TXNAME", "Name", "gene_id", "GENEID", "Gene")
  id_candidates <- preferred_id_cols[preferred_id_cols %in% names(df)]
  id_col <- if (length(id_candidates) > 0) id_candidates[1] else names(df)[1]

  tpm_cols <- names(df)[sapply(df, is.numeric)]
  tpm_cols <- setdiff(tpm_cols, c(id_col))

  if (length(tpm_cols) == 0) {
    stop(sprintf("No numeric TPM columns found in %s.", path))
  }

  list(df = df, id_col = id_col, tpm_cols = tpm_cols)
}

map_transcript_to_gene <- function(transcripts, tx2gene_df) {
  t_clean <- clean_identifier(transcripts)
  t_refseq <- normalize_refseq(transcripts)

  mapped <- rep(NA_character_, length(t_clean))

  idx_clean <- match(t_clean, tx2gene_df$transcript_clean)
  mapped <- tx2gene_df$gene[idx_clean]

  miss <- is.na(mapped)
  if (any(miss)) {
    idx_refseq <- match(t_refseq[miss], tx2gene_df$transcript_refseq)
    mapped[miss] <- tx2gene_df$gene[idx_refseq]
  }

  mapped
}

normalize_stage_name <- function(stage, species_label) {
  stage <- trimws(as.character(stage))

  if (identical(species_label, "Zebrafish")) {
    stage <- sub("^zebrafish_", "", stage)
    stage <- sub("_quant_TPM$", "", stage)
  }

  if (identical(species_label, "Gar")) {
    stage <- dplyr::recode(
      stage,
      "st_25_25" = "st_25_26",
      "st_29_29" = "st_28_29",
      .default = stage
    )
  }

  stage
}

stage_order_for_species <- function(species_label) {
  if (identical(species_label, "Zebrafish")) {
    return(c(
      "64-cell", "Shield", "75-epiboly", "5-9-somites",
      "14-19-somites", "20-25-somites", "Prim-5", "Prim-15",
      "Prim-25", "Long-pec", "Protruding-mouth"
    ))
  }

  if (identical(species_label, "Gar")) {
    return(c(
      "st_21_22", "st_22_23", "st_24_25", "st_25_26", "st_27_28",
      "st_28_29", "st_30_31", "st_31_32", "st_32_33", "st_33_34"
    ))
  }

  NULL
}

rename_stage_columns <- function(df, species_label, id_cols = c("gene_symbol")) {
  old_names <- names(df)
  new_names <- old_names
  non_id <- !(old_names %in% id_cols)
  new_names[non_id] <- vapply(old_names[non_id], normalize_stage_name, character(1), species_label = species_label)
  names(df) <- new_names
  df
}

aggregate_to_symbol_tpm <- function(tpm_df, id_col, tpm_cols, tx2gene_df, species_label) {
  ids <- as.character(tpm_df[[id_col]])
  ids_clean <- clean_identifier(ids)

  mapped_by_tx <- map_transcript_to_gene(ids, tx2gene_df)

  gene_idx <- match(ids_clean, tx2gene_df$gene_clean)
  mapped_by_gene <- tx2gene_df$gene[gene_idx]

  use_tx_mapping <- sum(!is.na(mapped_by_tx)) >= sum(!is.na(mapped_by_gene))

  if (use_tx_mapping) {
    tpm_df$gene_symbol <- mapped_by_tx
  } else {
    tpm_df$gene_symbol <- mapped_by_gene
  }

  out <- tpm_df %>%
    filter(!is.na(gene_symbol), gene_symbol != "") %>%
    group_by(gene_symbol) %>%
    summarise(across(all_of(tpm_cols), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

  rename_stage_columns(out, species_label = species_label)
}

read_mfuzz_long <- function(path, species_label) {
  df <- read_delim_auto(path)

  if (!("Gene" %in% names(df))) {
    stop(sprintf("mfuzz file %s must contain a 'Gene' column.", path))
  }

  meta_cols <- c("", "X", "...1", "Gene", "Cluster", "Label", "cor_to_center")
  z_cols <- setdiff(names(df)[sapply(df, is.numeric)], c("Cluster", "cor_to_center"))
  z_cols <- setdiff(z_cols, meta_cols)

  if (length(z_cols) == 0) {
    stop(sprintf("No z-score stage columns found in %s.", path))
  }

  stage_order <- stage_order_for_species(species_label)

  df %>%
    select(Gene, all_of(z_cols)) %>%
    distinct() %>%
    pivot_longer(cols = all_of(z_cols), names_to = "stage", values_to = "value") %>%
    mutate(
      stage = normalize_stage_name(stage, species_label),
      stage = factor(stage, levels = stage_order),
      species = species_label,
      metric = "zscore"
    )
}

read_tpm_long <- function(symbol_tpm_df, species_label) {
  tpm_cols <- setdiff(names(symbol_tpm_df), "gene_symbol")
  stage_order <- stage_order_for_species(species_label)

  symbol_tpm_df %>%
    pivot_longer(cols = all_of(tpm_cols), names_to = "stage", values_to = "value") %>%
    rename(Gene = gene_symbol) %>%
    mutate(
      stage = normalize_stage_name(stage, species_label),
      stage = factor(stage, levels = stage_order),
      species = species_label,
      metric = "TPM"
    )
}

resolve_ortholog_pair <- function(query, orth_df, gar_genes, zeb_genes) {
  q <- trimws(query)

  candidate <- orth_df %>%
    filter(
      gar_gene == q |
      zeb_gene == q |
      gar_refseq == q |
      zeb_refseq == q
    ) %>%
    filter(!is.na(gar_gene), !is.na(zeb_gene), gar_gene != "", zeb_gene != "") %>%
    distinct(gar_gene, zeb_gene, .keep_all = TRUE)

  if (nrow(candidate) == 0) {
    stop(sprintf("No ortholog pair found for query '%s'.", q))
  }

  candidate <- candidate %>%
    mutate(
      gar_in_data = gar_gene %in% gar_genes,
      zeb_in_data = zeb_gene %in% zeb_genes,
      score = as.integer(gar_in_data) + as.integer(zeb_in_data)
    ) %>%
    arrange(desc(score))

  best <- candidate[1, , drop = FALSE]

  if (!(best$gar_in_data && best$zeb_in_data)) {
    stop(sprintf(
      "Matched pair Gar=%s / Zebrafish=%s but one is missing in data tables.",
      best$gar_gene, best$zeb_gene
    ))
  }

  list(gar_gene = best$gar_gene, zeb_gene = best$zeb_gene)
}

plot_gene_profiles <- function(query, pair, gar_mfuzz_long, zeb_mfuzz_long, gar_tpm_long, zeb_tpm_long) {
  z_sub <- bind_rows(
    gar_mfuzz_long %>% filter(Gene == pair$gar_gene),
    zeb_mfuzz_long %>% filter(Gene == pair$zeb_gene)
  )

  tpm_sub <- bind_rows(
    gar_tpm_long %>% filter(Gene == pair$gar_gene),
    zeb_tpm_long %>% filter(Gene == pair$zeb_gene)
  )

  if (nrow(z_sub) == 0) {
    stop("No z-score data found for selected ortholog pair.")
  }
  if (nrow(tpm_sub) == 0) {
    stop("No TPM data found for selected ortholog pair.")
  }

  # Plot z-scores with fixed limits
  p_z <- ggplot(z_sub, aes(x = stage, y = value, group = 1, color = species)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.7) +
    facet_wrap(~ species, scales = "free") +
    coord_cartesian(ylim = c(-2, 2)) +
    labs(
      title = paste0("Gar vs Zebrafish: ", query),
      subtitle = paste0("Gar gene: ", pair$gar_gene, " | Zebrafish gene: ", pair$zeb_gene),
      x = "Stage",
      y = "Z-score"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none",
      strip.background = element_rect(fill = "grey95")
    )

  # Plot TPM with free limits
  p_tpm <- ggplot(tpm_sub, aes(x = stage, y = value, group = 1, color = species)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.7) +
    facet_wrap(~ species, scales = "free_x") +
    labs(
      x = "Stage",
      y = "TPM"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none",
      strip.background = element_rect(fill = "grey95")
    )

  # Combine plots vertically
  p_z / p_tpm
}

# -----------------------------
# Input files
# -----------------------------
gar_tx2gene_path <- file.path(project_root, "GAR_genome_files", "gar_tx2gene.csv")
zeb_tx2gene_path <- file.path(project_root, "GAR_genome_files", "zebrafish_tx2gene.csv")
gar_mfuzz_path <- file.path(project_root, "GAR_RNA_analysis", "data", "gar_mfuzz_gene_clusters.csv")
zeb_mfuzz_path <- file.path(project_root, "GAR_RNA_analysis", "data", "zebrafish_mfuzz_gene_clusters.csv")
orth_path <- file.path(project_root, "GAR_Zebrafish_comparison", "homologous", "data", "gar_zeb_ortho_refseq_inTPM.tsv")

required_paths <- c(
  gar_tx2gene_path,
  zeb_tx2gene_path,
  gar_mfuzz_path,
  zeb_mfuzz_path,
  orth_path,
  gar_tpm_input,
  zeb_tpm_input
)

missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths) > 0) {
  stop(sprintf("Missing file(s): %s", paste(missing_paths, collapse = "; ")))
}

# -----------------------------
# Read mapping tables
# -----------------------------
gar_tx2gene <- read_tx2gene(gar_tx2gene_path, tx_col = "transcript_id", gene_col = "gene_id")
zeb_tx2gene <- read_tx2gene(zeb_tx2gene_path, tx_col = "TXNAME", gene_col = "GENEID")

# -----------------------------
# Read and aggregate TPM tables
# -----------------------------
gar_tpm_info <- read_tpm_matrix(gar_tpm_input)

zeb_tpm_info <- read_tpm_matrix(zeb_tpm_input)

gar_symbol_tpm <- aggregate_to_symbol_tpm(
  tpm_df = gar_tpm_info$df,
  id_col = gar_tpm_info$id_col,
  tpm_cols = gar_tpm_info$tpm_cols,
  tx2gene_df = gar_tx2gene,
  species_label = "Gar"
)

zeb_symbol_tpm <- aggregate_to_symbol_tpm(
  tpm_df = zeb_tpm_info$df,
  id_col = zeb_tpm_info$id_col,
  tpm_cols = zeb_tpm_info$tpm_cols,
  tx2gene_df = zeb_tx2gene,
  species_label = "Zebrafish"
)

write.csv(
  gar_symbol_tpm,
  file.path(project_root, "GAR_RNA_analysis", "output", "gar_symbol_stage_TPM.csv"),
  row.names = FALSE
)

write.csv(
  zeb_symbol_tpm,
  file.path(project_root, "GAR_RNA_analysis", "output", "zebrafish_symbol_stage_TPM.csv"),
  row.names = FALSE
)

# -----------------------------
# Read ortholog table
# -----------------------------
orth <- read.delim(orth_path, stringsAsFactors = FALSE, check.names = FALSE)
names(orth) <- trimws(names(orth))

if (!("gar_refseq" %in% names(orth)) || !("Zebrafish_symbol" %in% names(orth))) {
  stop("Ortholog file must contain columns 'gar_refseq' and 'Zebrafish_symbol'.")
}

orth <- orth %>%
  mutate(
    gar_refseq = as.character(gar_refseq),
    zeb_refseq = as.character(Zebrafish_symbol),
    gar_gene = map_transcript_to_gene(gar_refseq, gar_tx2gene),
    zeb_gene = map_transcript_to_gene(zeb_refseq, zeb_tx2gene)
  )

# -----------------------------
# Convert to long format
# -----------------------------
gar_mfuzz_long <- read_mfuzz_long(gar_mfuzz_path, "Gar")
zeb_mfuzz_long <- read_mfuzz_long(zeb_mfuzz_path, "Zebrafish")
gar_tpm_long <- read_tpm_long(gar_symbol_tpm, "Gar")
zeb_tpm_long <- read_tpm_long(zeb_symbol_tpm, "Zebrafish")

# -----------------------------
# Find ortholog pair for the query
# -----------------------------
pair <- resolve_ortholog_pair(
  query = gene_query,
  orth_df = orth,
  gar_genes = unique(c(gar_mfuzz_long$Gene, gar_tpm_long$Gene)),
  zeb_genes = unique(c(zeb_mfuzz_long$Gene, zeb_tpm_long$Gene))
)



pair

# -----------------------------
# Build and show plot
# -----------------------------
p <- plot_gene_profiles(
  query = gene_query,
  pair = pair,
  gar_mfuzz_long = gar_mfuzz_long,
  zeb_mfuzz_long = zeb_mfuzz_long,
  gar_tpm_long = gar_tpm_long,
  zeb_tpm_long = zeb_tpm_long
)

print(p)
ggsave(out_plot, p, width = 14, height = 7, dpi = 300)

message(sprintf("Wrote: %s", file.path(project_root, "GAR_RNA_analysis", "data", "gar_symbol_stage_TPM.csv")))
message(sprintf("Wrote: %s", file.path(project_root, "GAR_RNA_analysis", "data", "zebrafish_symbol_stage_TPM.csv")))
message(sprintf("Wrote: %s", out_plot))
message(sprintf("Plotted Gar=%s and Zebrafish=%s", pair$gar_gene, pair$zeb_gene))


