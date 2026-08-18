#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(purrr)
  library(AnnotationDbi)
  library(org.Dr.eg.db)
  library(biomaRt)
})

# Interactive Ensembl -> NCBI mapping toolkit
#
# Primary goal:
# - map Ensembl gene IDs to NCBI symbol + RefSeq
# - apply this iteratively to ortholog pair tables (e.g., columns: gar, oh1, oh2)
#
# Typical interactive usage:
#   source("/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/cross_species/ensembl_to_refseq_mapping.R")
#   cfg <- CONFIG
#   out <- run_annotation_workflow(cfg)
#
# For your current file:
#   cfg <- CONFIG
#   cfg$input_file  <- "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/cross_species/data/pareyetal_entrez.csv"
#   cfg$output_file <- "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/cross_species/data/pareyetal_entrez_annotated.csv"
#   cfg$target_columns <- c("gar", "oh1", "oh2")
#   cfg$column_species <- c(gar = "gar", oh1 = "zebrafish", oh2 = "zebrafish")
#   out <- run_annotation_workflow(cfg)

CONFIG <- list(
  input_file = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/cross_species/data/pareyetal_entrez.csv",
  output_file = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/cross_species/data/pareyetal_entrez_annotated.csv",

  # Columns to annotate iteratively.
  target_columns = c("gar", "oh1", "oh2"),

  # Species mapper for each target column.
  # Supported: "gar", "zebrafish", "medaka"
  column_species = c(
    gar = "gar",
    oh1 = "zebrafish",
    oh2 = "zebrafish"
  ),

  # Gar-specific fallback map (optional but recommended).
  gar_liftover_map = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/cross_species/data/liftover_refseq_by_overlap/lifted.mm0.7.best_map.tsv",

  # For zebrafish mapIds behavior.
  zeb_multi = "first",

  # BioMart datasets
  gar_dataset = "loculatus_gene_ensembl",
  med_dataset = "olatipes_gene_ensembl"
)

#
# Validate required config fields and normalize option values.
# Returns a validated config list.
validate_config <- function(cfg) {
  needed <- c(
    "input_file", "output_file", "target_columns", "column_species",
    "gar_liftover_map", "zeb_multi", "gar_dataset", "med_dataset"
  )
  missing <- setdiff(needed, names(cfg))
  if (length(missing) > 0) {
    stop("Missing CONFIG fields: ", paste(missing, collapse = ", "))
  }

  cfg$zeb_multi <- match.arg(cfg$zeb_multi, c("first", "all"))

  if (!file.exists(cfg$input_file)) {
    stop("Input file not found: ", cfg$input_file)
  }

  if (!all(cfg$target_columns %in% names(cfg$column_species))) {
    stop("Each target column must have a species entry in column_species.")
  }

  cfg
}


#
# Remove trailing RefSeq version suffix, e.g. NM_001234.5 -> NM_001234.
strip_refseq_version <- function(x) {
  str_remove(x, "\\.[0-9]+$")
}

#
# Rank RefSeq accession classes so we can prefer curated transcript types.
# Priority: NM_ > XM_ > XR_ > others.
rank_refseq <- function(x) {
  case_when(
    str_starts(x, "NM_") ~ 1L,
    str_starts(x, "XM_") ~ 2L,
    str_starts(x, "XR_") ~ 3L,
    TRUE ~ 9L
  )
}

#
# Normalize an Ensembl ID vector: character conversion, trim, empty -> NA.
clean_ensembl_ids <- function(x) {
  out <- as.character(x)
  out <- trimws(out)
  out[out == ""] <- NA_character_
  out
}

#
# Read a table from TSV/TXT or CSV based on file extension.
# Returns a data.frame.
read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) {
    return(utils::read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE))
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

#
# Write a table as TSV/TXT or CSV based on output extension.
write_table_auto <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) {
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
  } else {
    utils::write.csv(df, path, row.names = FALSE, quote = TRUE)
  }
}

#
# Build fallback mapping for gar from liftover output.
# Returns one best row per Ensembl ID with symbol/refseq from overlap evidence.
build_gar_liftover_fallback <- function(liftover_map_tsv) {
  if (!file.exists(liftover_map_tsv)) {
    return(tibble(
      ensembl_gene_id = character(),
      liftover_symbol = character(),
      liftover_refseq = character()
    ))
  }

  utils::read.delim(
    liftover_map_tsv,
    sep = "\t",
    header = FALSE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    col.names = c("key", "refseq_tx")
  ) %>%
    separate(
      key,
      into = c("chr", "start", "end", "enslocg", "symbol", "strand"),
      sep = "\\s+",
      remove = TRUE,
      extra = "drop",
      fill = "right"
    ) %>%
    mutate(
      liftover_refseq = strip_refseq_version(refseq_tx),
      rank = rank_refseq(liftover_refseq)
    ) %>%
    filter(!is.na(enslocg), enslocg != "", !is.na(liftover_refseq), liftover_refseq != "") %>%
    arrange(enslocg, rank) %>%
    distinct(enslocg, .keep_all = TRUE) %>%
    transmute(
      ensembl_gene_id = enslocg,
      liftover_symbol = na_if(symbol, ""),
      liftover_refseq
    )
}

#
# Map gar Ensembl gene IDs to NCBI symbol + RefSeq using BioMart,
# then fill missing values using the liftover fallback map.
map_gar_ids <- function(ids, cfg) {
  ids <- unique(clean_ensembl_ids(ids))
  ids <- ids[!is.na(ids)]
  if (length(ids) == 0) {
    return(tibble(ensembl_gene_id = character(), ncbi_symbol = character(), refseq = character()))
  }

  mart <- useEnsembl(biomart = "genes", dataset = cfg$gar_dataset)
  bm <- getBM(
    attributes = c("ensembl_gene_id", "external_gene_name", "refseq_mrna_predicted"),
    filters = "ensembl_gene_id",
    values = ids,
    mart = mart
  )

  bm_clean <- bm %>%
    transmute(
      ensembl_gene_id = ensembl_gene_id,
      ncbi_symbol = na_if(external_gene_name, ""),
      refseq = strip_refseq_version(refseq_mrna_predicted),
      rank = rank_refseq(refseq)
    ) %>%
    arrange(ensembl_gene_id, rank) %>%
    group_by(ensembl_gene_id) %>%
    summarise(
      ncbi_symbol = dplyr::first(na.omit(ncbi_symbol)),
      refseq = dplyr::first(na.omit(refseq)),
      .groups = "drop"
    )

  liftover <- build_gar_liftover_fallback(cfg$gar_liftover_map)

  tibble(ensembl_gene_id = ids) %>%
    left_join(bm_clean, by = "ensembl_gene_id") %>%
    left_join(liftover, by = "ensembl_gene_id") %>%
    transmute(
      ensembl_gene_id,
      ncbi_symbol = coalesce(ncbi_symbol, liftover_symbol),
      refseq = coalesce(refseq, liftover_refseq)
    )
}

#
# Map zebrafish Ensembl IDs to NCBI symbol + RefSeq via org.Dr.eg.db.
# If zeb_multi == "all", multiple hits are collapsed with ";".
map_zeb_ids <- function(ids, cfg) {
  ids <- unique(clean_ensembl_ids(ids))
  ids <- ids[!is.na(ids)]
  if (length(ids) == 0) {
    return(tibble(ensembl_gene_id = character(), ncbi_symbol = character(), refseq = character()))
  }

  if (cfg$zeb_multi == "first") {
    sym <- mapIds(org.Dr.eg.db, keys = ids, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
    ref <- mapIds(org.Dr.eg.db, keys = ids, column = "REFSEQ", keytype = "ENSEMBL", multiVals = "first")

    return(
      tibble(
        ensembl_gene_id = ids,
        ncbi_symbol = unname(sym[ids]),
        refseq = strip_refseq_version(unname(ref[ids]))
      )
    )
  }

  # multi == "all": collapse to ';' to keep one row per input ID.
  sym <- mapIds(org.Dr.eg.db, keys = ids, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "list")
  ref <- mapIds(org.Dr.eg.db, keys = ids, column = "REFSEQ", keytype = "ENSEMBL", multiVals = "list")

  collapse_vals <- function(v) {
    v <- unique(as.character(v))
    v <- v[!is.na(v) & v != ""]
    if (length(v) == 0) return(NA_character_)
    paste(v, collapse = ";")
  }

  tibble(
    ensembl_gene_id = ids,
    ncbi_symbol = vapply(sym[ids], collapse_vals, character(1)),
    refseq = vapply(ref[ids], function(x) collapse_vals(strip_refseq_version(x)), character(1))
  )
}

#
# Map medaka Ensembl IDs to NCBI symbol + RefSeq via BioMart.
map_med_ids <- function(ids, cfg) {
  ids <- unique(clean_ensembl_ids(ids))
  ids <- ids[!is.na(ids)]
  if (length(ids) == 0) {
    return(tibble(ensembl_gene_id = character(), ncbi_symbol = character(), refseq = character()))
  }

  mart <- useEnsembl(biomart = "genes", dataset = cfg$med_dataset)
  bm <- getBM(
    attributes = c("ensembl_gene_id", "external_gene_name", "refseq_mrna_predicted"),
    filters = "ensembl_gene_id",
    values = ids,
    mart = mart
  )

  bm %>%
    transmute(
      ensembl_gene_id = ensembl_gene_id,
      ncbi_symbol = na_if(external_gene_name, ""),
      refseq = strip_refseq_version(refseq_mrna_predicted),
      rank = rank_refseq(refseq)
    ) %>%
    arrange(ensembl_gene_id, rank) %>%
    group_by(ensembl_gene_id) %>%
    summarise(
      ncbi_symbol = dplyr::first(na.omit(ncbi_symbol)),
      refseq = dplyr::first(na.omit(refseq)),
      .groups = "drop"
    ) %>%
    right_join(tibble(ensembl_gene_id = ids), by = "ensembl_gene_id") %>%
    select(ensembl_gene_id, ncbi_symbol, refseq)
}

#
# Species-dispatch wrapper for Ensembl -> (symbol, refseq) mapping.
# Supported species labels include gar / zebrafish / medaka aliases.
map_ensembl_ids <- function(ids, species, cfg = CONFIG) {
  species <- tolower(species)
  if (species %in% c("gar", "spotted_gar", "loculatus")) {
    return(map_gar_ids(ids, cfg))
  }
  if (species %in% c("zeb", "zebrafish", "dre")) {
    return(map_zeb_ids(ids, cfg))
  }
  if (species %in% c("med", "medaka", "olatipes")) {
    return(map_med_ids(ids, cfg))
  }
  stop("Unsupported species mapper: ", species)
}

#
# Annotate one Ensembl-ID column in a table.
# Adds two columns: <column>_ncbi_symbol and <column>_refseq.
annotate_column <- function(df, column, species, cfg = CONFIG) {
  if (!column %in% colnames(df)) {
    stop("Column not found in data: ", column)
  }

  map_tbl <- map_ensembl_ids(df[[column]], species = species, cfg = cfg)

  out <- df %>%
    mutate(`__join_id__` = as.character(.data[[column]])) %>%
    left_join(map_tbl, by = c("__join_id__" = "ensembl_gene_id"))

  out[[paste0(column, "_ncbi_symbol")]] <- out$ncbi_symbol
  out[[paste0(column, "_refseq")]] <- out$refseq
  out <- out %>% select(-`__join_id__`, -ncbi_symbol, -refseq)

  out
}

#
# Iteratively annotate multiple ortholog columns (e.g., gar, oh1, oh2),
# using a per-column species mapping.
annotate_ortholog_pairs <- function(df,
                                    target_columns,
                                    column_species,
                                    cfg = CONFIG) {
  out <- df
  for (col in target_columns) {
    sp <- unname(column_species[[col]])
    message("[INFO] Annotating column '", col, "' as species '", sp, "'...")
    out <- annotate_column(out, column = col, species = sp, cfg = cfg)
  }
  out
}

#
# End-to-end workflow:
# 1) validate config
# 2) read input table
# 3) annotate target columns
# 4) write output table
# Returns input/annotated tables invisibly.
run_annotation_workflow <- function(cfg = CONFIG) {
  cfg <- validate_config(cfg)

  df <- read_table_auto(cfg$input_file)
  missing_cols <- setdiff(cfg$target_columns, colnames(df))
  if (length(missing_cols) > 0) {
    stop("Missing target columns in input file: ", paste(missing_cols, collapse = ", "))
  }

  annotated <- annotate_ortholog_pairs(
    df = df,
    target_columns = cfg$target_columns,
    column_species = cfg$column_species,
    cfg = cfg
  )

  write_table_auto(annotated, cfg$output_file)
  message("[DONE] Wrote: ", cfg$output_file)

  invisible(list(
    input = df,
    annotated = annotated,
    output_file = cfg$output_file
  ))
}

if (interactive()) {
  message("Loaded interactive mapping toolkit.")
  message("Edit CONFIG, then run: run_annotation_workflow(CONFIG)")
}

# -------------------------------------------------------------------
# INTERACTIVE LINE-BY-LINE WORKFLOW (copy/run these one by one)
# -------------------------------------------------------------------
cfg <- validate_config(CONFIG)
df <- read_table_auto(cfg$input_file)
annotated <- annotate_ortholog_pairs(
  df = df,
  target_columns = cfg$target_columns,
  column_species = cfg$column_species,
  cfg = cfg
)
write_table_auto(annotated, cfg$output_file)

Optional quick checks:
head(annotated[, c("gar", "gar_ncbi_symbol", "gar_refseq",
                   "oh1", "oh1_ncbi_symbol", "oh1_refseq",
                   "oh2", "oh2_ncbi_symbol", "oh2_refseq")])
