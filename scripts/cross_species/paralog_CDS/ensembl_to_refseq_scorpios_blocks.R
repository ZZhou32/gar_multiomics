#!/usr/bin/env Rscript

# Convert Ensembl gene IDs in SCORPIOS block files to RefSeq IDs.
# This script is intentionally written in a simple top-to-bottom style so it
# can be run line by line in an interactive R terminal.

# -------------------- Step 1: Load packages --------------------
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(stringr))

ok_biomart <- tryCatch({
  suppressPackageStartupMessages(library(biomaRt))
  TRUE
}, error = function(e) {
  message("[ERROR] Failed to load biomaRt: ", conditionMessage(e))
  message("[HINT] Try in R:")
  message("       install.packages(\"XML\", repos = \"https://cloud.r-project.org\")")
  message("       if (!requireNamespace(\"BiocManager\", quietly = TRUE)) install.packages(\"BiocManager\")")
  message("       BiocManager::install(\"biomaRt\", ask = FALSE, update = FALSE)")
  FALSE
})
if (!ok_biomart) stop("Missing/failed dependency: biomaRt")

# -------------------- Step 2: Input/output paths --------------------
DEFAULT_INPUT <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/paralog_CDS/input/medaka_scorpios_blocks.csv"
DEFAULT_OUTPUT <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/paralog_CDS/input/medaka_scorpios_blocks_refseq.csv"
FALLBACK_REFSEQ <- "refseq_annotation_not_found"
# Pin to an Ensembl archive release for reproducible/stable queries.
# Set to NA_integer_ to use the current Ensembl site instead.
ENSEMBL_ARCHIVE_VERSION <- 112L

args <- commandArgs(trailingOnly = TRUE)
input_csv <- if (length(args) >= 1) args[[1]] else DEFAULT_INPUT
output_csv <- if (length(args) >= 2) args[[2]] else DEFAULT_OUTPUT

# For interactive use, you can also set these directly, e.g.
# input_csv <- "path/to/input.csv"
# output_csv <- "path/to/output.csv"

# -------------------- Step 3: Read input --------------------
if (!file.exists(input_csv)) {
  stop("Input file not found: ", input_csv)
}
df <- read.csv(input_csv, stringsAsFactors = FALSE, check.names = FALSE)

# -------------------- Step 4: Small helpers --------------------
clean_ensembl_ids <- function(x) {
  out <- as.character(x)
  out <- trimws(out)
  out[out == ""] <- NA_character_
  out
}

strip_refseq_version <- function(x) {
  str_remove(x, "\\.[0-9]+$")
}

rank_refseq <- function(x) {
  case_when(
    str_starts(x, "NM_") ~ 1L,
    str_starts(x, "XM_") ~ 2L,
    str_starts(x, "XR_") ~ 3L,
    TRUE ~ 9L
  )
}

map_with_biomart <- function(ids, dataset) {
  ids <- unique(clean_ensembl_ids(ids))
  ids <- ids[!is.na(ids)]
  if (length(ids) == 0) {
    return(tibble(ensembl_gene_id = character(), refseq = character()))
  }

  if (is.na(ENSEMBL_ARCHIVE_VERSION)) {
    mart <- useEnsembl(biomart = "genes", dataset = dataset)
  } else {
    mart <- useEnsembl(
      biomart = "genes",
      dataset = dataset,
      version = ENSEMBL_ARCHIVE_VERSION
    )
  }
  bm <- getBM(
    attributes = c("ensembl_gene_id", "refseq_mrna", "refseq_mrna_predicted"),
    filters = "ensembl_gene_id",
    values = ids,
    mart = mart
  )

  bm_long <- bind_rows(
    bm %>% transmute(ensembl_gene_id, refseq_raw = refseq_mrna),
    bm %>% transmute(ensembl_gene_id, refseq_raw = refseq_mrna_predicted)
  )

  mapped <- bm_long %>%
    transmute(
      ensembl_gene_id,
      refseq = strip_refseq_version(refseq_raw),
      rank = rank_refseq(refseq)
    ) %>%
    filter(!is.na(refseq), refseq != "") %>%
    arrange(ensembl_gene_id, rank) %>%
    group_by(ensembl_gene_id) %>%
    summarise(refseq = dplyr::first(refseq), .groups = "drop")

  tibble(ensembl_gene_id = ids) %>%
    left_join(mapped, by = "ensembl_gene_id")
}

replace_gene_column <- function(df, col_name, dataset) {
  original_ids <- clean_ensembl_ids(df[[col_name]])
  map_tbl <- map_with_biomart(original_ids, dataset = dataset)

  out <- df %>%
    mutate(`__gene_id__` = original_ids) %>%
    left_join(map_tbl, by = c("__gene_id__" = "ensembl_gene_id"))

  out[[col_name]] <- ifelse(
    is.na(out$refseq) | out$refseq == "",
    FALLBACK_REFSEQ,
    out$refseq
  )

  out %>% select(-`__gene_id__`, -refseq)
}

# -------------------- Step 5: Convert supported columns --------------------
species_to_dataset <- c(
  "Medaka gene name" = "olatipes_gene_ensembl",
  "Zebrafish gene name" = "drerio_gene_ensembl"
)
cols_present <- intersect(names(species_to_dataset), colnames(df))

if (length(cols_present) == 0) {
  stop(
    "No supported gene-name column found. Expected one of: ",
    paste(names(species_to_dataset), collapse = ", ")
  )
}

out <- df
for (col_name in cols_present) {
  message("[INFO] Converting column '", col_name, "'...")
  out <- replace_gene_column(
    df = out,
    col_name = col_name,
    dataset = species_to_dataset[[col_name]]
  )
}

# -------------------- Step 6: Write output --------------------
dir.create(dirname(output_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(out, output_csv, row.names = FALSE, quote = TRUE)
message("[DONE] Wrote output: ", output_csv)
