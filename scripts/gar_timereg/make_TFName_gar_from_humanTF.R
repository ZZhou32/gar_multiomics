#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

# ----------------------------
# Input / output
# ----------------------------
human_tf_file <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/PECA-master/Data/TFName_human.txt"

gar_expr_csv <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/input/filtered_TPM.csv"

out_tf_file <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/PECA-master/Data/input/TFName_gar.txt"

out_match_table <- sub("\\.txt$", ".matched_table.tsv", out_tf_file)

# ----------------------------
# Helper functions
# ----------------------------
clean_name <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_to_lower()
}

remove_final_ab_for_matching <- function(x) {
  x <- clean_name(x)

  ifelse(
    str_detect(x, "[ab]$") & nchar(x) > 1,
    str_sub(x, 1, nchar(x) - 1),
    x
  )
}

# ----------------------------
# Read human TF names
# ----------------------------
human_tf <- read_lines(human_tf_file) %>%
  str_trim() %>%
  .[. != ""] %>%
  .[!str_starts(., "#")] %>%
  str_split_fixed("\\s+", 2) %>%
  .[, 1] %>%
  clean_name() %>%
  unique()

message("[INFO] Human TF names: ", length(human_tf))

# ----------------------------
# Read GAR gene_id
# ----------------------------
# Note: The CSV file has no header row - gene names are in the first column
gar_df <- read_csv(gar_expr_csv, col_names = FALSE, show_col_types = FALSE)

# Extract the first column as gene_id
gar_df <- gar_df %>%
  rename(gene_id = X1) %>%
  select(gene_id)  # Keep only gene_id column for TF matching

if (!"gene_id" %in% colnames(gar_df)) {
  stop("No gene_id column found in: ", gar_expr_csv)
}

gar_genes <- gar_df %>%
  filter(!is.na(gene_id)) %>%
  mutate(
    gene_id_original = str_trim(as.character(gene_id)),
    gar_lower = clean_name(gene_id_original),
    gar_ab_removed_for_match = remove_final_ab_for_matching(gar_lower)
  ) %>%
  filter(gene_id_original != "") %>%
  distinct(gene_id_original, .keep_all = TRUE)

message("[INFO] GAR genes: ", nrow(gar_genes))

# ----------------------------
# Match to human TFs
# ----------------------------
match_df <- gar_genes %>%
  mutate(
    exact_match = gar_lower %in% human_tf,

    ab_removed_match = gar_ab_removed_for_match %in% human_tf &
      gar_ab_removed_for_match != gar_lower,

    matched_human_tf = case_when(
      exact_match ~ gar_lower,
      !exact_match & ab_removed_match ~ gar_ab_removed_for_match,
      TRUE ~ NA_character_
    ),

    match_type = case_when(
      exact_match ~ "exact_lowercase_match",
      !exact_match & ab_removed_match ~ "a_or_b_removed_for_matching_only",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(matched_human_tf)) %>%
  select(
    gene_id_original,
    gar_lower,
    gar_ab_removed_for_match,
    matched_human_tf,
    match_type
  )

if (nrow(match_df) == 0) {
  stop("No GAR genes matched the human TF list.")
}

# ----------------------------
# IMPORTANT:
# Write ONLY the original GAR gene_id to TFName_gar.txt
# ----------------------------
write_lines(
  match_df$gene_id_original,
  out_tf_file
)

# Write diagnostic table showing how matching happened
write_tsv(match_df, out_match_table)

message("[DONE] Wrote original GAR gene IDs to: ", out_tf_file)
message("[DONE] Number of GAR TFs: ", nrow(match_df))
message("[DONE] Wrote diagnostic match table to: ", out_match_table)

message("")
message("[INFO] Match type counts:")
print(table(match_df$match_type))

message("")
message("[PREVIEW]")
print(head(match_df, 30), n = 30)

