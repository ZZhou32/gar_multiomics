#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(decoupleR)
})

# ----------------------------
# Input / output
# ----------------------------
# Question:
# For each Mfuzz cluster, which GO terms are over-represented
# among the genes in that cluster?

infile <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output/mfuzz_vst_eggnog_combined.csv"

outdir <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/output/decoupleR"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

df <- read_csv(infile, show_col_types = FALSE)

# ----------------------------
# Basic column checks
# ----------------------------

required_cols <- c(
  "final_mapped_gene",
  "Cluster",
  "pref_GOs",
  "gtf_GOs"
)

missing_cols <- setdiff(required_cols, colnames(df))

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns in input file: ",
    paste(missing_cols, collapse = ", ")
  )
}

# ----------------------------
# Use final mapped gene as gene ID
# ----------------------------

gene_cluster <- df %>%
  filter(!is.na(final_mapped_gene), final_mapped_gene != "") %>%
  filter(!is.na(Cluster)) %>%
  distinct(
    gene = final_mapped_gene,
    Cluster
  )

if (nrow(gene_cluster) == 0) {
  stop("gene_cluster is empty. Check final_mapped_gene and Cluster columns.")
}

# Make cluster order numeric if possible
all_clusters <- sort(unique(gene_cluster$Cluster))

message("Number of genes assigned to clusters: ", n_distinct(gene_cluster$gene))
message("Number of clusters: ", length(all_clusters))

cluster_size_table <- gene_cluster %>%
  count(Cluster, name = "n_genes") %>%
  arrange(as.numeric(Cluster))

write_csv(
  cluster_size_table,
  file.path(outdir, "mfuzz_cluster_gene_counts.csv")
)

print(cluster_size_table)

# ----------------------------
# Build GO network from eggNOG / GTF GO columns
# ----------------------------

go_net <- df %>%
  filter(!is.na(final_mapped_gene), final_mapped_gene != "") %>%
  transmute(
    gene = final_mapped_gene,
    GO_raw = paste(pref_GOs, gtf_GOs, sep = ",")
  ) %>%
  separate_rows(GO_raw, sep = "[,;\\s]+") %>%
  mutate(GO_raw = str_trim(GO_raw)) %>%
  filter(str_detect(GO_raw, "^GO:\\d+")) %>%
  distinct(
    source = GO_raw,
    target = gene
  )

if (nrow(go_net) == 0) {
  stop("go_net is empty. Check pref_GOs and gtf_GOs columns.")
}

message("Number of GO-gene edges: ", nrow(go_net))
message("Number of unique GO terms: ", n_distinct(go_net$source))
message("Number of unique GO-annotated genes: ", n_distinct(go_net$target))

go_size_table <- go_net %>%
  count(source, name = "n_targets") %>%
  arrange(desc(n_targets))

write_csv(
  go_size_table,
  file.path(outdir, "GO_term_gene_counts_from_eggnog.csv")
)

message("Top GO terms by number of target genes:")
print(go_size_table, n = 20)

# ----------------------------
# Define ORA universe
# ----------------------------
# Use genes that have cluster assignments.
# decoupleR will only be able to test GO terms whose targets overlap this universe.

all_genes <- sort(unique(gene_cluster$gene))

overlap_genes <- intersect(all_genes, go_net$target)

message("Genes in cluster universe: ", length(all_genes))
message("Cluster genes with GO annotation: ", length(overlap_genes))

if (length(overlap_genes) < 10) {
  warning("Very few cluster genes overlap GO network targets. Results may be weak or empty.")
}

# ----------------------------
# Run decoupleR ORA cluster-by-cluster
# ----------------------------
# This is better than using max_cluster_size for every cluster.
# Each cluster gets n_up = number of genes in that cluster.
# with_ties = FALSE avoids pulling in many zero-valued genes from the binary matrix.

MIN_SIZE <- 5

run_ora_one_cluster <- function(cl) {
  message("Running ORA for Cluster_", cl)

  genes_in_cluster <- gene_cluster %>%
    filter(Cluster == cl) %>%
    pull(gene) %>%
    unique()

  n_cluster_genes <- length(genes_in_cluster)

  if (n_cluster_genes == 0) {
    warning("Cluster ", cl, " has zero genes. Skipping.")
    return(tibble())
  }

  mat_one <- matrix(
    0,
    nrow = length(all_genes),
    ncol = 1,
    dimnames = list(all_genes, paste0("Cluster_", cl))
  )

  mat_one[genes_in_cluster, 1] <- 1

  res <- run_ora(
    mat = mat_one,
    network = go_net,
    .source = "source",
    .target = "target",
    n_up = n_cluster_genes,
    n_bottom = 0,
    minsize = MIN_SIZE,
    with_ties = FALSE
  )

  res %>%
    mutate(
      Cluster = cl,
      n_cluster_genes = n_cluster_genes
    )
}

go_ora_cluster <- map_dfr(
  all_clusters,
  run_ora_one_cluster
)

if (nrow(go_ora_cluster) == 0) {
  stop("ORA returned zero rows. Check GO network overlap and minsize.")
}

# ----------------------------
# Add FDR correction
# ----------------------------

go_ora_cluster <- go_ora_cluster %>%
  group_by(condition) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  ) %>%
  ungroup()

# ----------------------------
# Save full results
# ----------------------------

write_csv(
  go_ora_cluster,
  file.path(outdir, "decoupleR_ORA_GO_by_mfuzz_cluster_long.csv")
)

# ----------------------------
# Top enriched GO terms per cluster
# ----------------------------
# In run_ora(), score is generally -log10(p_value).
# Therefore larger score = stronger enrichment.
# But sorting by p_adj/p_value is more explicit.

top_go_by_cluster <- go_ora_cluster %>%
  group_by(condition) %>%
  arrange(p_adj, p_value, desc(score), .by_group = TRUE) %>%
  slice_head(n = 20) %>%
  ungroup()

write_csv(
  top_go_by_cluster,
  file.path(outdir, "top20_GO_by_mfuzz_cluster_decoupleR_ORA.csv")
)

# Significant terms only
sig_go_by_cluster <- go_ora_cluster %>%
  filter(p_adj < 0.05) %>%
  arrange(condition, p_adj, p_value, desc(score))

write_csv(
  sig_go_by_cluster,
  file.path(outdir, "significant_GO_by_mfuzz_cluster_FDR005_decoupleR_ORA.csv")
)

# ----------------------------
# Save a compact summary
# ----------------------------

summary_by_cluster <- go_ora_cluster %>%
  group_by(condition) %>%
  summarise(
    n_GO_tested = n(),
    n_GO_p_lt_005 = sum(p_value < 0.05, na.rm = TRUE),
    n_GO_FDR_lt_005 = sum(p_adj < 0.05, na.rm = TRUE),
    best_p_value = min(p_value, na.rm = TRUE),
    best_p_adj = min(p_adj, na.rm = TRUE),
    max_score = max(score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(condition)

write_csv(
  summary_by_cluster,
  file.path(outdir, "GO_ORA_summary_by_mfuzz_cluster.csv")
)

message("Done.")
message("Full ORA results: ", file.path(outdir, "decoupleR_ORA_GO_by_mfuzz_cluster_long.csv"))
message("Top 20 per cluster: ", file.path(outdir, "top20_GO_by_mfuzz_cluster_decoupleR_ORA.csv"))
message("Significant FDR < 0.05: ", file.path(outdir, "significant_GO_by_mfuzz_cluster_FDR005_decoupleR_ORA.csv"))
message("Summary: ", file.path(outdir, "GO_ORA_summary_by_mfuzz_cluster.csv"))

top_go_by_cluster