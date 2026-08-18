library(tidyverse)

# ============================================================
# 0) File paths
# ============================================================

ANNOTATION <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output/gar_eggnog.annotations.clean.tsv"

GTF <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_genome_files/GCF_040954835.1_fLepOcu1.hap2_genomic.gtf"

MFUZZ <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_mfuzz_gene_clusters_24.csv"

VST <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_replicate_gene_VST.csv"

OUTDIR <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output"

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)


# ============================================================
# 1) Helper functions
# ============================================================

clean_id <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_remove("^lcl\\|") %>%
    str_remove("^gnl\\|[^|]+\\|") %>%
    str_remove("\\s.*$") %>%
    str_remove("\\.[0-9]+$") %>%   # remove version suffix, e.g. XP_123.1 -> XP_123
    str_to_lower()
}

extract_gtf_attr <- function(x, key) {
  str_match(x, paste0(key, ' "([^"]+)"'))[, 2]
}

collapse_unique <- function(x) {
  x <- unique(na.omit(as.character(x)))
  x <- x[x != "" & x != "-"]
  if (length(x) == 0) {
    NA_character_
  } else {
    paste(sort(x), collapse = ";")
  }
}

has_overlap <- function(a, b) {
  if (is.na(a) || is.na(b)) return(FALSE)
  aa <- unlist(str_split(a, ";"))
  bb <- unlist(str_split(b, ";"))
  length(intersect(aa, bb)) > 0
}


# ============================================================
# 2) Read input files
# ============================================================

annotation_df <- read_tsv(
  ANNOTATION,
  show_col_types = FALSE
)

mfuzz_cluster_df <- read_csv(
  MFUZZ,
  show_col_types = FALSE
)

vst_per_rep <- read_csv(
  VST,
  show_col_types = FALSE
)


# ============================================================
# 3) Prepare input gene tables
# ============================================================

cluster_genes <- mfuzz_cluster_df %>%
  dplyr::select(Gene, Cluster, Label) %>%
  distinct() %>%
  mutate(gene_join = clean_id(Gene))

vst_genes <- vst_per_rep %>%
  rename(Gene = gene_id) %>%
  dplyr::select(Gene) %>%
  distinct() %>%
  mutate(gene_join = clean_id(Gene))


# ============================================================
# 4) Prepare eggNOG annotation table
# ============================================================

annotation_use <- annotation_df %>%
  dplyr::select(
    query,
    Preferred_name,
    Description,
    GOs,
    KEGG_ko,
    KEGG_Pathway
  ) %>%
  rename(mapped_gene = Preferred_name) %>%
  mutate(
    protein_join = clean_id(query),
    preferred_join = clean_id(mapped_gene)
  )


# ============================================================
# 5) Method 1: Preferred_name method
#    Gene from mfuzz/VST -> eggNOG Preferred_name
# ============================================================

preferred_gene_map <- annotation_use %>%
  filter(!is.na(mapped_gene), mapped_gene != "", mapped_gene != "-") %>%
  group_by(gene_join = preferred_join) %>%
  summarise(
    pref_mapped_gene = collapse_unique(mapped_gene),
    pref_eggnog_queries = collapse_unique(query),
    pref_Description = collapse_unique(Description),
    pref_GOs = collapse_unique(GOs),
    pref_KEGG_ko = collapse_unique(KEGG_ko),
    pref_KEGG_Pathway = collapse_unique(KEGG_Pathway),
    pref_n_eggnog_records = n(),
    .groups = "drop"
  )


# ============================================================
# 6) Method 2: GTF -> transcript method
#    eggNOG query protein -> GTF protein_id -> transcript_id/gene_id
# ============================================================

gtf_df <- read_tsv(
  GTF,
  comment = "#",
  col_names = c(
    "seqname", "source", "feature", "start", "end",
    "score", "strand", "frame", "attribute"
  ),
  show_col_types = FALSE
)

protein_transcript_map <- gtf_df %>%
  filter(feature == "CDS") %>%
  mutate(
    gene_id = extract_gtf_attr(attribute, "gene_id"),
    transcript_id = extract_gtf_attr(attribute, "transcript_id"),
    protein_id = extract_gtf_attr(attribute, "protein_id"),
    gene_symbol = extract_gtf_attr(attribute, "gene")
  ) %>%
  filter(!is.na(protein_id)) %>%
  distinct(protein_id, transcript_id, gene_id, gene_symbol) %>%
  mutate(
    protein_join = clean_id(protein_id),
    gene_id_join = clean_id(gene_id),
    gene_symbol_join = clean_id(gene_symbol),
    transcript_join = clean_id(transcript_id)
  )

eggnog_gtf_map <- annotation_use %>%
  left_join(protein_transcript_map, by = "protein_join")

write_csv(
  eggnog_gtf_map,
  file.path(OUTDIR, "gar_eggnog_query_to_gtf_transcript_gene_map.csv")
)

# Collapse the GTF-based mapping to gene-level keys.
# This allows matching your RNA tables by either GTF gene_id or gene_symbol.

gtf_gene_map <- eggnog_gtf_map %>%
  filter(!is.na(gene_id) | !is.na(gene_symbol)) %>%
  dplyr::select(
    query,
    mapped_gene,
    Description,
    GOs,
    KEGG_ko,
    KEGG_Pathway,
    protein_id,
    transcript_id,
    gene_id,
    gene_symbol,
    gene_id_join,
    gene_symbol_join
  ) %>%
  pivot_longer(
    cols = c(gene_id_join, gene_symbol_join),
    names_to = "gtf_match_key_type",
    values_to = "gene_join"
  ) %>%
  filter(!is.na(gene_join), gene_join != "") %>%
  group_by(gene_join) %>%
  summarise(
    gtf_mapped_gene = collapse_unique(mapped_gene),
    gtf_eggnog_queries = collapse_unique(query),
    gtf_protein_ids = collapse_unique(protein_id),
    gtf_transcript_ids = collapse_unique(transcript_id),
    gtf_gene_ids = collapse_unique(gene_id),
    gtf_gene_symbols = collapse_unique(gene_symbol),
    gtf_match_key_types = collapse_unique(gtf_match_key_type),
    gtf_Description = collapse_unique(Description),
    gtf_GOs = collapse_unique(GOs),
    gtf_KEGG_ko = collapse_unique(KEGG_ko),
    gtf_KEGG_Pathway = collapse_unique(KEGG_Pathway),
    gtf_n_eggnog_records = n(),
    .groups = "drop"
  )


# ============================================================
# 7) Function to compare the two methods
# ============================================================

compare_mapping_methods <- function(input_df, dataset_name) {
  
  comparison_df <- input_df %>%
    left_join(preferred_gene_map, by = "gene_join") %>%
    left_join(gtf_gene_map, by = "gene_join") %>%
    mutate(
      preferred_mapped = !is.na(pref_mapped_gene),
      gtf_mapped = !is.na(gtf_mapped_gene),
      
      mapping_status = case_when(
        preferred_mapped & gtf_mapped ~ "both_methods",
        preferred_mapped & !gtf_mapped ~ "preferred_only",
        !preferred_mapped & gtf_mapped ~ "gtf_only",
        TRUE ~ "unmapped_by_both"
      ),
      
      mapped_gene_overlap = map2_lgl(
        pref_mapped_gene,
        gtf_mapped_gene,
        has_overlap
      ),
      
      mapped_gene_agreement = case_when(
        !preferred_mapped & !gtf_mapped ~ "neither_mapped",
        preferred_mapped & !gtf_mapped ~ "preferred_only",
        !preferred_mapped & gtf_mapped ~ "gtf_only",
        mapped_gene_overlap ~ "same_or_overlapping_mapped_gene",
        TRUE ~ "different_mapped_gene"
      ),
      
      dataset = dataset_name
    )
  
  comparison_df
}


cluster_comparison <- compare_mapping_methods(cluster_genes, "mfuzz_cluster")
vst_comparison <- compare_mapping_methods(vst_genes, "vst_gene_matrix")


# ============================================================
# 8) Summaries
# ============================================================

make_summary <- function(comparison_df, dataset_name) {
  tibble(
    dataset = dataset_name,
    total_unique_genes = n_distinct(comparison_df$Gene),
    
    preferred_mapped_genes = n_distinct(comparison_df$Gene[comparison_df$preferred_mapped]),
    preferred_mapped_percent = 100 * preferred_mapped_genes / total_unique_genes,
    
    gtf_mapped_genes = n_distinct(comparison_df$Gene[comparison_df$gtf_mapped]),
    gtf_mapped_percent = 100 * gtf_mapped_genes / total_unique_genes,
    
    both_methods_genes = n_distinct(comparison_df$Gene[comparison_df$mapping_status == "both_methods"]),
    preferred_only_genes = n_distinct(comparison_df$Gene[comparison_df$mapping_status == "preferred_only"]),
    gtf_only_genes = n_distinct(comparison_df$Gene[comparison_df$mapping_status == "gtf_only"]),
    unmapped_by_both_genes = n_distinct(comparison_df$Gene[comparison_df$mapping_status == "unmapped_by_both"]),
    
    same_or_overlapping_mapped_gene = n_distinct(comparison_df$Gene[
      comparison_df$mapped_gene_agreement == "same_or_overlapping_mapped_gene"
    ]),
    
    different_mapped_gene = n_distinct(comparison_df$Gene[
      comparison_df$mapped_gene_agreement == "different_mapped_gene"
    ])
  )
}

summary_df <- bind_rows(
  make_summary(cluster_comparison, "mfuzz_cluster"),
  make_summary(vst_comparison, "vst_gene_matrix")
)

status_counts <- bind_rows(
  cluster_comparison %>%
    count(dataset, mapping_status, name = "n_genes"),
  vst_comparison %>%
    count(dataset, mapping_status, name = "n_genes")
)

agreement_counts <- bind_rows(
  cluster_comparison %>%
    count(dataset, mapped_gene_agreement, name = "n_genes"),
  vst_comparison %>%
    count(dataset, mapped_gene_agreement, name = "n_genes")
)


# ============================================================
# 9) Save comparison outputs
# ============================================================

# write_csv(
#   cluster_comparison,
#   file.path(OUTDIR, "mfuzz_cluster_mapping_comparison_preferred_vs_gtf.csv")
# )

# write_csv(
#   vst_comparison,
#   file.path(OUTDIR, "vst_mapping_comparison_preferred_vs_gtf.csv")
# )

# write_csv(
#   summary_df,
#   file.path(OUTDIR, "mapping_summary_preferred_vs_gtf.csv")
# )

# write_csv(
#   status_counts,
#   file.path(OUTDIR, "mapping_status_counts_preferred_vs_gtf.csv")
# )

# write_csv(
#   agreement_counts,
#   file.path(OUTDIR, "mapping_agreement_counts_preferred_vs_gtf.csv")
# )


# ============================================================
# 10) Print summary to console
# ============================================================

cat("\n=== Mapping summary: Preferred_name method vs GTF-transcript method ===\n")
print(summary_df)

cat("\n=== Mapping status counts ===\n")
print(status_counts)

cat("\n=== Mapped gene agreement counts ===\n")
print(agreement_counts)

cat("\n[DONE] Output files written to:\n")
cat(OUTDIR, "\n")


# ============================================================
# 11) Combined final dataframe: mfuzz + VST + eggNOG mappings
# ============================================================

# Full VST matrix with clean gene key
vst_full <- vst_per_rep %>%
  rename(vst_gene = gene_id) %>%
  mutate(gene_join = clean_id(vst_gene))

# Mfuzz cluster table with clean gene key
cluster_full <- mfuzz_cluster_df %>%
  dplyr::select(Gene, Cluster, Label) %>%
  distinct() %>%
  rename(cluster_gene = Gene) %>%
  mutate(gene_join = clean_id(cluster_gene))

unique(cluster_full)
# Combine VST + mfuzz + preferred-name eggNOG + GTF/transcript eggNOG
final_mapping_df <- vst_full %>%
  full_join(cluster_full, by = "gene_join") %>%
  left_join(preferred_gene_map, by = "gene_join") %>%
  left_join(gtf_gene_map, by = "gene_join") %>%
  mutate(
    Gene = coalesce(vst_gene, cluster_gene),
    
    in_vst = !is.na(vst_gene),
    in_mfuzz_cluster = !is.na(cluster_gene),
    
    preferred_mapped = !is.na(pref_mapped_gene),
    gtf_mapped = !is.na(gtf_mapped_gene),
    
    annotation_mapping_status = case_when(
      preferred_mapped & gtf_mapped ~ "both_methods",
      preferred_mapped & !gtf_mapped ~ "preferred_only",
      !preferred_mapped & gtf_mapped ~ "gtf_only",
      TRUE ~ "unmapped_by_both"
    ),
    
    # mapped_gene_overlap = map2_lgl(
    #   pref_mapped_gene,
    #   gtf_mapped_gene,
    #   has_overlap
    # ),
    
    # mapped_gene_agreement = case_when(
    #   !preferred_mapped & !gtf_mapped ~ "neither_mapped",
    #   preferred_mapped & !gtf_mapped ~ "preferred_only",
    #   !preferred_mapped & gtf_mapped ~ "gtf_only",
    #   mapped_gene_overlap ~ "same_or_overlapping_mapped_gene",
    #   TRUE ~ "different_mapped_gene"
    # ),
    
    # For downstream use, prefer the GTF/transcript-based mapped gene when available.
    final_mapped_gene = coalesce(gtf_mapped_gene, pref_mapped_gene),
    final_mapping_source = case_when(
      gtf_mapped ~ "gtf_transcript_method",
      preferred_mapped ~ "preferred_name_method",
      TRUE ~ NA_character_
    )
  ) %>%
  relocate(
    Gene,
    vst_gene,
    cluster_gene,
    gene_join,
    in_vst,
    in_mfuzz_cluster,
    Cluster,
    Label,
    final_mapped_gene,
    final_mapping_source,
    annotation_mapping_status,# mapped_gene_overlap
    preferred_mapped,
    gtf_mapped,
    pref_mapped_gene,
    gtf_mapped_gene
  )

# Optional: quick summary of the combined dataframe
cat("\n=== Final combined dataframe summary ===\n")
cat(sprintf("Total genes in combined dataframe: %d\n", n_distinct(final_mapping_df$Gene)))
cat(sprintf("Genes present in VST: %d\n", sum(final_mapping_df$in_vst, na.rm = TRUE)))
cat(sprintf("Genes present in mfuzz clusters: %d\n", sum(final_mapping_df$in_mfuzz_cluster, na.rm = TRUE)))
cat(sprintf("Genes with final mapped gene: %d\n",
            final_mapping_df %>%
              filter(!is.na(final_mapped_gene)) %>%
              distinct(Gene) %>%
              nrow()))


write_csv(
  final_mapping_df,
  file.path(OUTDIR, "mfuzz_vst_eggnog_combined.csv")
)
sum(final_mapping_df$in_vst==TRUE & final_mapping_df$in_mfuzz_cluster==TRUE &)

