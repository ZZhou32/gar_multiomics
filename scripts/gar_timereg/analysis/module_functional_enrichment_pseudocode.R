#!/usr/bin/env Rscript

# Pseudocode scaffold for functional analysis of individual TimeReg modules.
#
# Current ready inputs:
# - Module membership summary:
#   GAR_TimeReg/output/module_target_tpm_plots/
#   gar_whole_embryo_24-25_module_target_tpm_by_stage.module_genes.csv
# - Module mean TPM summary:
#   GAR_TimeReg/output/module_target_tpm_plots/
#   gar_whole_embryo_24-25_module_target_tpm_by_stage.csv
# - GO annotation assets:
#   GAR_clusterProfiler/background_genes.txt
#   GAR_clusterProfiler/term2gene_GO.tsv
#   GAR_clusterProfiler/term2name_GO.tsv
#
# What is possible immediately:
# - GO over-representation analysis (ORA) per module
# - decoupleR ORA per module
#
# What needs one more input table:
# - GSEA per module requires a ranked gene statistic for each module
# - decoupleR activity scoring requires a gene x sample/stage expression matrix

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(clusterProfiler)  # needed for GO ORA and GSEA
  library(decoupleR)        # needed for decoupleR ORA / scoring
  # library(purrr)            # useful for map_dfr()
})

# ------------------------------------------------------------------
# 1. Define inputs and output folder
# ------------------------------------------------------------------

module_gene_file <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics",
  "GAR_TimeReg/output/module_target_tpm_plots",
  "gar_whole_embryo_24-25_module_target_tpm_by_stage.module_genes.csv"
)

module_tpm_file <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics",
  "GAR_TimeReg/output/module_target_tpm_plots",
  "gar_whole_embryo_24-25_module_target_tpm_by_stage.csv"
)

background_file <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics",
  "GAR_clusterProfiler/background_genes.txt"
)

term2gene_file <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics",
  "GAR_clusterProfiler/term2gene_GO.tsv"
)

term2name_file <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics",
  "GAR_clusterProfiler/term2name_GO.tsv"
)

outdir <- file.path(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics",
  "GAR_TimeReg/output/module_GO_GSEA_decoupleR"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Optional future inputs.
# ranked_gene_stats_file should look like:
#   input_stage,module,gene,rank_score[,comparison]
ranked_gene_stats_file <- NA_character_
#
# expression_matrix_file should be a gene x stage/sample matrix or long table
# that can be converted into a matrix for decoupleR scoring methods.
expression_matrix_file <- NA_character_

# ------------------------------------------------------------------
# 2. Read prepared GO assets
# ------------------------------------------------------------------

background_genes <- read_tsv(
  background_file,
  col_names = "gene",
  show_col_types = FALSE
) %>%
  mutate(gene = str_trim(gene)) %>%
  filter(gene != "") %>%
  distinct()

term2gene <- read_tsv(
  term2gene_file,
  show_col_types = FALSE
) %>%
  transmute(
    term = str_trim(term),
    gene = str_trim(gene)
  ) %>%
  filter(term != "", gene != "") %>%
  distinct()

term2name <- read_tsv(
  term2name_file,
  show_col_types = FALSE
) %>%
  transmute(
    term = str_trim(term),
    name = str_trim(name),
    ontology = ontology
  ) %>%
  filter(term != "", name != "") %>%
  distinct()

# ------------------------------------------------------------------
# 3. Read module summary and split semicolon-delimited gene sets
# ------------------------------------------------------------------

module_summary <- read_csv(
  module_gene_file,
  show_col_types = FALSE
)

module_gene_long <- module_summary %>%
  select(
    input_stage,
    module,
    target_gene_count,
    matched_gene_count,
    matched_genes
  ) %>%
  mutate(matched_genes = coalesce(matched_genes, "")) %>%
  separate_rows(matched_genes, sep = ";") %>%
  transmute(
    input_stage,
    module,
    gene = str_trim(matched_genes),
    target_gene_count,
    matched_gene_count
  ) %>%
  filter(gene != "") %>%
  distinct()

module_sizes <- module_gene_long %>%
  count(input_stage, module, name = "n_genes_from_long_table") %>%
  arrange(input_stage, module)

write_csv(module_sizes, file.path(outdir, "module_sizes.csv"))

# Optional: read the module mean TPM table for metadata / plotting joins.
module_tpm_summary <- read_csv(
  module_tpm_file,
  show_col_types = FALSE
)

# ------------------------------------------------------------------
# 4. GO ORA per module with clusterProfiler::enricher()
# ------------------------------------------------------------------
# This is the cleanest first analysis because you already have:
# - a gene universe
# - TERM2GENE
# - TERM2NAME
# - one gene set per module
#
# Pseudocode:
# for each module:
#   genes_in_module <- module_gene_long filtered to one module
#   genes_in_module <- intersect(genes_in_module, background_genes)
#   run clusterProfiler::enricher(
#     gene       = genes_in_module,
#     universe   = background_genes$gene,
#     TERM2GENE  = term2gene[, c("term", "gene")],
#     TERM2NAME  = term2name[, c("term", "name")],
#     pAdjustMethod = "BH",
#     minGSSize  = 10,
#     maxGSSize  = 5000
#   )
#   attach module ID, input_stage, module size
# bind rows across modules
# save full table + top terms per module
#
# Example skeleton:
#
# go_ora_results <- purrr::map_dfr(
#   split(module_gene_long, paste(module_gene_long$input_stage, module_gene_long$module, sep = "__")),
#   function(one_module_df) {
#     module_genes <- one_module_df$gene |> unique()
#     module_genes <- intersect(module_genes, background_genes$gene)
#     if (length(module_genes) < 10) return(tibble())
#
#     ora <- clusterProfiler::enricher(
#       gene = module_genes,
#       universe = background_genes$gene,
#       TERM2GENE = term2gene[, c("term", "gene")],
#       TERM2NAME = term2name[, c("term", "name")],
#       pAdjustMethod = "BH",
#       minGSSize = 10,
#       maxGSSize = 5000
#     )
#
#     if (is.null(ora) || nrow(as.data.frame(ora)) == 0) return(tibble())
#
#     as.data.frame(ora) %>%
#       as_tibble() %>%
#       mutate(
#         input_stage = one_module_df$input_stage[[1]],
#         module = one_module_df$module[[1]],
#         module_gene_n = length(module_genes)
#       ) %>%
#       left_join(term2name, by = c("ID" = "term"))
#   }
# )
#
# write_csv(go_ora_results, file.path(outdir, "GO_ORA_by_module.csv"))
#
# top_go_ora <- go_ora_results %>%
#   group_by(input_stage, module) %>%
#   arrange(p.adjust, pvalue, .by_group = TRUE) %>%
#   slice_head(n = 20) %>%
#   ungroup()
#
# write_csv(top_go_ora, file.path(outdir, "GO_ORA_top20_by_module.csv"))

# ------------------------------------------------------------------
# 5. GSEA per module
# ------------------------------------------------------------------
# GSEA needs a ranked gene vector, not just a membership list.
#
# You need to decide one module-level ranking statistic, for example:
# - module loading / contribution score per gene from TimeReg output
# - specificity score per gene within each module
# - log2FC between the module's peak stage and all other stages
# - correlation of each gene with module mean TPM across stages
#
# Desired ranked input format:
#   input_stage,module,gene,rank_score
#
# Pseudocode:
# ranked_stats <- read_csv(ranked_gene_stats_file)
# for each module:
#   vec <- ranked_stats for one module
#   vec <- sort named numeric vector decreasing = TRUE
#   run clusterProfiler::GSEA(
#     geneList = vec,
#     TERM2GENE = term2gene[, c("term", "gene")],
#     TERM2NAME = term2name[, c("term", "name")],
#     pAdjustMethod = "BH",
#     minGSSize = 10,
#     maxGSSize = 5000
#   )
# save normalized enrichment score (NES), pvalue, p.adjust, leading edge
#
# Example skeleton:
#
# if (!is.na(ranked_gene_stats_file) && file.exists(ranked_gene_stats_file)) {
#   ranked_stats <- read_csv(ranked_gene_stats_file, show_col_types = FALSE)
#
#   gsea_results <- purrr::map_dfr(
#     split(ranked_stats, paste(ranked_stats$input_stage, ranked_stats$module, sep = "__")),
#     function(one_rank_df) {
#       gene_list <- one_rank_df$rank_score
#       names(gene_list) <- one_rank_df$gene
#       gene_list <- sort(gene_list, decreasing = TRUE)
#
#       gsea <- clusterProfiler::GSEA(
#         geneList = gene_list,
#         TERM2GENE = term2gene[, c("term", "gene")],
#         TERM2NAME = term2name[, c("term", "name")],
#         pAdjustMethod = "BH",
#         minGSSize = 10,
#         maxGSSize = 5000,
#         verbose = FALSE
#       )
#
#       if (is.null(gsea) || nrow(as.data.frame(gsea)) == 0) return(tibble())
#
#       as.data.frame(gsea) %>%
#         as_tibble() %>%
#         mutate(
#           input_stage = one_rank_df$input_stage[[1]],
#           module = one_rank_df$module[[1]]
#         )
#     }
#   )
#
#   write_csv(gsea_results, file.path(outdir, "GSEA_by_module.csv"))
# }

# ------------------------------------------------------------------
# 6. decoupleR option A: ORA per module
# ------------------------------------------------------------------
# This is very similar to the existing repo script:
# scripts/gar_rna/04_RNA_analysis/decoupleR/decoupleR_pathway_TF_enrich.R
#
# Here, each module is treated like one gene set of interest.
#
# Pseudocode:
# - Build GO network from term2gene:
#     source = GO term
#     target = gene
# - Build a binary matrix:
#     rows    = all background genes
#     columns = Module_1, Module_2, ...
#     value   = 1 if gene belongs to module, else 0
# - Run decoupleR::run_ora() once per module or across the matrix
#
# Example skeleton:
#
# go_net <- term2gene %>%
#   transmute(source = term, target = gene) %>%
#   distinct()
#
# all_genes <- sort(unique(background_genes$gene))
# module_ids <- module_gene_long %>%
#   distinct(input_stage, module) %>%
#   arrange(input_stage, module)
#
# membership_mat <- matrix(
#   0,
#   nrow = length(all_genes),
#   ncol = nrow(module_ids),
#   dimnames = list(
#     all_genes,
#     paste(module_ids$input_stage, paste0("Module_", module_ids$module), sep = "__")
#   )
# )
#
# for (i in seq_len(nrow(module_ids))) {
#   one_stage <- module_ids$input_stage[[i]]
#   one_module <- module_ids$module[[i]]
#   genes_in_module <- module_gene_long %>%
#     filter(input_stage == one_stage, module == one_module) %>%
#     pull(gene) %>%
#     unique()
#   membership_mat[intersect(genes_in_module, all_genes), i] <- 1
# }
#
# decoupler_ora <- purrr::map_dfr(
#   seq_len(ncol(membership_mat)),
#   function(i) {
#     one_condition <- colnames(membership_mat)[i]
#     n_up <- sum(membership_mat[, i] == 1)
#     if (n_up < 10) return(tibble())
#
#     res <- decoupleR::run_ora(
#       mat = membership_mat[, i, drop = FALSE],
#       network = go_net,
#       .source = "source",
#       .target = "target",
#       n_up = n_up,
#       n_bottom = 0,
#       minsize = 10,
#       with_ties = FALSE
#     )
#
#     res %>%
#       mutate(module_label = one_condition)
#   }
# )
#
# decoupler_ora <- decoupler_ora %>%
#   group_by(condition) %>%
#   mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
#   ungroup()
#
# write_csv(decoupler_ora, file.path(outdir, "decoupleR_ORA_GO_by_module.csv"))

# ------------------------------------------------------------------
# 7. decoupleR option B: GO activity scoring from expression
# ------------------------------------------------------------------
# This is the path to use when you want term activity per stage/sample,
# not just ORA on module membership.
#
# Needed input:
# - expression matrix with genes in rows and developmental stages in columns
#
# Pseudocode:
# expr_mat <- read expression matrix
# expr_mat <- keep genes present in both expr_mat and term2gene
# go_net <- term2gene as source-target network
#
# scores <- decoupleR::run_wmean(
#   mat = expr_mat,
#   network = go_net,
#   .source = "source",
#   .target = "target",
#   .mor = NULL,
#   minsize = 10
# )
#
# Then connect scores back to modules, for example by:
# - comparing stages where each module is highest
# - averaging GO activity across a module's peak-stage window
# - correlating module mean TPM profile with GO activity profiles
#
# This branch is not yet ready from the current two CSVs alone because
# module_target_tpm_by_stage.csv stores module mean TPM, not gene-level TPM.

# ------------------------------------------------------------------
# 8. Suggested implementation order
# ------------------------------------------------------------------
# 1. Implement GO ORA first from module_gene_long.
# 2. Reuse the existing decoupleR ORA pattern if you want a second ORA engine.
# 3. Decide the gene ranking statistic needed for GSEA.
# 4. Add a gene x stage TPM matrix if you want decoupleR activity scoring.

message("Pseudocode scaffold written for TimeReg module GO / GSEA / decoupleR analysis.")
message("Immediate next step: implement Section 4 (GO ORA per module).")
