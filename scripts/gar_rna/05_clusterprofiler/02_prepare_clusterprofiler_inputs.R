library(readr)
library(dplyr)
library(tidyr)

eggnog_csv <- read_csv(
  "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output/mfuzz_vst_eggnog_combined.csv"
)

eggNOG <- eggnog_csv %>%
  dplyr::select(final_mapped_gene, gtf_GOs)

# Remove rows with no GO annotation or no mapped gene.
##### TERM2GENE
eggNOG <- eggNOG %>%
  dplyr::filter(!is.na(gtf_GOs), gtf_GOs != "") %>%
  dplyr::filter(!is.na(final_mapped_gene), final_mapped_gene != "")
# Split rows so each GO term gets its own row.
eggNOG <- eggNOG %>%
  separate_rows(gtf_GOs, sep = "[,;]")

eggNOG <- eggNOG %>%
  mutate(
    gtf_GOs = str_trim(gtf_GOs),
    gene = str_trim(final_mapped_gene)
  )
eggNOG <- eggNOG %>%
  dplyr::filter(str_detect(gtf_GOs, "^GO:\\d+$")) %>%
  dplyr::select(gtf_GOs, gene)
eggNOG <- eggNOG %>%
  distinct() %>%
  drop_na()
colnames(eggNOG) <- c("term", "gene")
# dim(eggNOG)
# head(eggNOG)


####### TERM2NAME
go_terms <- eggNOG %>%
  dplyr::select(term) %>%
  distinct()
library(GO.db)
library(AnnotationDbi)
term2name <- AnnotationDbi::select(
  GO.db,
  keys = go_terms$term,
  columns = c("TERM", "ONTOLOGY"),
  keytype = "GOID"
)
term2name <- term2name %>%
  transmute(
    term = GOID,
    name = TERM,
    ontology = ONTOLOGY
  ) %>%
  distinct()
term2name <- term2name %>%
  filter(!is.na(name)) %>%
  filter(!grepl("^obsolete", name, ignore.case = TRUE))
# dim(term2name)
# head(term2name)
write_tsv(
  x = eggNOG,
  file = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_clusterProfiler/term2gene_GO.tsv"
)

write_tsv(
  x = term2name,
  file = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_clusterProfiler/term2name_GO.tsv"
)
background_genes <- eggnog_csv$Gene |>
  unique() |>
  as.vector() |>
  tibble::tibble(gene = _)

write_tsv(
  x = background_genes,
  file = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_clusterProfiler/background_genes.txt",
  col_names = FALSE
)
