## Initiate libraries.
library("tximport")
library("tidyverse")
library("DESeq2")
library("pheatmap")
library("RColorBrewer")
library("apeglm")
library("pasilla")
library("DEGreport")
library("rtracklayer")
library("tximport")
library("Glimma")
library("edgeR")
library("dplyr")
library("tidyr")


############################################################
### Preping 
############################################################

# Create the sample_id vector
# stages (used as sample ids)
sample_ids <- c("st_21_22_1_", "st_21_22_2_", "st_21_22_3_",
                "st_22_23_1_", "st_22_23_2_", "st_22_23_3_",
                "st_24_25_1_", "st_24_25_2_", "st_24_25_3_",
                "st_25_25_1_", "st_25_25_2_", "st_25_25_3_",
                "st_27_28_1_", "st_27_28_2_", "st_27_28_3_",
                "st_29_29_1_", "st_29_29_2_", "st_29_29_3_",
                "st_30_31_1_", "st_30_31_2_", "st_30_31_3_",
                "st_31_32_1_", "st_31_32_2_", "st_31_32_3_",
                "st_32_33_1_", "st_32_33_2_", "st_32_33_3_",
                "st_33_34_1_", "st_33_34_2_", "st_33_34_3_")

# Create the samples data frame
samples <- data.frame(sample_id = sample_ids) |>
  dplyr::mutate(
    stage = stringr::str_extract(sample_id, "^st_\\d+_\\d+")
  )
stage_order <- c("st_21_22","st_22_23","st_24_25","st_25_25","st_27_28",
                 "st_29_29","st_30_31","st_31_32","st_32_33","st_33_34")

samples$stage <- factor(samples$stage, levels = stage_order)
rownames(samples) <- samples$sample_id


base_dir <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_salmon/quant"
files <- file.path(base_dir, paste0(samples$sample_id, "quant"), "quant.sf")
names(files) <- samples$sample_id
# Convert stages to factor for DESeq2
samples$stage <- factor(samples$stage)
# Set row names (important for DESeq2)
rownames(samples) <- samples$sample_id
# Display the sample information

gtf <- import("/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/GCF_040954835.1_fLepOcu1.hap2_genomic.gtf")
tx2gene <- as.data.frame(mcols(gtf)) %>%
  dplyr::filter(type == "transcript") %>%
  dplyr::transmute(
    TXNAME = transcript_id,
    GENEID = gene_id
  ) %>%
  distinct

#tx2gene <- read_csv("/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/tx2gene.csv") 

clean_salmon_ids <- function(file_path) {
  # Read the salmon quant.sf file
  quant_data <- read.table(file_path, header = TRUE, sep = "\t")
  # Extract clean XR or XM IDs (XR_\\d+\\.\\d+ or XM_\\d+\\.\\d+)
  quant_data$Name <- str_extract(quant_data$Name, "(XR|XM)_\\d+\\.\\d+")
  # Remove rows where extraction failed
  quant_data <- quant_data[!is.na(quant_data$Name), ]
  # Write back to file (or create new file)
  write.table(quant_data, file = paste0(file_path, "_cleaned"), 
              sep = "\t", quote = FALSE, row.names = FALSE)
  return(paste0(file_path, "_cleaned"))
}
files_cleaned <- sapply(files, clean_salmon_ids)

## make my own tx2gene
#library(GenomicFeatures)
txi.tpm <- tximport(files_cleaned, type = "salmon", tx2gene = tx2gene, 
                    countsFromAbundance = "lengthScaledTPM")

txi.tpm$counts
gene_tpm <- as.data.frame(txi.tpm$abundance)
# log-transform for stable averaging
log_tpm <- log2(gene_tpm + 1)
stages <- levels(samples$stage)

stage_log_tpm <- sapply(stages, function(st) {
  samp <- samples$sample_id[samples$stage == st]
  rowMeans(log_tpm[, samp, drop = FALSE], na.rm = TRUE)
})

stage_tpm <- 2^stage_log_tpm - 1
stage_tpm_df <- data.frame(
  gene_id = rownames(stage_tpm),
  stage_tpm,
  check.names = FALSE
)

write.csv(
  stage_tpm_df,
  file = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_stage_gene_TPM.csv",
  row.names = FALSE,
  quote = FALSE
)

#########
txi.tpm <- tximport(
  files_cleaned,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "lengthScaledTPM"
)

# Make sure sample metadata matches tximport columns
samples <- samples[colnames(txi.tpm$counts), , drop = FALSE]

stopifnot(identical(rownames(samples), colnames(txi.tpm$counts)))

# Build DESeq2 object from tximport
dds <- DESeqDataSetFromTximport(
  txi = txi.tpm,
  colData = samples,
  design = ~ stage
)


# Preserve developmental stage order
dds$stage <- factor(dds$stage, levels = stage_order)

# VST transformation
# blind = FALSE keeps the stage-aware dispersion trend,
# good for downstream biological pattern analysis
vsd <- vst(dds, blind = FALSE)

# Extract replicate-level VST matrix
vst_mat <- assay(vsd)

dim(vst_mat)
head(vst_mat[, 1:5])
vst_df <- as.data.frame(vst_mat) |>
  rownames_to_column("gene_id")

write_csv(
  vst_df,
  "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_replicate_gene_VST.csv"
)
