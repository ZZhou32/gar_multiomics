library(data.table)
library(matrixStats)
library(DESeq2)
library(edgeR)
library(limma)
library(tximport)
library(readr)
library(tidyverse)

# Generate the counts
## Create the sample_id vector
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

## Create the samples data frame
samples <- data.frame(
  sample_id = sample_ids,
  stages = sapply(strsplit(sample_ids, "_"), function(x) paste(x[2], x[3], sep = "_"))
)
base_dir <- "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/salmon_quant"
files <- file.path(base_dir, paste0(samples$sample_id, "_quant"), "quant.sf")
names(files) <- samples$sample_id
## Convert stages to factor for DESeq2
samples$stages <- factor(samples$stages)
## Set row names (important for DESeq2)
rownames(samples) <- samples$sample_id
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
tx2gene <- read_csv("/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/tx2gene.csv") 
txi <- tximport(files_cleaned, 
                type = "salmon", 
                tx2gene = tx2gene)
rna_counts <- round(txi$counts) 
write.csv(rna_counts,"/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/rna_counts.csv")
colnames(rna_counts)

x <- read.table("/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_raw/atac_counts.txt")

atac_counts <- as.matrix(x[, -c(1:6)])
rownames(atac_counts) <- x$Geneid
colnames(atac_counts) <- sub("\\.bam$","", colnames(atac_counts))
rna_counts <- round(txi$counts)
stopifnot(identical(colnames(rna_counts), names(files)))

# ---- ATAC counts (be careful with memory) ----
x <- fread("/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_raw/atac_counts.txt")

# ensure the first 6 columns exist and the others are numeric
cnt <- x[, -(1:6)]
for (j in seq_len(ncol(cnt))) set(cnt, j = j, value = as.numeric(cnt[[j]]))

atac_counts <- as.matrix(cnt)
rownames(atac_counts) <- x$Geneid
colnames(atac_counts) <- sub("\\.bam$", "", colnames(atac_counts))


meta <- data.frame(
  sample = colnames(rna_counts),
  replicates = c("21-22_rep1", "21-22_rep2", "21-22_rep3",
            "22-23_rep1", "22-23_rep2", "22-23_rep3",
            "24-25_rep1", "24-25_rep2", "24-25_rep3",
            "25-25_rep1", "25-25_rep2", "25-25_rep3",
            "27-28_rep1", "27-28_rep2", "27-28_rep3",
            "29-29_rep1", "29-29_rep2", "29-29_rep3",
            "30-31_rep1", "30-31_rep2", "30-31_rep3",
            "31-32_rep1", "31-32_rep2", "31-32_rep3",
            "32-33_rep1", "32-33_rep2", "32-33_rep3",
            "33-34_rep1", "33-34_rep2", "33-34_rep3"
            ),
  stage=c("21-22", "21-22", "21-22",
          "22-23", "22-23", "22-23",
          "24-25", "24-25", "24-25",
          "25-26", "25-26", "25-26",
          "27-28", "27-28", "27-28",
          "28-29", "28-29", "28-29",
          "30-31", "30-31", "30-31",
          "31-32", "31-32", "31-32",
          "32-33", "32-33", "32-33",
          "33-34", "33-34", "33-34"
  ),
  batch = NA  # fill in if you know which samples share a batch
)
#### filter out low expressed RNAseq

keep_rna <- rowSums(rna_counts >= 10) >= 3
dds <- DESeqDataSetFromMatrix(round(rna_counts[keep_rna, , drop=FALSE]),
                              colData = data.frame(row.names = meta$sample, meta),
                              design = ~ 1)
dds <- estimateSizeFactors(dds)
rna_vst <- assay(vst(dds, blind = TRUE))   # genes x samples
stage_levels <- unique(meta$stage)
rna_vst_stage_mean <- sapply(stage_levels, function(st) {
  cols <- meta$sample[meta$stage == st]
  if (length(cols) == 1) as.numeric(rna_vst[, cols])
  else rowMeans(rna_vst[, cols, drop=FALSE])
})
colnames(rna_vst_stage_mean) <- stage_levels
rownames(rna_vst_stage_mean) <- rownames(rna_vst)
saveRDS(rna_vst_stage_mean, "RNA_VST_stage_mean.rds")

atac_counts<-as.data.frame(atac_counts)
colnames(atac_counts)
# --- 1) Clean ATAC column names to sample IDs ---
old <- colnames(atac_counts)
sample_ids <- basename(old)  # strip the path
# strip the long suffix
sample_ids <- sub("_sorted_no_mito_resorted_no_dup_uniq_query$", "", sample_ids)
colnames(atac_counts) <- sample_ids
# --- 2) Parse stage labels (works for both with/without 'rep') ---
# captures patterns like 21-22, 30-31, etc.
atac_stage <- str_match(sample_ids, "(\\d{2}-\\d{2})")[,2]
# Build metadata
atac_meta <- data.frame(sample = sample_ids, stage = atac_stage, stringsAsFactors = FALSE)
dge <- DGEList(counts = atac_counts) ## making it a special object in EdgeR
# filter: keep peaks with CPM>1 in >=3 samples (tweak if needed)
keep_atac <- rowSums(cpm(dge) > 1) >= 3
# --- 3) Normalize ATAC: TMM -> logCPM ---
dge <- dge[keep_atac, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM") ## trimmed mean of M-values
atac_logcpm <- cpm(dge, log = TRUE, prior.count = 1)  # peaks x samples
# --- 4) Average replicates by stage on the logCPM scale ---
stages_atac <- unique(atac_meta$stage)
atac_logcpm_stage_mean <- sapply(stages_atac, function(st) {
  cols <- atac_meta$sample[atac_meta$stage == st]
  if (length(cols) == 1) as.numeric(atac_logcpm[, cols])
  else rowMeans(atac_logcpm[, cols, drop = FALSE])
})
colnames(atac_logcpm_stage_mean) <- stages_atac
rownames(atac_logcpm_stage_mean) <- rownames(atac_logcpm)
saveRDS(list(logcpm_stage_mean = atac_logcpm_stage_mean,
             meta = atac_meta,
             kept_peaks = keep_atac,
             norm_factors = dge$samples),
        "ATAC_stage_means.rds")


## aligning the two: ATACseq and RNAseq
common_stages <- intersect(colnames(rna_vst_stage_mean),
                           colnames(atac_logcpm_stage_mean))
rna_mat  <- rna_vst_stage_mean[,  common_stages, drop=FALSE]
atac_mat <- atac_logcpm_stage_mean[, common_stages, drop=FALSE]

## dealing with HOMER annotations
homer <- fread("/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_raw/consensus_peaks_annotated.tsv")
homer<-as.data.frame(homer)
all(rownames(atac_counts) %in% homer$PeakID)
colnames(homer)[1]<-"PeakID"
annot <- homer %>%
  transmute(peak = PeakID,
            gene = `Gene Name`,
            dist_to_tss = as.numeric(`Distance to TSS`),
            annotation = Annotation,
            is_promoter = grepl("promoter-TSS", Annotation, ignore.case=TRUE))
sum(annot$is_promoter)

gtf_path <- "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/GCF_040954835.1_fLepOcu1.hap2_genomic.gtf" 
gtf <- import(gtf_path)
gtf_genes <- as.data.frame(mcols(gtf[gtf$type == "gene"]))
# attributes typically include: gene_id, gene_name (or Name), db_xref like "GeneID:123456"
# extract numeric Entrez from db_xref
gtf_genes$Entrez <- NA_character_
if ("db_xref" %in% names(gtf_genes)) {
  gtf_genes$Entrez <- str_match(gtf_genes$db_xref, "GeneID:([0-9]+)")[,2]
}
# pick a reasonable gene name column present in your GTF
name_col <- intersect(c("gene_name","Name","gene","gene_symbol"), names(gtf_genes))
if (length(name_col) == 0) name_col <- "gene_id"  # fallback if no name column

gene_map <- gene_map %>%
  mutate(Entrez = as.character(Entrez),
         gene_id = as.character(gene_id),
         gene_name = as.character(gene_name)) %>%
  distinct()
homer<-as.data.frame(homer)
# --- 2) Clean HOMER table and add 'gene' via Entrez mapping ---
col_peak <- grep("^(PeakID|Peak ID|ID)$", names(homer), value=TRUE)[1]
col_ent  <- grep("^Entrez ID$", names(homer), value=TRUE)[1]
col_dist <- grep("^Distance to TSS$", names(homer), value=TRUE)[1]
col_anno <- grep("^Annotation$", names(homer), value=TRUE)[1]
gene_cols <- c("Gene Name","Nearest Gene","Nearest Refseq","Nearest Unigene","Nearest Ensembl")
col_gene <- intersect(gene_cols, names(homer))[1]
annot <- homer %>%
  transmute(
    peak        = .data[[col_peak]],
    gene = .data[[col_ent]],
    dist_to_tss = suppressWarnings(as.numeric(.data[[col_dist]])),
    annotation  = if (!is.na(col_anno)) .data[[col_anno]] else NA_character_
  ) 


# Order stages consistently (e.g., by the first number in "21-22")
stage_order <- function(v) as.integer(sub("-.*","", v))
common_stages <- intersect(colnames(rna_vst_stage_mean),
                           colnames(atac_logcpm_stage_mean))
common_stages <- common_stages[order(stage_order(common_stages))]

rna_mat  <- as.matrix(rna_vst_stage_mean[,  common_stages, drop=FALSE])
atac_mat <- as.matrix(atac_logcpm_stage_mean[, common_stages, drop=FALSE])

# Keep only candidates present in both matrices
cand <- annot[annot$peak %in% rownames(atac_mat) & annot$gene %in% rownames(rna_mat), ]
row.names(cand) <- NULL
# Spearman rho for same-stage (lag0) and ATAC_t vs RNA_{t+1} (lag1)
lagged_rhos <- function(ax, gy) {
  r0 <- suppressWarnings(cor(ax, gy, method="spearman"))
  r1 <- suppressWarnings(cor(ax[-length(ax)], gy[-1], method="spearman"))
  c(rho0=r0, rho1=r1)
}

# Compute observed rhos for all pairs
ax <- atac_mat[cand$peak, , drop=FALSE]
gy <- rna_mat [cand$gene, , drop=FALSE]
obs <- t(mapply(function(i) lagged_rhos(ax[i,], gy[i,]), seq_len(nrow(cand))))
colnames(obs) <- c("rho0","rho1")

# Empirical FDR via stage permutation (permute RNA stage order)
set.seed(42)
B <- 1000  # you can start with 300–500 for speed, then bump to 1000+
null_ge <- integer(nrow(cand))
nT <- ncol(rna_mat)

for (b in seq_len(B)) {
  perm <- sample.int(nT)
  r1null <- suppressWarnings(mapply(function(i)
    cor(ax[i,][-nT], gy[i,][perm][-1], method="spearman"),
    seq_len(nrow(cand))))
  null_ge <- null_ge + (abs(r1null) >= abs(obs[, "rho1"]))
}

p_emp <- (null_ge + 1) / (B + 1)
padj  <- p.adjust(p_emp, method="fdr")

# Assemble results
res <- transform(cand,
                 rho0 = obs[, "rho0"],
                 rho1 = obs[, "rho1"],
                 p_emp = p_emp,
                 padj  = padj,
                 effect = sign(obs[, "rho1"]))

# Significant lag‑1 links (tune thresholds as you like)
sig <- subset(res, !is.na(rho1) & padj <= 0.1 & abs(rho1) >= 0.6)
sig <- sig[order(sig$padj, -abs(sig$rho1)), ]

# Save
data.table::fwrite(res, "peak_gene_lagged_cor_all.tsv", sep="\t")
data.table::fwrite(sig, "peak_gene_lagged_cor_sig.tsv", sep="\t")

cat("Candidates:", nrow(res),
    "\nSignificant lag‑1 links:", nrow(sig),
    "\nUnique genes:", length(unique(sig$gene)),
    "\nUnique peaks:", length(unique(sig$peak)), "\n")
s(cand) <- NULL
