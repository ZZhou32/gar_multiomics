#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
})

# ============================== CONFIG =======================================
peak_dir <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_peaks/peak"
universe_bed5 <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_peaks/genome_wide/Corces_peaks.NONCODING.pad50.wholePeaks.bed"

# Stage files: pooled narrowPeak
narrowpeak_pattern <- "^Gar_ATAC_whole_embryo_.*_pooled_peaks\\.narrowPeak$"

outdir <- "/mnt/ufs18/rs-032/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/stage_analysis"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

out_line_pdf   <- file.path(outdir, "noncoding_universe_overlapped_per_stage_lineplot.pdf")
out_upset_pdf  <- file.path(outdir, "phase_overlap_upset_noncoding_universe.pdf")
out_counts_csv <- file.path(outdir, "noncoding_universe_overlapped_per_stage.csv")
out_upset_stage_pdf <- file.path(outdir, "upset_stages.pdf")
out_sets_pdf   <- file.path(outdir, "set_sizes.pdf")
out_inters_pdf <- file.path(outdir, "intersection_sizes.pdf")

# ============================ HELPERS ========================================
# extract "25-26" from filename
extract_stage_label <- function(x) {
  b <- basename(x)
  stringr::str_match(b, "whole_embryo_([0-9]+-[0-9]+)_pooled_peaks\\.narrowPeak$")[,2]
}

# sorting key for stages
stage_key_num <- function(stage_label) {
  parts <- stringr::str_split(stage_label, "-", simplify = TRUE)
  as.numeric(parts[,1]) + as.numeric(parts[,2]) / 100
}

# phases: Early < 30-31; Mid = 30-31 + 31-32; Late = 32-33 + 33-34
phase_from_stage <- function(stage_label) {
  k <- stage_key_num(stage_label)
  if (k < stage_key_num("30-31")) return("Early")
  if (stage_label %in% c("30-31", "31-32","32-33", "33-34")) return("Late")
  "Early"
}

# Check bedtools exists
check_bedtools <- function() {
  p <- Sys.which("bedtools")
  if (p == "") stop("bedtools not found in PATH. Load the module first (e.g., module load BEDTools).")
  p
}

# Bedtools intersect: return vector of peak names (column 4 of universe) that overlap b
# Uses: bedtools intersect -a universe -b B -wa -u
bedtools_overlap_names <- function(universe, bfile) {
  tmp <- tempfile(fileext = ".bed")
  on.exit(unlink(tmp), add = TRUE)
  
  # -wa -u outputs the original A entries once (unique by A row)
  cmd <- c("intersect", "-a", universe, "-b", bfile, "-wa", "-u")
  res <- system2("bedtools", cmd, stdout = TRUE, stderr = TRUE)
  
  # bedtools prints nothing if no overlaps; also if error, stderr may be in res
  if (length(res) == 0) return(character(0))
  
  # parse as tab-delimited; keep col4 = name
  df <- readr::read_tsv(paste(res, collapse = "\n"),
                        col_names = FALSE, show_col_types = FALSE,
                        progress = FALSE, comment = "#")
  
  if (ncol(df) < 4) stop("Universe bed5 doesn't have a 4th column (peak name).")
  unique(df[[4]])
}

# ============================== MAIN =========================================
check_bedtools()

# Discover stage files
stage_files <- list.files(peak_dir, pattern = narrowpeak_pattern, full.names = TRUE)
stopifnot(length(stage_files) > 0)

stage_tbl <- tibble(
  file = stage_files,
  stage = purrr::map_chr(stage_files, extract_stage_label)
) %>%
  filter(!is.na(stage)) %>%
  mutate(
    stage_key = stage_key_num(stage),
    phase = purrr::map_chr(stage, phase_from_stage)
  ) %>%
  arrange(stage_key)

stopifnot(nrow(stage_tbl) > 0)

# Optional sanity check: ensure universe has names + uniqueness
uni_head <- readr::read_tsv(universe_bed5, col_names = FALSE, show_col_types = FALSE, progress = FALSE) %>% dplyr::slice_head(n=5)
if (ncol(uni_head) < 4) stop("Your universe bed5 must be BED5 with peak name in column 4.")
# check duplicate names (not fatal for counting, but bad for ID-based overlaps)
uni_names <- readr::read_tsv(universe_bed5, col_names = FALSE, show_col_types = FALSE, progress = FALSE)[[4]]
dup_n <- sum(duplicated(uni_names))
if (dup_n > 0) warning(paste0("Universe has ", dup_n, " duplicated peak names in column 4. Counts still work, but IDs won’t be unique."))

# ------------------ 1) Per-stage counts (universe overlapped) ----------------
counts <- stage_tbl %>%
  mutate(
    overlapped_peak_names = purrr::map(file, ~ bedtools_overlap_names(universe_bed5, .x)),
    n_universe_peaks_overlapped = purrr::map_int(overlapped_peak_names, length)
  )

readr::write_csv(counts %>% dplyr::select(stage, phase, n_universe_peaks_overlapped), out_counts_csv)



p_line <- ggplot(counts, aes(x = reorder(stage, stage_key), y = n_universe_peaks_overlapped, group = 1)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.6) +
  labs(
    title = "Noncoding peaks overlapped per stage",
    subtitle = "Universe = nonexonPeaks.named.bed5; overlap = any bp with stage pooled narrowPeaks",
    x = "Stage",
    y = "# universe peaks overlapped"
  ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(out_line_pdf, p_line, width = 8.5, height = 4.8)

######
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(purrr)
})

# EDIT: your stage order (must match counts$stage labels exactly)
stages <- c("21-22","22-23","24-25","25-26","27-28","28-29","30-31","31-32","32-33","33-34")

# stage -> peak set
stage_sets <- counts %>%
  mutate(stage = as.character(stage)) %>%
  group_by(stage) %>%
  summarise(peak_names = list(unique(unlist(overlapped_peak_names))), .groups = "drop") %>%
  filter(stage %in% stages)

get_stage_set <- function(stage_name, stage_sets_df) {
  idx <- which(stage_sets_df$stage == stage_name)
  if (length(idx) == 0) return(character(0))
  stage_sets_df$peak_names[[idx[1]]]
}

all_peaks <- unique(unlist(stage_sets$peak_names))

stage_mat <- tibble(peak_id = all_peaks)
for (st in stages) {
  stage_mat[[st]] <- stage_mat$peak_id %in% get_stage_set(st, stage_sets)
}

df01 <- stage_mat %>%
  dplyr::select(all_of(stages)) %>%
  mutate(across(everything(), as.integer)) %>%
  as.data.frame()
suppressPackageStartupMessages({
  library(ComplexUpset)
  library(ggplot2)
})

out_upset_stage_pdf <- file.path(outdir, "upset_stages.pdf")

p_upset <- ComplexUpset::upset(
  df01,
  intersect = stages,
  min_size = 1,
  sort_intersections_by = "cardinality",
  width_ratio = 0.22,     # controls matrix vs bars balance (tune to taste)
  set_sizes = ComplexUpset::upset_set_size(),  # ✅ set-size bars on the RIGHT
  base_annotations = list(
    "Intersection size" = ComplexUpset::intersection_size(
      counts = TRUE
    ) +
      ylab("# ATAC peaks")
  )
) +
  theme_classic(base_size = 13) +
  theme(
    axis.title.x = element_blank(),
    legend.position = "none"
  )

ggsave(out_upset_stage_pdf, p_upset, width = 10.5, height = 4.6)


# ------------------ 2) Phase overlap (UpSetR; robust on HPC) -----------------
if (!requireNamespace("UpSetR", quietly = TRUE)) {
  stop("UpSetR is not installed. Install it (install.packages('UpSetR')) or load it from your module/conda env.")
}
suppressPackageStartupMessages(library(UpSetR))

phases <- c("Early", "Mid", "Late")

phase_sets <- counts %>%
  dplyr::filter(phase %in% phases) %>%
  dplyr::group_by(phase) %>%
  dplyr::summarise(
    peak_names = list(unique(unlist(overlapped_peak_names))),
    .groups = "drop"
  )

get_phase_set <- function(phase_name, phase_sets_df) {
  idx <- which(phase_sets_df$phase == phase_name)
  if (length(idx) == 0) return(character(0))
  phase_sets_df$peak_names[[idx[1]]]
}

early_set <- get_phase_set("Early", phase_sets)
mid_set   <- get_phase_set("Mid",   phase_sets)
late_set  <- get_phase_set("Late",  phase_sets)

phase_mat <- tibble::tibble(peak_id = unique(uni_names)) %>%
  dplyr::mutate(
    Early = peak_id %in% early_set,
    Mid   = peak_id %in% mid_set,
    Late  = peak_id %in% late_set
  )

df01 <- phase_mat %>%
  dplyr::transmute(
    Early = as.integer(Early),
    Mid   = as.integer(Mid),
    Late  = as.integer(Late)
  ) %>%
  as.data.frame()

# Optional: drop peaks that are absent in all sets (keeps plot cleaner)
df01 <- df01[rowSums(df01) > 0, , drop = FALSE]

# Force the intersection-bar order exactly as you requested
wanted_intersections <- list(
  c("Early"),
  c("Early", "Mid"),
  c("Mid"),
  c("Mid", "Late"),
  c("Late"),
  c("Late", "Early"),
  c("Early", "Mid", "Late")
)

pdf(out_upset_pdf, width = 9, height = 5.5)
UpSetR::upset(
  df01,
  sets = c("Early","Late","Mid"),
  keep.order = TRUE,
  order.by = "degree",
  intersections = wanted_intersections,
  mainbar.y.label = "Intersection size (noncoding peaks)",
  sets.x.label = "Set size"
)

write.csv(df01, file.path(outdir, "atacseq_upset.csv"))
dev.off()

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)  # if not available, I give a no-patchwork option below
})

phases <- c("Early","Mid","Late")

# df01: data.frame with columns Early/Mid/Late as 0/1
stopifnot(all(phases %in% colnames(df01)))

df01 <- df01 %>%
  mutate(across(all_of(phases), as.integer))

# ---------- 1) set sizes ----------
set_sizes <- tibble::tibble(
  set = phases,
  size = c(sum(df01$Early == 1), sum(df01$Mid == 1), sum(df01$Late == 1))
)

# Force vertical order like UpSet (Early top, Late bottom) via factor levels
set_sizes$set <- factor(set_sizes$set, levels = c("Late","Mid","Early"))
set_sizes$set <- factor(set_sizes$set,
                        levels = c("Early", "Mid", "Late"))

p_sets <- ggplot(set_sizes, aes(x = -size, y = set)) +
  geom_col() +
  geom_text(aes(label = size),
            hjust = 1.1,
            size = 4) +
  scale_x_continuous(labels = function(x) abs(x)) +
  labs(x = "Set size", y = NULL) +
  theme_classic(base_size = 13)

ggsave(out_sets_pdf, p_sets, width = 5, height = 4)

# ---------- 2) exclusive intersection sizes in your exact order ----------
# Encode each peak into a membership pattern, like "100", "110", etc.
pattern <- paste0(df01$Early, df01$Mid, df01$Late)

# Map patterns to labels in the order you want:
# early; early+mid; mid; mid+late; late; late+early; all3
pattern_levels <- c("100","110","010","011","001","101","111")
pattern_labels <- c("Early",
                    "Early+Mid",
                    "Mid",
                    "Mid+Late",
                    "Late",
                    "Late+Early",
                    "Early+Mid+Late")

intersections <- tibble::tibble(pattern = pattern) %>%
  count(pattern, name = "size") %>%
  # keep only those patterns we care about (in that order)
  right_join(tibble::tibble(pattern = pattern_levels,
                            label = pattern_labels),
             by = "pattern") %>%
  mutate(size = replace_na(size, 0L),
         label = factor(label, levels = pattern_labels))

p_inters <- ggplot(intersections, aes(x = label, y = size)) +
  geom_col() +
  geom_text(aes(label = size),
            vjust = -0.3,
            size = 4) +
  expand_limits(y = max(intersections$size) * 1.1) +
  labs(x = NULL,
       y = "Intersection size (noncoding peaks)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---------- combine like an UpSet (set sizes on left, intersections on right) ----------
# Patchwork layout: put set sizes on the left and intersection bars on the right

ggsave(out_inters_pdf, p_inters, width = 12, height = 4)
# ===================== 3) HOMER ANNOTATION DISTRIBUTION (7 GROUPS) ===========
# Goal:
#   - assign each peak to one of 7 phase-membership categories
#   - collapse HOMER annotations into broad classes
#   - visualize annotation composition across phase categories

homer_tsv <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/homer_annotations/output/noncoding_OCR/Corces_noncoding_OCR.annotated.bed5.tsv"

out_anno_pdf <- file.path(outdir, "homer_annotation_distribution_by_phase_category_7groups_collapsed.pdf")
out_anno_csv <- file.path(outdir, "homer_annotation_distribution_by_phase_category_7groups_collapsed.csv")

message("[3/3] Joining HOMER annotations + collapsing categories + plotting...")

# --- read HOMER TSV ---
homer <- readr::read_tsv(homer_tsv, show_col_types = FALSE, progress = FALSE)
colnames(homer)[1]<-"PeakID"
# --- identify peak ID column ---
id_candidates <- c("PeakID", "peak_id", "name", "Name", "id", "ID")
id_col <- id_candidates[id_candidates %in% colnames(homer)][1]
if (is.na(id_col)) {
  stop(
    "Couldn't find a peak ID column in HOMER TSV.\n",
    "Run: colnames(homer) and tell me which column contains the peak name."
  )
}

# --- identify HOMER annotation column ---
anno_candidates <- c("Annotation", "annotation", "Detailed Annotation", "Detailed_Annotation")
anno_col <- anno_candidates[anno_candidates %in% colnames(homer)][1]
if (is.na(anno_col)) {
  stop(
    "Couldn't find HOMER annotation column.\n",
    "Run: colnames(homer) and tell me which column to use."
  )
}

# --- define 7 phase-membership categories ---
phase_cat_df <- phase_mat %>%
  transmute(
    peak_id,
    phase_cat = case_when(
      Early & !Mid & !Late ~ "Early_only",
      Mid   & !Early & !Late ~ "Mid_only",
      Late  & !Early & !Mid ~ "Late_only",
      Early & Mid   & !Late ~ "Early+Mid",
      Mid   & Late  & !Early ~ "Mid+Late",
      Early & Late  & !Mid ~ "Early+Late",
      Early & Mid   & Late  ~ "Early+Mid+Late",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(phase_cat)) %>%
  mutate(
    phase_cat = factor(
      phase_cat,
      levels = c(
        "Early_only",
        "Mid_only",
        "Late_only",
        "Early+Mid",
        "Mid+Late",
        "Early+Late",
        "Early+Mid+Late"
      )
    )
  )

# --- join phase categories with HOMER annotations ---
joined <- phase_cat_df %>%
  inner_join(
    homer %>% mutate(peak_id = .data[[id_col]]),
    by = "peak_id"
  ) %>%
  mutate(
    Annotation = as.character(.data[[anno_col]]),
    Annotation = if_else(is.na(Annotation) | Annotation == "", "Unannotated", Annotation)
  )

# --- COLLAPSE HOMER ANNOTATIONS (your logic, incorporated) ---
joined <- joined %>%
  mutate(
    AnnotationClass = case_when(
      str_detect(Annotation, "^intron")     ~ "intron",
      str_detect(Annotation, "^exon")       ~ "exon",
      str_detect(Annotation, "^promoter")   ~ "promoter-TSS",
      str_detect(Annotation, "^TTS")        ~ "TTS",
      str_detect(Annotation, "^Intergenic") ~ "Intergenic",
      str_detect(Annotation, "^UTR")        ~ "UTR",
      TRUE                                  ~ "Other"
    )
  )

# --- summarize distribution within each phase category ---
anno_dist <- joined %>%
  count(phase_cat, AnnotationClass, name = "n") %>%
  group_by(phase_cat) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup() %>%
  mutate(
    AnnotationClass = forcats::fct_reorder(AnnotationClass, n, .fun = sum)
  )

readr::write_csv(anno_dist, out_anno_csv)
anno_colors <- c(
  "promoter-TSS" = "#E69F00",  # orange
  "exon"         = "#56B4E9",  # sky blue
  "intron"       = "#009E73",  # bluish green
  "UTR"          = "#F0E442",  # yellow
  "Intergenic"   = "#0072B2",  # blue
  "TTS"          = "#D55E00",  # vermillion
  "Other"        = "#999999"   # grey
)

# --- plot stacked fraction bars ---
p_anno <- ggplot(anno_dist, aes(x = phase_cat, y = frac, fill = AnnotationClass)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = anno_colors) +
  labs(
    title = "Collapsed HOMER annotation composition across phase-membership categories",
    subtitle = "Annotations collapsed into promoter / intron / intergenic / etc.",
    x = NULL,
    y = "Fraction within category",
    fill = "Annotation class"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )


ggsave(out_anno_pdf, p_anno, width = 11, height = 6.5)

message("Section 3 done. Wrote:")
message(paste0("  - ", out_anno_pdf))
message(paste0("  - ", out_anno_csv))




# ---- Promoter trend across 7 phase bins (COUNTS on y-axis) ----
out_prom_pdf <- file.path(outdir, "promoter_counts_by_phase_category_7groups.pdf")
out_prom_csv <- file.path(outdir, "promoter_counts_by_phase_category_7groups.csv")

# Use the same promoter color as your stacked-bar palette
promoter_col <- unname(anno_colors["promoter-TSS"])
if (is.na(promoter_col)) stop("anno_colors does not contain a 'promoter-TSS' entry.")

prom_df <- joined %>%
  mutate(is_promoter = (AnnotationClass == "promoter-TSS")) %>%
  group_by(phase_cat) %>%
  summarise(
    n_total    = n(),
    n_promoter = sum(is_promoter, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    label_counts = paste0(n_promoter, "/", n_total)
  )

readr::write_csv(prom_df, out_prom_csv)

p_prom <- ggplot(prom_df, aes(x = phase_cat, y = n_promoter)) +
  geom_col(width = 0.82, fill = promoter_col) +
  geom_text(
    aes(label = label_counts),
    vjust = -0.35,
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.10))
  ) +
  labs(
    title = "Promoter counts across phase-membership bins",
    subtitle = "Label = n_promoter / n_total (per bin)",
    x = NULL,
    y = "Number of promoter peaks"
  ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(out_prom_pdf, p_prom, width = 10.5, height = 4.8)

message("Promoter count plot written:")
message(paste0("  - ", out_prom_pdf))
message(paste0("  - ", out_prom_csv))


# ===================== 4) Genes per 7 bins (HOMER) -> list -> GO =============
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(org.Dr.eg.db)     # change if you’re using another OrgDb
  library(AnnotationDbi)
})

go_outdir <- file.path(outdir, "GO_homerGenes_7bins")
dir.create(go_outdir, showWarnings = FALSE, recursive = TRUE)

# ---------- (A) choose gene column from HOMER join ----------
# Prefer Entrez IDs if you have them (best for org.Dr.eg.db GO)
gene_col<-"Entrez ID"
# Decide keyType based on gene column
# If you truly have Entrez IDs, use ENTREZID; otherwise you likely have SYMBOL
keyType_use <- if (gene_col == "Entrez ID") "ENTREZID" else "SYMBOL"
OrgDb_use <- org.Dr.eg.db
ont_use <- "BP"
min_genes <- 10

# ---------- (B) build named list of ENTREZ genes per 7 bins ----------
# Assumes gene_col == "Entrez ID"

genes_by_bin_df <- joined %>%
  group_by(phase_cat) %>%
  summarise(
    genes = list(
      sort(
        unique(
          na.omit(as.character(.data[[gene_col]]))
        )
      )
    ),
    .groups = "drop"
  ) %>%
  mutate(
    n_genes = lengths(genes)
  )

# Diagnostic: how many genes per bin
readr::write_csv(
  genes_by_bin_df,
  file.path(go_outdir, "gene_counts_by_bin.csv")
)

# Convert to named list (for clusterProfiler)
genes_by_bin <- genes_by_bin_df$genes
names(genes_by_bin) <- as.character(genes_by_bin_df$phase_cat)

# Optional sanity check
print(genes_by_bin_df %>% dplyr::select(phase_cat, n_genes))

# Save a quick diagnostic table
readr::write_csv(genes_by_bin_df, file.path(go_outdir, "gene_counts_by_bin.csv"))

# Convert to named list
genes_by_bin <- genes_by_bin_df$genes
names(genes_by_bin) <- as.character(genes_by_bin_df$phase_cat)

# Write each bin’s gene list
for (nm in names(genes_by_bin)) {
  writeLines(genes_by_bin[[nm]], file.path(go_outdir, paste0("genes_", nm, "_", keyType_use, ".txt")))
}

# ---------- (D) run enrichGO per bin (ENTREZ only) ----------
run_enrichGO_one <- function(gene_vec, bin_label) {
  gene_vec <- unique(na.omit(gene_vec))
  
  if (length(gene_vec) < min_genes) {
    message("Bin ", bin_label, ": only ", length(gene_vec), " genes (<", min_genes, "); skipping.")
    return(NULL)
  }
  
  clusterProfiler::enrichGO(
    gene          = gene_vec,
    OrgDb         = OrgDb_use,
    keyType       = "SYMBOL",
    ont           = ont_use,
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}
go_list <- lapply(names(genes_by_bin), function(nm) run_enrichGO_one(genes_by_bin[[nm]], nm))
names(go_list) <- names(genes_by_bin)


# Save per-bin results + dotplots
for (nm in names(go_list)) {
  eg <- go_list[[nm]]
  if (is.null(eg)) next
  eg_df <- as.data.frame(eg)
  if (nrow(eg_df) == 0) next
  
  readr::write_csv(eg_df, file.path(go_outdir, paste0("enrichGO_", ont_use, "_", nm, ".csv")))
  
  pdf(file.path(go_outdir, paste0("dotplot_enrichGO_", ont_use, "_", nm, ".pdf")), width = 9, height = 10)
  print(dotplot(eg, showCategory = 20) + ggtitle(paste0("GO ", ont_use, ": HOMER genes (", nm, ")")))
  dev.off()
}

# ---------- (E) optional: compareCluster across bins ----------
# Use ENTREZ lists for compareCluster
gene_list_for_compare <- genes_by_bin

if (keyType_use == "SYMBOL") {
  gene_list_for_compare <- lapply(gene_list_for_compare, function(sym) {
    mapped <- suppressWarnings(
      AnnotationDbi::select(OrgDb_use, keys = sym, keytype = "SYMBOL", columns = "ENTREZID")
    )
    unique(na.omit(mapped$ENTREZID))
  })
}

gene_list_for_compare <- gene_list_for_compare[lengths(gene_list_for_compare) >= min_genes]

if (length(gene_list_for_compare) >= 2) {
  cc <- compareCluster(
    geneCluster   = gene_list_for_compare,
    fun           = "enrichGO",
    OrgDb         = OrgDb_use,
    keyType       = "ENTREZID",
    ont           = ont_use,
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  
  readr::write_csv(as.data.frame(cc), file.path(go_outdir, "compareCluster_GO_BP.csv"))
  
  pdf(file.path(go_outdir, "compareCluster_dotplot_GO_BP.pdf"), width = 11, height = 7)
  print(dotplot(cc, showCategory = 15) + ggtitle("GO BP across 7 phase bins (HOMER genes)"))
  dev.off()
} else {
  message("Not enough bins with >= ", min_genes, " genes for compareCluster.")
}

message("Section 4 done. Outputs in: ", go_outdir)

