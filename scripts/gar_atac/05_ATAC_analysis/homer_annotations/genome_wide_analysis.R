#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
})

# ============================== CONFIG =======================================
ann_path <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/homer_annotations/output/full_OCR/Corces_all_OCR.annotated.bed5.tsv"
outdir   <- "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/homer_annotations/figures"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Plot settings
base_size <- 13

# =========================== HELPER FUNCTIONS =================================
# Find a column by (case-insensitive) regex; error if not found
pick_col <- function(df, pattern, label = pattern) {
  hits <- grep(pattern, names(df), ignore.case = TRUE, value = TRUE)
  if (length(hits) == 0) stop("Could not find column matching: ", label)
  hits[1]
}

# Parse numeric safely (handles "NA", "", etc.)
numify <- function(x) suppressWarnings(as.numeric(x))

# ============================== READ DATA ====================================
# annotatePeaks.pl output is tab-delimited; first line is header
df_raw <- readr::read_tsv(
  ann_path,
  comment = "#",
  show_col_types = FALSE,
  progress = FALSE
)

# Identify key columns robustly across HOMER variants
col_peakid   <- pick_col(df_raw, "^PeakID\\b", "PeakID")
col_score    <- pick_col(df_raw, "^(Peak\\s*Score|Score)\\b", "Peak Score")
col_annot    <- pick_col(df_raw, "^Annotation\\b", "Annotation")
col_dist_tss <- pick_col(df_raw, "Distance\\s*to\\s*TSS", "Distance to TSS")

# HOMER sometimes uses "Entrez ID" but in non-models it may be blank or non-entrez.
# We will:
# 1) prefer "Entrez ID" if present
# 2) otherwise fall back to "Gene Name"
col_entrez <- {
  hits <- grep("^Entrez\\s*ID\\b", names(df_raw), ignore.case = TRUE, value = TRUE)
  if (length(hits) > 0) hits[1] else NA_character_
}
col_gene <- {
  hits <- grep("^Gene\\s*Name\\b", names(df_raw), ignore.case = TRUE, value = TRUE)
  if (length(hits) > 0) hits[1] else NA_character_
}

df <- df_raw %>%
  transmute(
    PeakID         = .data[[col_peakid]],
    PeakScore      = numify(.data[[col_score]]),
    Annotation     = as.character(.data[[col_annot]]),
    DistToTSS      = numify(.data[[col_dist_tss]]),
    AbsDistToTSS   = abs(numify(.data[[col_dist_tss]])),
    EntrezID_raw   = if (!is.na(col_entrez)) as.character(.data[[col_entrez]]) else NA_character_,
    GeneName_raw   = if (!is.na(col_gene))   as.character(.data[[col_gene]])   else NA_character_
  ) %>%
  mutate(
    # Prefer Entrez ID if it looks present; otherwise use Gene Name as grouping key.
    GeneKey = case_when(
      !is.na(EntrezID_raw) & EntrezID_raw != "" & EntrezID_raw != "NA" ~ EntrezID_raw,
      !is.na(GeneName_raw) & GeneName_raw != "" & GeneName_raw != "NA" ~ GeneName_raw,
      TRUE ~ NA_character_
    ),
    Annotation = replace_na(Annotation, "Unannotated")
  )

# Optional: keep only NC_ chromosomes if you want (your examples are NC_*)
df <- df %>%
  filter(str_detect(PeakID, "^NC_"))

# Write cleaned table for downstream use
readr::write_tsv(df, file.path(outdir, "homer_annotations.cleaned.tsv"))

# ============================== (1) PEAK SCORE DISTRIBUTION ==================
p_score <- ggplot(df %>% filter(!is.na(PeakScore)), aes(x = PeakScore)) +
  geom_histogram(bins = 60) +
  labs(
    title = "Peak score distribution",
    x = "Peak Score",
    y = "Number of peaks"
  ) +
  theme_classic(base_size = base_size)

ggsave(file.path(outdir, "01_peak_score_hist.png"), p_score, width = 7.5, height = 4.5, dpi = 300)

# ============================== (2) ANNOTATION DISTRIBUTION ===================
library(scales)

ann_counts <- df %>%
  mutate(
    AnnotationClass = case_when(
      str_detect(Annotation, regex("^Intergenic", ignore_case = TRUE)) ~ "Intergenic",
      str_detect(Annotation, regex("^promoter",  ignore_case = TRUE)) ~ "Promoter-TSS",
      str_detect(Annotation, regex("^exon",      ignore_case = TRUE)) ~ "Exon",
      str_detect(Annotation, regex("^intron",    ignore_case = TRUE)) ~ "Intron",
      str_detect(Annotation, regex("^UTR",       ignore_case = TRUE)) ~ "UTR",
      str_detect(Annotation, regex("^TTS",       ignore_case = TRUE)) ~ "TTS",
      TRUE ~ "Other"
    )
  ) %>%
  count(AnnotationClass, name = "n") %>%
  mutate(frac = n / sum(n)) %>%
  arrange(desc(n)) %>%
  mutate(
    AnnotationClass = factor(AnnotationClass, levels = AnnotationClass),
    legend_label = paste0(AnnotationClass, " (", percent(frac, accuracy = 0.1), ")"),
    ymax = cumsum(frac),
    ymin = lag(ymax, default = 0),
    ymid = (ymin + ymax) / 2,
    pct_label = percent(frac, accuracy = 0.1)
  )

# Darkest color = largest category; lightest color = smallest category
rank_cols <- colorRampPalette(
  c("#1F5A91", "#4F8BC2", "#8DB8DE", "#C9DCF0", "#EEF4FB", "#F8F6F1")
)(nrow(ann_counts))

names(rank_cols) <- as.character(ann_counts$AnnotationClass)

# Choose label color by fill brightness
# Darkest color = largest category; lightest color = smallest category
rank_cols <- colorRampPalette(
  c("#1F5A91", "#4F8BC2", "#8DB8DE", "#C9DCF0", "#EEF4FB", "#F8F6F1")
)(nrow(ann_counts))

names(rank_cols) <- as.character(ann_counts$AnnotationClass)

# Simple label colors; no RGB calculation
# First two categories are darkest, so use white labels.
# Remaining categories are lighter, so use black labels.
ann_counts <- ann_counts %>%
  mutate(
    color_rank = row_number(),
    label_color = if_else(color_rank <= 2, "white", "black")
  )

p_annot <- ggplot(
  ann_counts,
  aes(x = 2, y = frac, fill = AnnotationClass)
) +
  geom_col(width = 0.78, color = "white", linewidth = 1.0) +

  coord_polar(theta = "y", start = 0, clip = "off") +

  # Controls donut hole and outer whitespace
  xlim(0.85, 2.65) +

  scale_fill_manual(
    values = rank_cols,
    labels = ann_counts$legend_label,
    breaks = as.character(ann_counts$AnnotationClass)
  ) +
  scale_color_identity() +

  theme_void(base_size = base_size) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),

    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(
      size = 11.5,
      color = "#4D5B6A",
      hjust = 0.5,
      margin = margin(b = 12)
    ),

    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.height = grid::unit(0.7, "cm"),
    legend.key.width = grid::unit(0.7, "cm"),
    legend.spacing.y = grid::unit(0.12, "cm"),

    plot.margin = margin(16, 24, 16, 16)
  )

ggsave(
  file.path(outdir, "02_annotation_distribution_gar_pie.png"),
  p_annot,
  width = 7.8,
  height = 5.2,
  dpi = 300,
  bg = "white"
)
# ============================== (3) ABS DISTANCE TO TSS BINS ==================


dist_bins <- df %>%
  filter(!is.na(AbsDistToTSS)) %>%
  mutate(
    DistBin = case_when(
      AbsDistToTSS <= 1000   ~ "0–1 kb",
      AbsDistToTSS <= 2000   ~ "1–2 kb",
      AbsDistToTSS <= 3000   ~ "2–3 kb",
      AbsDistToTSS <= 4000   ~ "3–4 kb",
      AbsDistToTSS <= 5000   ~ "4–5 kb",
      AbsDistToTSS <= 10000  ~ "5–10 kb",
      AbsDistToTSS <= 20000  ~ "10–20 kb",
      TRUE                   ~ ">20 kb"
    ),
    DistBin = factor(
      DistBin,
      levels = c(
        "0–1 kb", "1–2 kb", "2–3 kb",
        "3–4 kb", "4–5 kb", "5–10 kb","10–20 kb", ">20 kb"
      )
    )
  ) %>%
  count(DistBin, name = "n") %>%
  mutate(frac = n / sum(n))

p_dist <- ggplot(dist_bins, aes(x = DistBin, y = n, group = 1)) +
  geom_point(size = 4) +
  geom_line() +
  labs(
    title = "Absolute distance to TSS (binned)",
    x = "Absolute distance to TSS bin",
    y = "Number of peaks"
  ) +
  theme_classic(base_size = base_size)

ggsave(
  file.path(outdir, "03_abs_distance_to_TSS_bins.png"),
  p_dist,
  width = 6.5,
  height = 4.5,
  dpi = 300
)

# ============================== (4) PEAKS PER GENE DISTRIBUTION ================
# Group by "GeneKey" (Entrez ID if present; else Gene Name)
peaks_per_gene <- df %>%
  filter(!is.na(GeneKey) & GeneKey != "") %>%
  count(GeneKey, name = "n_peaks") %>%
  arrange(desc(n_peaks))

readr::write_tsv(peaks_per_gene, file.path(outdir, "04_peaks_per_gene.tsv"))

p_ppg <- ggplot(
  peaks_per_gene %>% filter(n_peaks <= 50),
  aes(x = n_peaks)
) +
  geom_histogram(bins = 50) +
  labs(
    title = "Distribution of genes by number of peaks",
    x = "Number of peaks assigned to gene (≤ 50)",
    y = "Number of genes"
  ) +
  theme_classic(base_size = base_size)

ggsave(file.path(outdir, "04_peaks_per_gene_hist.png"), p_ppg, width = 7.5, height = 4.5, dpi = 300)
genes_gt40 <- peaks_per_gene %>%
  filter(n_peaks > 40) %>%
  arrange(desc(n_peaks))

genes_gt40
# Also a log-scaled version (often helpful if long-tailed)
p_ppg_log <- ggplot(peaks_per_gene, aes(x = n_peaks)) +
  geom_histogram(bins = 50) +
  scale_x_log10() +
  labs(
    title = "Distribution of genes by number of peaks (log10 x-axis)",
    x = "Number of peaks per gene (log10 scale)",
    y = "Number of genes"
  ) +
  theme_classic(base_size = base_size)

ggsave(file.path(outdir, "04_peaks_per_gene_hist_logx.png"), p_ppg_log, width = 7.5, height = 4.5, dpi = 300)

# ============================== SUMMARY PRINT =================================
cat("\n[DONE]\n")
cat("Input:  ", ann_path, "\n")
cat("Output: ", normalizePath(outdir), "\n\n")

cat("Rows (after NC_ filter): ", nrow(df), "\n")
cat("Peaks with PeakScore:    ", sum(!is.na(df$PeakScore)), "\n")
cat("Peaks with DistToTSS:    ", sum(!is.na(df$DistToTSS)), "\n")
cat("Peaks with GeneKey:      ", sum(!is.na(df$GeneKey) & df$GeneKey != ""), "\n")
cat("Unique GeneKey:          ", n_distinct(df$GeneKey[!is.na(df$GeneKey) & df$GeneKey != ""]), "\n\n")

