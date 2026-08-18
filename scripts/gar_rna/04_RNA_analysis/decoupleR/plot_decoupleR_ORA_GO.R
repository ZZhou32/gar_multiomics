suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# ----------------------------
# Config
# ----------------------------

args <- commandArgs(trailingOnly = TRUE)

infile <- ifelse(
  length(args) >= 1,
  args[1],
  "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/output/decoupleR/decoupleR_ORA_GO_by_mfuzz_cluster_long.csv"
)

outdir <- ifelse(
  length(args) >= 2,
  args[2],
  "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/output/decoupleR/GO_term"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Read + validate
# ----------------------------

df <- read.csv(infile, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("source", "condition", "score", "p_value")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

plot_df <- df %>%
  filter(!is.na(source), !is.na(condition), !is.na(score), !is.na(p_value)) %>%
  mutate(
    p_value = pmax(p_value, 1e-300),
    neg_log10_p = -log10(p_value)
  )

if (nrow(plot_df) == 0) {
  stop("No valid rows found after filtering NA values.")
}

# ----------------------------
# 1) Top GO terms per cluster (barplots)
# ----------------------------

top_n <- 15

top_by_condition <- plot_df %>%
  group_by(condition) %>%
  arrange(p_value, desc(score), .by_group = TRUE) %>%
  slice_head(n = top_n) %>%
  ungroup()

p_bar <- ggplot(
  top_by_condition,
  aes(x = reorder(source, neg_log10_p), y = neg_log10_p, fill = score)
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~condition, scales = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0) +
  labs(
    title = paste0("Top ", top_n, " GO terms per cluster"),
    x = "GO term",
    y = "-log10(p_value)",
    fill = "score"
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

ggsave(
  filename = file.path(outdir, "decoupleR_ORA_GO_top_terms_by_condition_barplot.png"),
  plot = p_bar,
  width = 14,
  height = 10,
  dpi = 300
)

# ----------------------------
# 2) Heatmap across clusters
# ----------------------------
# Keep GO terms that are strongest overall across conditions.

top_terms_global <- plot_df %>%
  group_by(source) %>%
  summarise(best_neg_log10_p = max(neg_log10_p), .groups = "drop") %>%
  arrange(desc(best_neg_log10_p)) %>%
  slice_head(n = 40) %>%
  pull(source)

heat_df <- plot_df %>%
  filter(source %in% top_terms_global) %>%
  mutate(
    source = factor(source, levels = rev(unique(top_terms_global))),
    condition = factor(condition, levels = sort(unique(condition)))
  )

p_heat <- ggplot(heat_df, aes(x = condition, y = source, fill = neg_log10_p)) +
  geom_tile(color = "grey85", linewidth = 0.2) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08306B") +
  labs(
    title = "GO ORA significance heatmap (top 40 GO terms)",
    x = "Cluster",
    y = "GO term",
    fill = "-log10(p_value)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 7),
    plot.title = element_text(face = "bold")
  )

ggsave(
  filename = file.path(outdir, "decoupleR_ORA_GO_heatmap_top40.png"),
  plot = p_heat,
  width = 9,
  height = 12,
  dpi = 300
)

# ----------------------------
# Save plotting tables
# ----------------------------

write_csv(
  as.data.frame(top_by_condition),
  file.path(outdir, "decoupleR_ORA_GO_top_terms_by_condition_table.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(heat_df),
  file.path(outdir, "decoupleR_ORA_GO_heatmap_top40_table.csv"),
  row.names = FALSE
)

message("Done. Plots saved in: ", outdir)
