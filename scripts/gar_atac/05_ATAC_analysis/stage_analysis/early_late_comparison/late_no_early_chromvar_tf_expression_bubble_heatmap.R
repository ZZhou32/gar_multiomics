library(tidyverse)
eggnog_csv<-read_csv("/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output/mfuzz_vst_eggnog_combined.csv")
late_no_early<-read_tsv("/mnt/research/FishEvoDevoGeno/gar_multiomics/output/chromvar_peak_set_enrichment/mean_deviation_z_by_stage_late_no_early.tsv")
late_no_early %>% group_by(name) %>%
  arrange(mean_stage_mean_deviation_z)
sum(unique(top30_early_no_late_by_name$name) %in% eggnog_csv$final_mapped_gene)

stage_cols <- c(
  "21-22", "22-23", "24-25", "25-26", "27-28",
  "28-29", "30-31", "31-32", "32-33", "33-34"
)

late_no_early <- late_no_early %>%
  rowwise() %>%
  mutate(
    stage_max = max(c_across(all_of(stage_cols)), na.rm = TRUE),
    stage_min = min(c_across(all_of(stage_cols)), na.rm = TRUE),
    abs_max_min = abs(stage_max - stage_min)
  ) %>%
  ungroup() %>%
  arrange(desc(abs_max_min))



# Optional: fix stage names if these were accidental
# eggnog_csv <- eggnog_csv %>%
#   rename_with(~ str_replace(.x, "st_25_25", "st_25_26")) %>%
#   rename_with(~ str_replace(.x, "st_29_29", "st_28_29"))

# Detect replicate columns like st_21_22_1_, st_21_22_2_, st_21_22_3_
rep_cols <- grep("^st_[0-9]+_[0-9]+_[123]_$", names(eggnog_csv), value = TRUE)

# Extract stage names: st_21_22_1_ -> st_21_22
stage_names <- rep_cols %>%
  str_remove("_[123]_$") %>%
  unique()

# Remove old mean/z columns if script is rerun
old_added_cols <- c(
  paste0(stage_names, "_RNA_mean"),
  paste0(stage_names, "_RNA_z")
)

eggnog_csv <- eggnog_csv %>%
  select(-any_of(old_added_cols))

# Make sure replicate columns are numeric
eggnog_csv <- eggnog_csv %>%
  mutate(across(all_of(rep_cols), as.numeric))

# Calculate stage means
stage_mean_df <- lapply(stage_names, function(st) {
  cols <- grep(paste0("^", st, "_[123]_$"), names(eggnog_csv), value = TRUE)
  
  tibble(
    !!paste0(st, "_RNA_mean") := rowMeans(
      eggnog_csv[, cols, drop = FALSE],
      na.rm = TRUE
    )
  )
}) %>%
  bind_cols()

# Calculate row-wise z-scores across stage means
stage_mean_mat <- as.matrix(stage_mean_df)

row_z_mat <- t(apply(stage_mean_mat, 1, function(x) {
  m <- mean(x, na.rm = TRUE)
  s <- sd(x, na.rm = TRUE)
  
  if (is.na(s) || s == 0) {
    rep(0, length(x))
  } else {
    (x - m) / s
  }
}))

colnames(row_z_mat) <- str_replace(
  colnames(stage_mean_df),
  "_RNA_mean$",
  "_RNA_z"
)

row_z_df <- as_tibble(row_z_mat)

# Add the new columns back to eggnog_csv
eggnog_csv <- bind_cols(
  eggnog_csv,
  stage_mean_df,
  row_z_df
)
colnames(eggnog_csv)[76]<-"st_25_26_RNA_z"
colnames(eggnog_csv)[78]<-"st_28_29_RNA_z"

top10_late_no_early_by_name <- late_no_early %>%
  group_by(name) %>%
  slice_max(order_by = abs_max_min, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  slice_max(order_by = abs_max_min, n = 10, with_ties = FALSE) %>%
  arrange(desc(abs_max_min))
top10_early_no_late_by_name$gene_name_to_match<-c("CTCF","RXRB","NR2F6","RXRA","RXRG","THRB","	
PPARD","NR2F1","NR2C2","NR4A1")
merged_top10_early_no_late_by_name<-left_join(top10_early_zno_late_by_name,eggnog_csv,by=c("gene_name_to_match"="final_mapped_gene"))
##top10_early_no_late_by_name<-top10_early_no_late_by_name[-7,] #get rid of PPARD that has no expressions
# ---------------------------
# 1. Define stage order
# ---------------------------
stage_order <- c("21-22", "22-23", "24-25", "25-26", "27-28",
                 "28-29", "30-31", "31-32", "32-33", "33-34")
# ---------------------------
# 2. Accessibility / motif deviation long table
#    dot size will come from these values
# ---------------------------
acc_long <- top10_early_no_late_by_name %>%
  select(gene_name_to_match, all_of(stage_order)) %>%
  pivot_longer(
    cols = all_of(stage_order),
    names_to = "stage",
    values_to = "deviation_score"
  ) %>%
  mutate(
    stage = factor(stage, levels = stage_order),
    gene_name_to_match = factor(
      gene_name_to_match,
      levels = rev(top10_early_no_late_by_name$gene_name_to_match)
    )
  )

# ---------------------------
# 3. RNA z-score long table
#    color will come from these values
# ---------------------------
rna_stage_cols <- c(
  "st_21_22_RNA_z", "st_22_23_RNA_z", "st_24_25_RNA_z", "st_25_26_RNA_z", "st_27_28_RNA_z",
  "st_28_29_RNA_z", "st_30_31_RNA_z", "st_31_32_RNA_z", "st_32_33_RNA_z", "st_33_34_RNA_z"
)

# RNA z-score columns from previous script
rna_stage_cols <- grep(
  "^st_[0-9]+_[0-9]+_RNA_z$",
  colnames(merged_top10_early_no_late_by_name),
  value = TRUE
)

rna_long <- merged_top10_early_no_late_by_name %>%
  select(gene_name_to_match, all_of(rna_stage_cols)) %>%
  pivot_longer(
    cols = all_of(rna_stage_cols),
    names_to = "stage",
    values_to = "RNA_z"
  ) %>%
  mutate(
    stage = str_remove(stage, "^st_"),
    stage = str_remove(stage, "_RNA_z$"),
    stage = str_replace_all(stage, "_", "-")
  ) %>%
  group_by(gene_name_to_match, stage) %>%
  summarise(
    RNA_z = mean(RNA_z, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    stage = factor(stage, levels = stage_order),
    gene_name_to_match = factor(
      gene_name_to_match,
      levels = rev(top10_early_no_late_by_name$gene_name_to_match)
    )
  )
# ---------------------------
# 4. Join accessibility + RNA
# ---------------------------
plot_df <- acc_long %>%
  left_join(rna_long, by = c("gene_name_to_match", "stage")) %>%
  mutate(
    size_score = deviation_score   # use absolute value for dot size
  )

# ---------------------------
# 5. Bubble heatmap
# ---------------------------
p <- ggplot(plot_df, aes(x = stage, y = gene_name_to_match)) +
  geom_point(aes(size = size_score, color = RNA_z), alpha = 0.9) +
  scale_size_continuous(
    name = "Accessible deviation",
    range = c(1, 10)
  ) +
  scale_color_gradient2(
    name = "RNA z-score",
    low = "royalblue3",
    mid = "grey95",
    high = "firebrick2",
    midpoint = 0
  ) +
  labs(
    x = "Stage",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(face = "italic"),
    legend.position = "right"
  )
