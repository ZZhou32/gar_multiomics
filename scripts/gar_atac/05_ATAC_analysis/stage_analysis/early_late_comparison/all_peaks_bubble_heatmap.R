library(tidyverse)
eggnog_csv<-read_csv("/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output/mfuzz_vst_eggnog_combined.csv")
all_peaks<-read_tsv("/mnt/research/FishEvoDevoGeno/gar_multiomics/output/chromvar_all_noncoding/mean_deviation_z_by_stage_all_noncoding.tsv")

stage_cols <- c(
  "21-22", "22-23", "24-25", "25-26", "27-28",
  "28-29", "30-31", "31-32", "32-33", "33-34"
)

all_peaks <- all_peaks %>%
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

top10_all_peaks_by_name <- all_peaks %>%
  group_by(name) %>%
  slice_max(order_by = abs_max_min, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  slice_max(order_by = abs_max_min, n = 30, with_ties = FALSE) %>%
  arrange(desc(abs_max_min))

motfis_to_save<-c("RARB","RXRA","RXRB","RXRG","THRB","	
PPARD","NEUROD1","NEUROD2","NFIX","NFIC","NFIB","FOS","JUNB",
"JUND","BAT3","SOX9","SOX11","TCF7L2","TCF7L1","NR2F6","NR2F1","NR4A1","ESRRA","ESRRB","CTCF","GATA2","GATA4","TBX18","TBX3","TBX15","HOXB3")

motif_order_top_to_bottom <- c(

  "ESRRA",
  "NR2F6",
  "TCF7L1",
  "NR4A1",
  "NR2F1",
  "TBX3",
  "TBX18",
  "ESRRB",
  "RXRG",
  "JUND",
  "NFIX",
  "NFIB",
  "NFIC",
  
  "HOXB3",
  "SOX9",
  "TCF7L2",
  "RARB",
  "RXRB",
  "TBX15",
  "THRB",
  "GATA4",
  "FOS",
  "JUNB",
  "CTCF",
  "GATA2"
)
sum(all_peaks$name%in%motfis_to_save)

all_peaks_motifs_to_save<-all_peaks%>%filter(name%in%motfis_to_save)


merged_all_peaks_by_name<-left_join(all_peaks_motifs_to_save,eggnog_csv,by=c("name"="final_mapped_gene"))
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
acc_long <- merged_all_peaks_by_name %>%
  select(name, all_of(stage_order)) %>%
  pivot_longer(
    cols = all_of(stage_order),
    names_to = "stage",
    values_to = "deviation_score"
  ) %>%
  mutate(
    stage = factor(stage, levels = stage_order),
    name = factor(name,levels=motfis_to_save)
      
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
  colnames(merged_all_peaks_by_name),
  value = TRUE
)

rna_long <- merged_all_peaks_by_name %>%
  select(name, all_of(rna_stage_cols)) %>%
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
  group_by(name, stage) %>%
  summarise(
    RNA_z = mean(RNA_z, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    stage = factor(stage, levels = stage_order),
    name = factor(name,levels=motfis_to_save)
  )
# ---------------------------
# 4. Join accessibility + RNA
# ---------------------------
plot_df <- acc_long %>%
  left_join(rna_long, by = c("name", "stage")) %>%
  mutate(
    size_score = deviation_score + 50  
  )

plot_df <- plot_df %>%
  mutate(
    size_score = pmax(deviation_score, 0),name = factor(name, levels = rev(motif_order_top_to_bottom))
  )
# ---------------------------
# 5. Bubble heatmap
# ---------------------------
p <- ggplot(plot_df, aes(x = stage, y = name)) +
  geom_point(aes(size = size_score, color = RNA_z), alpha = 0.85) +
  scale_size_continuous(
    name = "Accessible deviation",
    range = c(0.6, 10),
    limits = c(0, max(plot_df$size_score, na.rm = TRUE))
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
p



#### no filtering
# ---------------------------
# 1. Define stage order
# ---------------------------
stage_order <- c(
  "21-22", "22-23", "24-25", "25-26", "27-28",
  "28-29", "30-31", "31-32", "32-33", "33-34"
)

# ---------------------------
# 2. Keep one accessibility row per motif
#    Use the row with the largest dynamic range if duplicated
# ---------------------------
all_peaks_one_per_motif <- all_peaks %>%
  group_by(name) %>%
  slice_max(order_by = abs_max_min, n = 1, with_ties = FALSE) %>%
  ungroup()

# ---------------------------
# 3. Accessibility / motif deviation long table
# ---------------------------
acc_long <- all_peaks_one_per_motif %>%
  select(name, all_of(stage_order)) %>%
  pivot_longer(
    cols = all_of(stage_order),
    names_to = "stage",
    values_to = "deviation_score"
  ) %>%
  mutate(
    stage = factor(stage, levels = stage_order)
  )

# ---------------------------
# 4. RNA z-score long table
#    Summarise first because eggnog_csv may have duplicate mapped genes
# ---------------------------
rna_stage_cols <- grep(
  "^st_[0-9]+_[0-9]+_RNA_z$",
  colnames(eggnog_csv),
  value = TRUE
)

rna_long <- eggnog_csv %>%
  filter(final_mapped_gene %in% all_peaks_one_per_motif$name) %>%
  select(final_mapped_gene, all_of(rna_stage_cols)) %>%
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
  group_by(final_mapped_gene, stage) %>%
  summarise(
    RNA_z = mean(RNA_z, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(name = final_mapped_gene) %>%
  mutate(
    stage = factor(stage, levels = stage_order)
  )

# ---------------------------
# 5. Join accessibility + RNA
#    Keep all motifs, even if RNA is missing
# ---------------------------
plot_df <- acc_long %>%
  left_join(rna_long, by = c("name", "stage")) %>%
  mutate(
    size_score = pmax(deviation_score, 0)
  )
p <- ggplot(plot_df, aes(x = stage, y = name)) +
  geom_point(aes(size = size_score, color = RNA_z), alpha = 0.9) +
  scale_size_continuous(
    name = "Accessible deviation",
    range = c(0.6, 10),
    limits = c(0, max(plot_df$size_score, na.rm = TRUE))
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
p
write.csv(plot_df,"all_motifs.csv")
