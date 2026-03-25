#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

outdir <- "result/composition_analysis/00_quality_control"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

cat("[S1 QC] Generating Supplementary Figure S1 panels...\n")

# ---------------------------------------------------------------------
# Load QC summaries, metadata, and diversity indices
# ---------------------------------------------------------------------

qc_sum <- read.table(
  "result/qc/sum.txt", header = TRUE, sep = "\t",
  check.names = TRUE, stringsAsFactors = FALSE
)
colnames(qc_sum)[1] <- "sample_id"
qc_sum$raw_reads <- qc_sum[[2]]
qc_sum$nonhost_reads <- qc_sum[[3]]

meta <- read.csv("metadata_clinical.csv", stringsAsFactors = FALSE)
alpha <- read.csv(
  "result/vmgc_diversity_analysis/data/alpha_diversity_indices.csv",
  stringsAsFactors = FALSE
)

# Harmonise key fields
alpha_df <- alpha %>%
  transmute(
    sample_id,
    participant_id,
    timepoint,
    timepoint_label = paste0("T", timepoint),
    shannon,
    pregnancy_outcome = pregnancy_outcome,
    raw_r1_size_mb
  )

# ---------------------------------------------------------------------
# Panel A & D: approximate total read counts from raw size (MB)
# ---------------------------------------------------------------------

scaling_df <- meta %>%
  select(sample_id, raw_r1_size_mb) %>%
  inner_join(qc_sum %>% select(sample_id, raw_reads), by = "sample_id") %>%
  filter(raw_r1_size_mb > 0, raw_reads > 0)

reads_per_mb <- median(scaling_df$raw_reads / scaling_df$raw_r1_size_mb, na.rm = TRUE)
cat("Estimated reads per MB from QC subset:", round(reads_per_mb, 1), "\n")

alpha_df <- alpha_df %>%
  mutate(
    total_reads = raw_r1_size_mb * reads_per_mb,
    total_reads_millions = total_reads / 1e6,
    log10_total_reads = log10(total_reads)
  )

# Panel A: Read depth distribution by timepoint
pA <- ggplot(alpha_df,
             aes(x = factor(timepoint_label, levels = paste0("T", 1:6)),
                 y = total_reads_millions)) +
  geom_boxplot(outlier.shape = NA, fill = "#4DBBD5", alpha = 0.7) +
  geom_jitter(width = 0.15, size = 0.7, alpha = 0.4) +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "red") +
  labs(x = "Timepoint", y = "Total reads (Millions)",
       title = "Sequencing depth across timepoints") +
  theme_bw() +
  theme(
    axis.text = element_text(color = "black", size = 7),
    axis.title = element_text(size = 8),
    plot.title = element_text(size = 9, hjust = 0.5)
  )

ggsave(file.path(outdir, "QC_read_depth_boxplot.pdf"),
       pA, width = 8, height = 6, units = "cm")

# ---------------------------------------------------------------------
# Panel B: Host DNA removal efficiency (subset with QC logs)
# ---------------------------------------------------------------------

qc_eff <- qc_sum %>%
  mutate(
    host_reads = pmax(raw_reads - nonhost_reads, 0),
    microbial_pct = pmax(nonhost_reads / raw_reads * 100, 0),
    host_pct = 100 - microbial_pct
  ) %>%
  select(sample_id, raw_reads, host_reads, microbial_pct, host_pct) %>%
  inner_join(meta %>% select(sample_id, timepoint), by = "sample_id") %>%
  mutate(timepoint_label = paste0("T", timepoint))

qc_long <- qc_eff %>%
  select(sample_id, timepoint_label, host_pct, microbial_pct) %>%
  pivot_longer(cols = c(host_pct, microbial_pct),
               names_to = "component", values_to = "pct") %>%
  mutate(
    component = recode(component,
                       host_pct = "Host reads",
                       microbial_pct = "Microbial reads"),
    component = factor(component, levels = c("Host reads", "Microbial reads"))
  )

mean_host_removal <- qc_eff %>%
  summarise(rate = 100 * mean(host_reads / raw_reads, na.rm = TRUE)) %>%
  pull(rate)

pB <- ggplot(qc_long,
             aes(x = sample_id, y = pct, fill = component)) +
  geom_col(width = 0.8) +
  facet_grid(~ timepoint_label, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Host reads" = "grey70",
                               "Microbial reads" = "#4575B4"),
                    name = NULL) +
  labs(x = "Samples (grouped by timepoint)", y = "Read proportion (%)",
       title = sprintf("Host DNA removal efficiency (mean host removal = %.1f%%)",
                       mean_host_removal)) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black", size = 6),
    axis.title = element_text(size = 8),
    strip.text = element_text(size = 7),
    legend.position = "top",
    plot.title = element_text(size = 9, hjust = 0.5)
  )

ggsave(file.path(outdir, "QC_host_removal_efficiency.pdf"),
       pB, width = 12, height = 6, units = "cm")

# ---------------------------------------------------------------------
# Panel C: Species detection heatmap (top 30 by detection rate)
# ---------------------------------------------------------------------

abundance <- read.csv(
  "result/vmgc_analysis/data/vmgc_prokaryote_fungal_relabun.csv",
  row.names = 1, check.names = FALSE
)

samples_in_alpha <- intersect(colnames(abundance), alpha_df$sample_id)
abundance <- abundance[, samples_in_alpha, drop = FALSE]

det_matrix <- abundance > 0

taxon_df <- tibble(taxon_id = rownames(abundance)) %>%
  mutate(taxon_kingdom = taxon_id) %>%
  separate(taxon_kingdom, into = c("taxon", "kingdom"), sep = "\\|") %>%
  mutate(
    kingdom = if_else(kingdom == "MetaPHlan4_unique", "Prokaryote", kingdom),
    taxon_label = gsub("_", " ", sub("^[^:]+:", "", taxon))
  )

rowMeans_det <- rowMeans(det_matrix)
idx_top <- order(rowMeans_det, decreasing = TRUE)[1:30]

det_top <- det_matrix[idx_top, , drop = FALSE]
taxon_top <- taxon_df[idx_top, c("taxon_id", "taxon_label")]

sample_order <- alpha_df %>%
  filter(sample_id %in% colnames(det_top)) %>%
  arrange(timepoint, desc(pregnancy_outcome)) %>%
  pull(sample_id) %>%
  unique()

det_top <- det_top[, sample_order, drop = FALSE]

heat_df <- as.data.frame(det_top) %>%
  rownames_to_column("taxon_id") %>%
  pivot_longer(cols = -taxon_id,
               names_to = "sample_id", values_to = "detected") %>%
  left_join(taxon_top, by = "taxon_id") %>%
  mutate(
    taxon_label = factor(taxon_label, levels = rev(unique(taxon_label))),
    detected = factor(if_else(detected, "Detected", "Not detected"),
                      levels = c("Not detected", "Detected"))
  )

pC <- ggplot(heat_df,
             aes(x = sample_id, y = taxon_label, fill = detected)) +
  geom_tile(color = NA) +
  scale_fill_manual(values = c("Not detected" = "white",
                               "Detected" = "#1f78b4"),
                    name = NULL) +
  labs(x = "Samples (ordered by timepoint and outcome)", y = NULL,
       title = "Detection of top 30 species") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black", size = 6),
    legend.position = "right",
    plot.title = element_text(size = 9, hjust = 0.5),
    panel.grid = element_blank()
  )

ggsave(file.path(outdir, "QC_species_detection_heatmap.pdf"),
       pC, width = 15, height = 10, units = "cm")

# ---------------------------------------------------------------------
# Panel D: Sequencing depth vs Shannon diversity
# ---------------------------------------------------------------------

depth_df <- alpha_df %>%
  filter(!is.na(shannon), !is.na(total_reads), total_reads > 0) %>%
  mutate(outcome_label = if_else(pregnancy_outcome == "Success", "Success", "Failed"))

cor_res <- cor.test(depth_df$log10_total_reads, depth_df$shannon, method = "pearson")
cor_label <- sprintf("Pearson r = %.2f, p = %.2g",
                     cor_res$estimate, cor_res$p.value)

pD <- ggplot(depth_df,
             aes(x = log10_total_reads, y = shannon, color = outcome_label)) +
  geom_point(alpha = 0.7, size = 1) +
  scale_color_manual(values = c("Success" = "#4575B4", "Failed" = "#D73027"),
                     name = "Pregnancy outcome") +
  geom_smooth(method = "lm", se = TRUE, color = "black", size = 0.4) +
  labs(x = "log10 Total reads", y = "Shannon diversity",
       title = "Sequencing depth vs diversity") +
  annotate("text",
           x = min(depth_df$log10_total_reads, na.rm = TRUE),
           y = max(depth_df$shannon, na.rm = TRUE),
           label = cor_label, hjust = 0, vjust = 1.2, size = 3) +
  theme_bw() +
  theme(
    axis.text = element_text(color = "black", size = 7),
    axis.title = element_text(size = 8),
    legend.position = "top",
    plot.title = element_text(size = 9, hjust = 0.5)
  )

ggsave(file.path(outdir, "QC_depth_vs_diversity.pdf"),
       pD, width = 8, height = 6, units = "cm")

cat("[S1 QC] Done.\n")

