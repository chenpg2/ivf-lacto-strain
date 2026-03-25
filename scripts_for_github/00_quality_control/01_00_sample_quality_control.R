#!/usr/bin/env Rscript
# ============================================================================
# Task 0: Sample Quality Control Analysis
# Purpose: Check sample quality before microbiome composition analysis
# Author: AI Assistant
# Date: 2024
# ============================================================================

# Set up logging
log_file <- "result/composition_analysis/00_quality_control/analysis.log"
sink(log_file, append = FALSE, split = TRUE)
cat("=== Sample Quality Control Analysis ===\n")
cat("Start time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Load required libraries
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(gridExtra)
})

# Define output directory
output_dir <- "result/composition_analysis/00_quality_control/"

# ============================================================================
# 1. Load Data
# ============================================================================
cat("1. Loading data...\n")

# Load abundance matrix
abundance <- read.csv("result/vmgc_analysis/data/vmgc_prokaryote_fungal_relabun.csv",
                      row.names = 1, check.names = FALSE)
cat("   Abundance matrix dimensions:", nrow(abundance), "taxa x", ncol(abundance), "samples\n")

# Load metadata
metadata <- read.csv("metadata_clinical.csv", stringsAsFactors = FALSE)
cat("   Metadata rows:", nrow(metadata), "\n")

# Load subject metadata
subject_meta <- read.csv("subject_metadata_clean.csv", stringsAsFactors = FALSE)
cat("   Subject metadata rows:", nrow(subject_meta), "\n\n")

# ============================================================================
# 2. Sample Matching Check
# ============================================================================
cat("2. Sample matching check...\n")

# Get sample IDs from abundance matrix
abundance_samples <- colnames(abundance)

# Get sample IDs from metadata
metadata_samples <- metadata$sample_id

# Check overlap
common_samples <- intersect(abundance_samples, metadata_samples)
only_in_abundance <- setdiff(abundance_samples, metadata_samples)
only_in_metadata <- setdiff(metadata_samples, abundance_samples)

cat("   Samples in abundance matrix:", length(abundance_samples), "\n")
cat("   Samples in metadata:", length(metadata_samples), "\n")
cat("   Common samples:", length(common_samples), "\n")
cat("   Only in abundance matrix:", length(only_in_abundance), "\n")
cat("   Only in metadata:", length(only_in_metadata), "\n\n")

# ============================================================================
# 3. Quality Metrics Calculation
# ============================================================================
cat("3. Calculating quality metrics...\n")

# Calculate per-sample metrics
quality_metrics <- data.frame(
  sample_id = abundance_samples,
  total_abundance = colSums(abundance),
  detected_taxa = colSums(abundance > 0),
  shannon_diversity = apply(abundance, 2, function(x) {
    x <- x[x > 0]
    if(length(x) == 0) return(0)
    p <- x / sum(x)
    -sum(p * log(p))
  }),
  max_single_taxon = apply(abundance, 2, max),
  stringsAsFactors = FALSE
)

# Add metadata info
quality_metrics <- quality_metrics %>%
  left_join(metadata %>% select(sample_id, participant_id, timepoint, Pregnancy.Outcome),
            by = "sample_id")

# Rename columns for clarity
colnames(quality_metrics)[colnames(quality_metrics) == "Pregnancy.Outcome"] <- "pregnancy_outcome"

# Convert timepoint to T1-T6 format
quality_metrics$timepoint_label <- paste0("T", quality_metrics$timepoint)

cat("   Quality metrics calculated for", nrow(quality_metrics), "samples\n\n")

# ============================================================================
# 4. Define Quality Thresholds
# ============================================================================
cat("4. Applying quality thresholds...\n")

# Define thresholds
total_abundance_threshold <- 0.8  # Total abundance should be close to 1 (100%)
min_detected_taxa <- 3            # At least 3 taxa detected
min_shannon <- 0.1                # Minimum Shannon diversity

# Flag potential quality issues
quality_metrics <- quality_metrics %>%
  mutate(
    issue_low_abundance = total_abundance < total_abundance_threshold,
    issue_few_taxa = detected_taxa < min_detected_taxa,
    issue_low_diversity = shannon_diversity < min_shannon,
    issue_high_dominance = max_single_taxon > 0.99,  # >99% single taxon (may be ok for vaginal)
    has_any_issue = issue_low_abundance | issue_few_taxa | issue_low_diversity,
    issue_description = case_when(
      issue_low_abundance ~ "Low total abundance",
      issue_few_taxa ~ "Few taxa detected",
      issue_low_diversity ~ "Low Shannon diversity",
      TRUE ~ "None"
    )
  )

cat("   Thresholds applied:\n")
cat("     - Total abundance >= ", total_abundance_threshold, "\n")
cat("     - Detected taxa >= ", min_detected_taxa, "\n")
cat("     - Shannon diversity >= ", min_shannon, "\n\n")

# ============================================================================
# 5. Generate Quality Report
# ============================================================================
cat("5. Generating quality report...\n")

# Summary statistics
cat("\n   === QUALITY SUMMARY ===\n")
cat("   Total samples:", nrow(quality_metrics), "\n")
cat("   Samples with issues:", sum(quality_metrics$has_any_issue), "\n")
cat("   Samples without issues:", sum(!quality_metrics$has_any_issue), "\n")
cat("\n   Issue breakdown:\n")
cat("     - Low abundance:", sum(quality_metrics$issue_low_abundance), "\n")
cat("     - Few taxa:", sum(quality_metrics$issue_few_taxa), "\n")
cat("     - Low diversity:", sum(quality_metrics$issue_low_diversity), "\n")
cat("     - High dominance (>99%):", sum(quality_metrics$issue_high_dominance), "\n")

# Note about vaginal microbiome
cat("\n   Note: High dominance by single taxon is common in healthy vaginal microbiome\n")
cat("   (e.g., Lactobacillus-dominated communities). This is not necessarily an issue.\n\n")

# Save quality report
write.csv(quality_metrics, 
          file.path(output_dir, "sample_quality_report.csv"),
          row.names = FALSE)
cat("   Quality report saved to:", file.path(output_dir, "sample_quality_report.csv"), "\n")

# Save flagged samples separately
flagged_samples <- quality_metrics %>% filter(has_any_issue)
write.csv(flagged_samples,
          file.path(output_dir, "flagged_samples.csv"),
          row.names = FALSE)
cat("   Flagged samples saved to:", file.path(output_dir, "flagged_samples.csv"), "\n\n")

# ============================================================================
# 6. Quality Visualization
# ============================================================================
cat("6. Generating quality visualizations...\n")

# Plot 1: Distribution of total abundance
p1 <- ggplot(quality_metrics, aes(x = total_abundance)) +
  geom_histogram(bins = 30, fill = "#4DBBD5", color = "white", alpha = 0.8) +
  geom_vline(xintercept = total_abundance_threshold, linetype = "dashed", color = "red") +
  labs(x = "Total Relative Abundance", y = "Number of Samples",
       title = "Distribution of Total Abundance") +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(size = 11))

# Plot 2: Distribution of detected taxa
p2 <- ggplot(quality_metrics, aes(x = detected_taxa)) +
  geom_histogram(bins = 30, fill = "#E64B35", color = "white", alpha = 0.8) +
  geom_vline(xintercept = min_detected_taxa, linetype = "dashed", color = "red") +
  labs(x = "Number of Detected Taxa", y = "Number of Samples",
       title = "Distribution of Detected Taxa") +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(size = 11))

# Plot 3: Shannon diversity distribution
p3 <- ggplot(quality_metrics, aes(x = shannon_diversity)) +
  geom_histogram(bins = 30, fill = "#00A087", color = "white", alpha = 0.8) +
  geom_vline(xintercept = min_shannon, linetype = "dashed", color = "red") +
  labs(x = "Shannon Diversity", y = "Number of Samples",
       title = "Distribution of Shannon Diversity") +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(size = 11))

# Plot 4: Max single taxon abundance
p4 <- ggplot(quality_metrics, aes(x = max_single_taxon)) +
  geom_histogram(bins = 30, fill = "#F39B7F", color = "white", alpha = 0.8) +
  labs(x = "Maximum Single Taxon Abundance", y = "Number of Samples",
       title = "Distribution of Dominant Taxon Abundance") +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(size = 11))

# Save plots
pdf(file.path(output_dir, "quality_metrics_distribution.pdf"),
    width = 8, height = 8)
grid.arrange(p1, p2, p3, p4, ncol = 2)
dev.off()
cat("   Quality plots saved to:", file.path(output_dir, "quality_metrics_distribution.pdf"), "\n")

# Plot 5: Quality metrics by timepoint
p5 <- ggplot(quality_metrics %>% filter(!is.na(timepoint)),
             aes(x = factor(timepoint_label, levels = paste0("T", 1:6)),
                 y = shannon_diversity)) +
  geom_boxplot(fill = "#4DBBD5", alpha = 0.7, outlier.shape = 21) +
  labs(x = "Timepoint", y = "Shannon Diversity",
       title = "Shannon Diversity by Timepoint") +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(size = 11))

pdf(file.path(output_dir, "diversity_by_timepoint.pdf"), width = 5, height = 4)
print(p5)
dev.off()
cat("   Diversity by timepoint saved to:", file.path(output_dir, "diversity_by_timepoint.pdf"), "\n")

# ============================================================================
# 7. Timepoint and Sample Distribution Summary
# ============================================================================
cat("\n7. Sample distribution summary...\n")

# Timepoint distribution
timepoint_summary <- quality_metrics %>%
  filter(!is.na(timepoint)) %>%
  group_by(timepoint_label) %>%
  summarise(
    n_samples = n(),
    mean_diversity = mean(shannon_diversity, na.rm = TRUE),
    mean_detected_taxa = mean(detected_taxa, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n   Samples per timepoint:\n")
print(timepoint_summary)

# Pregnancy outcome distribution
outcome_summary <- quality_metrics %>%
  filter(!is.na(pregnancy_outcome)) %>%
  group_by(pregnancy_outcome) %>%
  summarise(
    n_samples = n(),
    n_participants = n_distinct(participant_id),
    .groups = "drop"
  ) %>%
  mutate(outcome_label = ifelse(pregnancy_outcome == 1, "Success", "Failed"))

cat("\n   Samples by pregnancy outcome:\n")
print(outcome_summary)

# Save summary tables
write.csv(timepoint_summary, file.path(output_dir, "timepoint_summary.csv"), row.names = FALSE)
write.csv(outcome_summary, file.path(output_dir, "outcome_summary.csv"), row.names = FALSE)

# ============================================================================
# 8. Clinical Covariate Check
# ============================================================================
cat("\n8. Checking clinical covariates for MaAsLin2...\n")

# Check available columns in subject metadata
cat("   Available columns in subject_metadata_clean.csv:\n")
cat("   ", paste(colnames(subject_meta), collapse = ", "), "\n")

# Check for key covariates
covariate_check <- data.frame(
  covariate = c("age", "bmi", "AMH", "FSH", "infertility_duration"),
  present = c(
    "age" %in% colnames(subject_meta),
    any(grepl("bmi", colnames(subject_meta), ignore.case = TRUE)),
    any(grepl("amh", colnames(subject_meta), ignore.case = TRUE)),
    any(grepl("fsh", colnames(subject_meta), ignore.case = TRUE)),
    any(grepl("infertil|duration", colnames(subject_meta), ignore.case = TRUE))
  )
)

cat("\n   Covariate availability check:\n")
print(covariate_check)

# Check missing values for key numeric columns
cat("\n   Missing value check for numeric columns:\n")
numeric_cols <- subject_meta %>% select(where(is.numeric)) %>% colnames()
for(col in numeric_cols[1:min(10, length(numeric_cols))]) {
  n_missing <- sum(is.na(subject_meta[[col]]))
  cat("     ", col, ":", n_missing, "missing out of", nrow(subject_meta), "\n")
}

cat("\n=== Analysis Complete ===\n")
cat("End time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
sink()

