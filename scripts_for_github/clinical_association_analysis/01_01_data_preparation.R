#!/usr/bin/env Rscript
# ==============================================================================
# Clinical Association Analysis - Data Preparation
# ==============================================================================
# Purpose: Integrate CST data, clinical metadata, and diversity metrics
# Author: Automated Analysis Pipeline
# Date: 2025-11-05
# ==============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
})

cat("=================================================================\n")
cat("CLINICAL ASSOCIATION ANALYSIS - DATA PREPARATION\n")
cat("=================================================================\n\n")

# Set working directory
setwd("/home/data2/fangcong2/Cos_cohord")

# ==============================================================================
# 1. Load Data
# ==============================================================================

cat("Step 1: Loading data files...\n")

# 1.1 CST assignments with diversity metrics
cst_data <- read.table("result/CST_analysis/sample_assignments_with_CST.txt", 
                       header = TRUE, sep = "\t", stringsAsFactors = FALSE)
cat("  - Loaded CST assignments:", nrow(cst_data), "samples\n")

# 1.2 Clinical metadata (sample level)
clinical_meta <- read.csv("metadata_clinical.csv", stringsAsFactors = FALSE, check.names = FALSE)
# Rename columns with spaces
colnames(clinical_meta) <- gsub(" ", "_", colnames(clinical_meta))
cat("  - Loaded clinical metadata:", nrow(clinical_meta), "samples\n")

# 1.3 Subject metadata (participant level)
subject_meta <- read.csv("subject_metadata_clean.csv", stringsAsFactors = FALSE)
cat("  - Loaded subject metadata:", nrow(subject_meta), "participants\n")

# 1.4 CST temporal dynamics data
temporal_pairs <- read.table("result/CST_temporal_dynamics/sequential_pairs.txt",
                             header = TRUE, sep = "\t", stringsAsFactors = FALSE)
cat("  - Loaded temporal pairs:", nrow(temporal_pairs), "transitions\n\n")

# ==============================================================================
# 2. Data Cleaning and Standardization
# ==============================================================================

cat("Step 2: Cleaning and standardizing data...\n")

# 2.1 Standardize participant IDs
cst_data$participant_id <- gsub("_.*", "", cst_data$Sample)
clinical_meta$participant_id <- gsub("_.*", "", clinical_meta$sample_id)

# 2.2 Extract timepoint from sample_id
cst_data$timepoint <- as.integer(gsub(".*_", "", cst_data$Sample))
clinical_meta$timepoint <- clinical_meta$timepoint

# 2.3 Standardize subject_id in subject_meta
subject_meta$participant_id <- subject_meta$subject_id

# 2.4 Create pregnancy outcome binary variable
subject_meta$pregnancy_outcome_binary <- ifelse(subject_meta$pregnancy_outcome == "success", 1, 0)
subject_meta$outcome_group <- ifelse(subject_meta$pregnancy_outcome == "success", "Success", "Failure")

cat("  - Standardized participant IDs\n")
cat("  - Extracted timepoints\n")
cat("  - Created outcome variables\n\n")

# ==============================================================================
# 3. Merge Data
# ==============================================================================

cat("Step 3: Merging datasets...\n")

# 3.1 Merge CST data with clinical metadata (sample level)
integrated_data <- cst_data %>%
  left_join(clinical_meta %>% select(sample_id, participant_id, timepoint, Date, Protocol,
                                     Pregnancy_Outcome),
            by = c("participant_id", "timepoint"))

# 3.2 Merge with subject metadata (participant level)
integrated_data <- integrated_data %>%
  left_join(subject_meta %>% select(participant_id, age, bmi, age_group, bmi_category,
                                   stimulation_protocol, pregnancy_outcome, outcome_group,
                                   pregnancy_outcome_binary,
                                   baseline_amh, baseline_fsh, baseline_e2,
                                   infertility_duration_years,
                                   gn_total_dose, gn_total_days, gn_starting_dose,
                                   hcg_day_e2, hcg_day_lh, hcg_day_progesterone,
                                   total_oocytes_retrieved, total_transferable_embryos,
                                   total_high_quality_embryos,
                                   fertilization_method, embryos_transferred),
            by = "participant_id")

cat("  - Merged CST + clinical + subject data\n")
cat("  - Total samples:", nrow(integrated_data), "\n")
cat("  - Total participants:", length(unique(integrated_data$participant_id)), "\n\n")

# ==============================================================================
# 4. Extract T1 Baseline Data
# ==============================================================================

cat("Step 4: Extracting T1 baseline data...\n")

T1_data <- integrated_data %>%
  filter(timepoint == 1) %>%
  select(participant_id, Sample, CST, CST_simple, Vagitype, 
         Shannon_Diversity, Richness, Cluster,
         age, bmi, age_group, bmi_category,
         stimulation_protocol, pregnancy_outcome, outcome_group, pregnancy_outcome_binary,
         baseline_amh, baseline_fsh, baseline_e2,
         infertility_duration_years,
         gn_total_dose, gn_total_days, gn_starting_dose,
         hcg_day_e2, total_oocytes_retrieved, 
         total_transferable_embryos, total_high_quality_embryos,
         fertilization_method, embryos_transferred)

cat("  - T1 samples:", nrow(T1_data), "\n")
cat("  - Success:", sum(T1_data$pregnancy_outcome_binary, na.rm = TRUE), "\n")
cat("  - Failure:", sum(T1_data$pregnancy_outcome_binary == 0, na.rm = TRUE), "\n\n")

# ==============================================================================
# 5. Calculate CST Transitions with Clinical Data
# ==============================================================================

cat("Step 5: Calculating CST transitions with clinical data...\n")

# Add clinical data to temporal pairs
transitions_clinical <- temporal_pairs %>%
  left_join(subject_meta %>% select(participant_id, age, bmi, 
                                    stimulation_protocol, pregnancy_outcome, outcome_group,
                                    gn_total_dose, gn_total_days,
                                    total_oocytes_retrieved, total_transferable_embryos),
            by = "participant_id")

cat("  - Transitions with clinical data:", nrow(transitions_clinical), "\n\n")

# ==============================================================================
# 6. Calculate Diversity Changes
# ==============================================================================

cat("Step 6: Calculating diversity changes...\n")

# Calculate diversity change for each transition
diversity_changes <- integrated_data %>%
  arrange(participant_id, timepoint) %>%
  group_by(participant_id) %>%
  mutate(
    Shannon_change = Shannon_Diversity - lag(Shannon_Diversity),
    Richness_change = Richness - lag(Richness),
    timepoint_from = lag(timepoint),
    timepoint_to = timepoint
  ) %>%
  filter(!is.na(Shannon_change)) %>%
  ungroup()

cat("  - Diversity changes calculated:", nrow(diversity_changes), "transitions\n\n")

# ==============================================================================
# 7. Create Summary Statistics
# ==============================================================================

cat("Step 7: Creating summary statistics...\n")

# 7.1 T1 CST distribution by outcome
T1_CST_by_outcome <- T1_data %>%
  group_by(outcome_group, CST_simple) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(outcome_group) %>%
  mutate(percentage = count / sum(count) * 100)

# 7.2 T1 diversity by outcome
T1_diversity_summary <- T1_data %>%
  group_by(outcome_group) %>%
  summarise(
    n = n(),
    Shannon_mean = mean(Shannon_Diversity, na.rm = TRUE),
    Shannon_sd = sd(Shannon_Diversity, na.rm = TRUE),
    Shannon_median = median(Shannon_Diversity, na.rm = TRUE),
    Richness_mean = mean(Richness, na.rm = TRUE),
    Richness_sd = sd(Richness, na.rm = TRUE),
    Richness_median = median(Richness, na.rm = TRUE),
    .groups = "drop"
  )

# 7.3 Protocol distribution
protocol_distribution <- T1_data %>%
  group_by(outcome_group, stimulation_protocol) %>%
  summarise(count = n(), .groups = "drop")

cat("  - Summary statistics created\n\n")

# ==============================================================================
# 8. Save Integrated Data
# ==============================================================================

cat("Step 8: Saving integrated datasets...\n")

output_dir <- "result/clinical_association_analysis"

# Save main integrated data
write.csv(integrated_data, 
          file.path(output_dir, "integrated_data_all_timepoints.csv"),
          row.names = FALSE)
cat("  - Saved: integrated_data_all_timepoints.csv\n")

# Save T1 baseline data
write.csv(T1_data, 
          file.path(output_dir, "integrated_data_T1_baseline.csv"),
          row.names = FALSE)
cat("  - Saved: integrated_data_T1_baseline.csv\n")

# Save transitions with clinical data
write.csv(transitions_clinical,
          file.path(output_dir, "cst_transitions_with_clinical.csv"),
          row.names = FALSE)
cat("  - Saved: cst_transitions_with_clinical.csv\n")

# Save diversity changes
write.csv(diversity_changes,
          file.path(output_dir, "diversity_changes_with_clinical.csv"),
          row.names = FALSE)
cat("  - Saved: diversity_changes_with_clinical.csv\n")

# Save summary statistics
write.csv(T1_CST_by_outcome,
          file.path(output_dir, "T1_CST_distribution_by_outcome.csv"),
          row.names = FALSE)
cat("  - Saved: T1_CST_distribution_by_outcome.csv\n")

write.csv(T1_diversity_summary,
          file.path(output_dir, "T1_diversity_summary_by_outcome.csv"),
          row.names = FALSE)
cat("  - Saved: T1_diversity_summary_by_outcome.csv\n")

write.csv(protocol_distribution,
          file.path(output_dir, "protocol_distribution_by_outcome.csv"),
          row.names = FALSE)
cat("  - Saved: protocol_distribution_by_outcome.csv\n")

# ==============================================================================
# 9. Data Quality Report
# ==============================================================================

cat("\n=================================================================\n")
cat("DATA QUALITY REPORT\n")
cat("=================================================================\n\n")

cat("SAMPLE SIZES:\n")
cat("  Total samples:", nrow(integrated_data), "\n")
cat("  Total participants:", length(unique(integrated_data$participant_id)), "\n")
cat("  T1 samples:", nrow(T1_data), "\n")
cat("  Transitions:", nrow(transitions_clinical), "\n\n")

cat("PREGNANCY OUTCOMES (T1):\n")
cat("  Success:", sum(T1_data$pregnancy_outcome_binary, na.rm = TRUE), 
    sprintf("(%.1f%%)", sum(T1_data$pregnancy_outcome_binary, na.rm = TRUE) / nrow(T1_data) * 100), "\n")
cat("  Failure:", sum(T1_data$pregnancy_outcome_binary == 0, na.rm = TRUE),
    sprintf("(%.1f%%)", sum(T1_data$pregnancy_outcome_binary == 0, na.rm = TRUE) / nrow(T1_data) * 100), "\n\n")

cat("CST DISTRIBUTION (T1):\n")
print(table(T1_data$CST_simple, T1_data$outcome_group))
cat("\n")

cat("PROTOCOL DISTRIBUTION (T1):\n")
print(table(T1_data$stimulation_protocol, T1_data$outcome_group))
cat("\n")

cat("MISSING DATA (T1):\n")
missing_summary <- T1_data %>%
  summarise(
    age_missing = sum(is.na(age)),
    bmi_missing = sum(is.na(bmi)),
    amh_missing = sum(is.na(baseline_amh)),
    gn_dose_missing = sum(is.na(gn_total_dose)),
    oocytes_missing = sum(is.na(total_oocytes_retrieved)),
    embryos_missing = sum(is.na(total_transferable_embryos))
  )
print(missing_summary)
cat("\n")

cat("=================================================================\n")
cat("DATA PREPARATION COMPLETED SUCCESSFULLY!\n")
cat("=================================================================\n")

