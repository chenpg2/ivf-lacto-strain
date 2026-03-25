#!/usr/bin/env Rscript
# ============================================================================
# 促排药物累积效应分析
# ============================================================================
# 目的：分析Gn累积效应和HCG日激素水平对微生物转换和妊娠结局的综合影响
# 
# 分析框架：
# 1. Gn药物 → 卵泡发育 → 获卵数
# 2. Gn累积效应 + HCG日激素 → 微生物转换
# 3. 微生物状态 + 胚胎质量 → 妊娠结局
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(gridExtra)
})

cat("=================================================================\n")
cat("促排药物累积效应分析\n")
cat("=================================================================\n\n")

# ============================================================================
# Step 1: 加载数据
# ============================================================================
cat("Step 1: Loading data...\n")

# 加载整合数据
all_data <- read.csv("result/clinical_association_analysis/integrated_data_all_timepoints_corrected.csv", 
                     stringsAsFactors = FALSE)
T1_data <- read.csv("result/clinical_association_analysis/integrated_data_T1_baseline_corrected.csv", 
                    stringsAsFactors = FALSE)
transitions <- read.csv("result/clinical_association_analysis/cst_transitions_with_clinical.csv", 
                        stringsAsFactors = FALSE)

# 创建二分类结局变量
transitions <- transitions %>%
  mutate(
    transition_type = paste(from_CST, "->", to_CST),
    pregnancy_outcome_binary = ifelse(pregnancy_outcome == "success", 1, 0)
  )

cat("  - All timepoints:", nrow(all_data), "samples\n")
cat("  - T1 baseline:", nrow(T1_data), "samples\n")
cat("  - Transitions:", nrow(transitions), "pairs\n\n")

# ============================================================================
# Step 2: Gn累积效应对获卵数的影响
# ============================================================================
cat("Step 2: Analyzing Gn cumulative effects on oocyte retrieval...\n\n")

# 2.1 Gn剂量与获卵数的关系
cat("2.1 Correlation between Gn dose and oocyte count:\n")

# 使用受试者级别数据（每个受试者只有一个获卵数）
subject_data <- T1_data %>%
  select(participant_id, gn_total_dose, gn_total_days, total_oocytes_retrieved, 
         pregnancy_outcome, outcome_group) %>%
  filter(!is.na(gn_total_dose) & !is.na(total_oocytes_retrieved))

# 计算相关性
cor_dose_oocytes <- cor.test(subject_data$gn_total_dose, subject_data$total_oocytes_retrieved, 
                              method = "spearman")
cor_days_oocytes <- cor.test(subject_data$gn_total_days, subject_data$total_oocytes_retrieved, 
                              method = "spearman")

cat("  Gn total dose vs oocyte count: rho =", round(cor_dose_oocytes$estimate, 3), 
    ", p =", round(cor_dose_oocytes$p.value, 4), "\n")
cat("  Gn total days vs oocyte count: rho =", round(cor_days_oocytes$estimate, 3), 
    ", p =", round(cor_days_oocytes$p.value, 4), "\n\n")

# 2.2 按妊娠结局分组比较获卵数
cat("2.2 Oocyte count by pregnancy outcome:\n")

oocyte_by_outcome <- subject_data %>%
  group_by(outcome_group) %>%
  summarise(
    n = n(),
    oocyte_mean = mean(total_oocytes_retrieved, na.rm = TRUE),
    oocyte_sd = sd(total_oocytes_retrieved, na.rm = TRUE),
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    gn_days_mean = mean(gn_total_days, na.rm = TRUE),
    .groups = "drop"
  )

print(oocyte_by_outcome)

# Wilcoxon检验
success_oocytes <- subject_data %>% filter(outcome_group == "Success") %>% pull(total_oocytes_retrieved)
failed_oocytes <- subject_data %>% filter(outcome_group == "Failure") %>% pull(total_oocytes_retrieved)
if(length(success_oocytes) > 0 & length(failed_oocytes) > 0) {
  wilcox_oocytes <- wilcox.test(success_oocytes, failed_oocytes)
  cat("\nWilcoxon test (Success vs Failure): p =", round(wilcox_oocytes$p.value, 4), "\n")
}
cat("\n")

# ============================================================================
# Step 3: HCG日激素水平分析
# ============================================================================
cat("Step 3: Analyzing HCG day hormone levels...\n\n")

# 3.1 HCG日激素水平与妊娠结局
cat("3.1 HCG day hormone levels by pregnancy outcome:\n")

# 从原始subject数据读取HCG日激素数据
subject_raw <- read.csv("subject_metadata_clean.csv", stringsAsFactors = FALSE)

hcg_data <- T1_data %>%
  select(participant_id, outcome_group, total_oocytes_retrieved) %>%
  left_join(
    subject_raw %>% select(subject_id, hcg_day_e2, hcg_day_lh, hcg_day_progesterone,
                           hcg_day_follicles_ge14mm, hcg_day_follicles_ge16mm,
                           hcg_day_follicles_ge18mm),
    by = c("participant_id" = "subject_id")
  ) %>%
  filter(!is.na(hcg_day_e2))

hcg_by_outcome <- hcg_data %>%
  group_by(outcome_group) %>%
  summarise(
    n = n(),
    e2_mean = mean(hcg_day_e2, na.rm = TRUE),
    e2_sd = sd(hcg_day_e2, na.rm = TRUE),
    lh_mean = mean(hcg_day_lh, na.rm = TRUE),
    lh_sd = sd(hcg_day_lh, na.rm = TRUE),
    p4_mean = mean(hcg_day_progesterone, na.rm = TRUE),
    p4_sd = sd(hcg_day_progesterone, na.rm = TRUE),
    follicles_ge14_mean = mean(hcg_day_follicles_ge14mm, na.rm = TRUE),
    .groups = "drop"
  )

print(hcg_by_outcome)
cat("\n")

# 统计检验
success_e2 <- hcg_data %>% filter(outcome_group == "Success") %>% pull(hcg_day_e2) %>% na.omit()
failed_e2 <- hcg_data %>% filter(outcome_group == "Failure") %>% pull(hcg_day_e2) %>% na.omit()
if(length(success_e2) > 0 & length(failed_e2) > 0) {
  wilcox_e2 <- wilcox.test(success_e2, failed_e2)
  cat("E2 (Success vs Failure): p =", round(wilcox_e2$p.value, 4), "\n")
}

success_lh <- hcg_data %>% filter(outcome_group == "Success") %>% pull(hcg_day_lh) %>% na.omit()
failed_lh <- hcg_data %>% filter(outcome_group == "Failure") %>% pull(hcg_day_lh) %>% na.omit()
if(length(success_lh) > 0 & length(failed_lh) > 0) {
  wilcox_lh <- wilcox.test(success_lh, failed_lh)
  cat("LH (Success vs Failure): p =", round(wilcox_lh$p.value, 4), "\n")
}

success_p4 <- hcg_data %>% filter(outcome_group == "Success") %>% pull(hcg_day_progesterone) %>% na.omit()
failed_p4 <- hcg_data %>% filter(outcome_group == "Failure") %>% pull(hcg_day_progesterone) %>% na.omit()
if(length(success_p4) > 0 & length(failed_p4) > 0) {
  wilcox_p4 <- wilcox.test(success_p4, failed_p4)
  cat("Progesterone (Success vs Failure): p =", round(wilcox_p4$p.value, 4), "\n")
}
cat("\n")

# 3.2 HCG日E2水平与获卵数的关系
cat("3.2 Correlation between HCG day E2 and oocyte count:\n")
cor_e2_oocytes <- cor.test(hcg_data$hcg_day_e2, hcg_data$total_oocytes_retrieved, 
                           method = "spearman", na.action = na.omit)
cat("  E2 vs oocyte count: rho =", round(cor_e2_oocytes$estimate, 3), 
    ", p =", round(cor_e2_oocytes$p.value, 4), "\n\n")

# ============================================================================
# Step 4: 药物累积效应对微生物转换的影响
# ============================================================================
cat("Step 4: Analyzing drug cumulative effects on CST transitions...\n\n")

# 4.1 整合HCG日激素数据到转换数据
transitions_with_hcg <- transitions %>%
  left_join(
    subject_raw %>% select(subject_id, hcg_day_e2, hcg_day_lh, hcg_day_progesterone,
                           hcg_day_follicles_ge14mm),
    by = c("participant_id" = "subject_id")
  )

# 定义CST质量评分
cst_score <- c("CST I" = 3, "CST III" = 2, "CST IV" = 1)

transitions_with_hcg <- transitions_with_hcg %>%
  mutate(
    from_score = cst_score[from_CST],
    to_score = cst_score[to_CST],
    change_direction = case_when(
      to_score > from_score ~ "Improvement",
      to_score < from_score ~ "Deterioration",
      TRUE ~ "Stable"
    )
  )

# 4.2 HCG日E2水平与CST转换方向
cat("4.2 HCG day E2 by CST transition direction:\n")

e2_by_direction <- transitions_with_hcg %>%
  filter(!is.na(hcg_day_e2) & change_direction != "Stable") %>%
  group_by(change_direction) %>%
  summarise(
    n = n(),
    e2_mean = mean(hcg_day_e2, na.rm = TRUE),
    e2_sd = sd(hcg_day_e2, na.rm = TRUE),
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    oocyte_mean = mean(total_oocytes_retrieved, na.rm = TRUE),
    success_rate = mean(pregnancy_outcome_binary, na.rm = TRUE) * 100,
    .groups = "drop"
  )

print(e2_by_direction)

# 统计检验
improve_e2 <- transitions_with_hcg %>% 
  filter(change_direction == "Improvement") %>% 
  pull(hcg_day_e2) %>% na.omit()
deteriorate_e2 <- transitions_with_hcg %>% 
  filter(change_direction == "Deterioration") %>% 
  pull(hcg_day_e2) %>% na.omit()

if(length(improve_e2) > 0 & length(deteriorate_e2) > 0) {
  wilcox_e2_direction <- wilcox.test(improve_e2, deteriorate_e2)
  cat("\nWilcoxon test (Improvement vs Deterioration): p =", 
      round(wilcox_e2_direction$p.value, 4), "\n\n")
}

# 4.3 主要转换类型的HCG日激素水平
cat("4.3 HCG day hormones by major transition types:\n")

major_transitions <- c("CST I -> CST I", "CST III -> CST III", "CST IV -> CST IV",
                       "CST IV -> CST III", "CST III -> CST IV")

hcg_by_transition <- transitions_with_hcg %>%
  filter(transition_type %in% major_transitions & !is.na(hcg_day_e2)) %>%
  group_by(transition_type) %>%
  summarise(
    n = n(),
    e2_mean = mean(hcg_day_e2, na.rm = TRUE),
    e2_sd = sd(hcg_day_e2, na.rm = TRUE),
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    oocyte_mean = mean(total_oocytes_retrieved, na.rm = TRUE),
    success_rate = mean(pregnancy_outcome_binary, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(success_rate))

print(hcg_by_transition)
cat("\n")

# ============================================================================
# Step 5: 完整路径分析：药物 → 获卵 → 微生物 → 结局
# ============================================================================
cat("Step 5: Complete pathway analysis...\n\n")

# 5.1 按获卵数分组分析微生物转换
cat("5.1 CST transitions by oocyte count groups:\n")

transitions_with_hcg <- transitions_with_hcg %>%
  mutate(
    oocyte_group = case_when(
      total_oocytes_retrieved < 10 ~ "Low (<10)",
      total_oocytes_retrieved >= 10 & total_oocytes_retrieved < 15 ~ "Medium (10-14)",
      total_oocytes_retrieved >= 15 ~ "High (>=15)",
      TRUE ~ NA_character_
    )
  )

transition_by_oocyte <- transitions_with_hcg %>%
  filter(!is.na(oocyte_group)) %>%
  group_by(oocyte_group, change_direction) %>%
  summarise(
    n = n(),
    success_count = sum(pregnancy_outcome_binary, na.rm = TRUE),
    success_rate = success_count / n() * 100,
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    e2_mean = mean(hcg_day_e2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(oocyte_group, desc(success_rate))

print(transition_by_oocyte)
cat("\n")

# 5.2 综合评分：Gn剂量 + E2水平 + 获卵数
cat("5.2 Creating composite drug exposure score...\n")

# 标准化各指标（z-score）
transitions_with_score <- transitions_with_hcg %>%
  filter(!is.na(gn_total_dose) & !is.na(hcg_day_e2) & !is.na(total_oocytes_retrieved)) %>%
  mutate(
    gn_dose_z = scale(gn_total_dose)[,1],
    e2_z = scale(hcg_day_e2)[,1],
    oocyte_z = scale(total_oocytes_retrieved)[,1],
    drug_exposure_score = (gn_dose_z + e2_z + oocyte_z) / 3
  )

# 按药物暴露评分分组
transitions_with_score <- transitions_with_score %>%
  mutate(
    exposure_group = case_when(
      drug_exposure_score < -0.5 ~ "Low",
      drug_exposure_score >= -0.5 & drug_exposure_score < 0.5 ~ "Medium",
      drug_exposure_score >= 0.5 ~ "High",
      TRUE ~ NA_character_
    )
  )

exposure_analysis <- transitions_with_score %>%
  group_by(exposure_group, change_direction) %>%
  summarise(
    n = n(),
    success_count = sum(pregnancy_outcome_binary, na.rm = TRUE),
    success_rate = success_count / n() * 100,
    .groups = "drop"
  ) %>%
  arrange(exposure_group, desc(success_rate))

print(exposure_analysis)
cat("\n")

# ============================================================================
# Step 6: 保存结果
# ============================================================================
cat("Step 6: Saving results...\n")

# 保存各分析结果
write.csv(oocyte_by_outcome, 
          "result/clinical_association_analysis/oocyte_count_by_outcome.csv", 
          row.names = FALSE)

write.csv(hcg_by_outcome, 
          "result/clinical_association_analysis/hcg_hormones_by_outcome.csv", 
          row.names = FALSE)

write.csv(e2_by_direction, 
          "result/clinical_association_analysis/hcg_e2_by_transition_direction.csv", 
          row.names = FALSE)

write.csv(hcg_by_transition, 
          "result/clinical_association_analysis/hcg_hormones_by_transition_type.csv", 
          row.names = FALSE)

write.csv(transition_by_oocyte, 
          "result/clinical_association_analysis/transitions_by_oocyte_groups.csv", 
          row.names = FALSE)

write.csv(exposure_analysis, 
          "result/clinical_association_analysis/transitions_by_drug_exposure.csv", 
          row.names = FALSE)

cat("  - Saved all results\n\n")

cat("=================================================================\n")
cat("DRUG CUMULATIVE EFFECTS ANALYSIS COMPLETED!\n")
cat("=================================================================\n")

