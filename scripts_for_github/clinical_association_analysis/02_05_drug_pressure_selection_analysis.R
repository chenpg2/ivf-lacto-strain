#!/usr/bin/env Rscript
# ==============================================================================
# 促排药物的压力选择作用分析
# ==============================================================================
# 核心目的: 探索促排药物使用对微生物的压力选择作用
# 研究问题:
#   1. 在特定的初始状态下，促排药物的使用会使微生物群落如何变化？
#   2. 哪些异常的菌株会在药物压力下被选择，从而导致不良妊娠结局？
#   3. 药物剂量和用药时间如何影响微生物转换？
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(RColorBrewer)
  library(gridExtra)
})

cat("=================================================================\n")
cat("促排药物的压力选择作用分析\n")
cat("=================================================================\n\n")

setwd("/home/data2/fangcong2/Cos_cohord")
output_dir <- "result/clinical_association_analysis"

# ==============================================================================
# 1. 加载数据
# ==============================================================================

cat("Step 1: Loading data...\n")

all_data <- read.csv(file.path(output_dir, "integrated_data_all_timepoints_corrected.csv"),
                     stringsAsFactors = FALSE)
T1_data <- read.csv(file.path(output_dir, "integrated_data_T1_baseline_corrected.csv"),
                    stringsAsFactors = FALSE)
transitions_raw <- read.csv(file.path(output_dir, "cst_transitions_with_clinical.csv"),
                        stringsAsFactors = FALSE)

cat("  - All timepoints:", nrow(all_data), "samples\n")
cat("  - T1 baseline:", nrow(T1_data), "samples\n")
cat("  - Transitions:", nrow(transitions_raw), "pairs\n\n")

# 创建transition_type列和pregnancy_outcome_binary列
transitions <- transitions_raw %>%
  mutate(
    transition_type = paste(from_CST, "->", to_CST),
    pregnancy_outcome_binary = ifelse(pregnancy_outcome == "success", 1, 0)
  )

cat("  - Created transition_type column\n\n")

# ==============================================================================
# 2. 分析促排药物剂量与CST转换的关系
# ==============================================================================

cat("Step 2: Analyzing Gn dose vs CST transitions...\n\n")

# 定义CST质量评分
cst_score <- c("CST I" = 3, "CST III" = 2, "CST IV" = 1)

# 添加转换方向
transitions <- transitions %>%
  mutate(
    from_score = cst_score[from_CST],
    to_score = cst_score[to_CST],
    change_direction = case_when(
      to_score > from_score ~ "Improvement",
      to_score < from_score ~ "Deterioration",
      TRUE ~ "Stable"
    )
  )

# 2.1 按转换类型分析Gn剂量（主要转换类型）
cat("2.1 Gn Dose by Major Transition Types:\n")

major_transitions <- c("CST I -> CST I", "CST III -> CST III", "CST IV -> CST IV",
                       "CST III -> CST IV", "CST IV -> CST III", "CST IV -> CST I")

gn_by_transition <- transitions %>%
  filter(transition_type %in% major_transitions) %>%
  group_by(transition_type) %>%
  summarise(
    n = n(),
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    gn_dose_sd = sd(gn_total_dose, na.rm = TRUE),
    gn_days_mean = mean(gn_total_days, na.rm = TRUE),
    gn_days_sd = sd(gn_total_days, na.rm = TRUE),
    success_rate = sum(pregnancy_outcome_binary, na.rm = TRUE) / n() * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(success_rate))

print(gn_by_transition)
cat("\n")

# 2.2 比较稳定vs转换的Gn剂量
cat("2.2 Gn Dose: Stable vs Transition:\n")

gn_by_stability <- transitions %>%
  mutate(stability = ifelse(from_CST == to_CST, "Stable", "Transition")) %>%
  group_by(stability) %>%
  summarise(
    n = n(),
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    gn_dose_sd = sd(gn_total_dose, na.rm = TRUE),
    gn_days_mean = mean(gn_total_days, na.rm = TRUE),
    gn_days_sd = sd(gn_total_days, na.rm = TRUE),
    .groups = "drop"
  )

print(gn_by_stability)

# 统计检验
stable_gn <- transitions %>% filter(from_CST == to_CST) %>% pull(gn_total_dose)
transition_gn <- transitions %>% filter(from_CST != to_CST) %>% pull(gn_total_dose)
gn_test <- wilcox.test(stable_gn, transition_gn)
cat("\nWilcoxon test (Stable vs Transition): p =", format.pval(gn_test$p.value, digits = 3), "\n\n")

# 2.3 分析改善vs恶化的Gn剂量
cat("2.3 Gn Dose: Improvement vs Deterioration:\n")

gn_by_direction <- transitions %>%
  filter(change_direction != "Stable") %>%
  group_by(change_direction) %>%
  summarise(
    n = n(),
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    gn_dose_sd = sd(gn_total_dose, na.rm = TRUE),
    success_rate = sum(pregnancy_outcome_binary, na.rm = TRUE) / n() * 100,
    .groups = "drop"
  )

print(gn_by_direction)

improve_gn <- transitions %>% filter(change_direction == "Improvement") %>% pull(gn_total_dose)
deteriorate_gn <- transitions %>% filter(change_direction == "Deterioration") %>% pull(gn_total_dose)
if(length(improve_gn) > 0 & length(deteriorate_gn) > 0) {
  direction_test <- wilcox.test(improve_gn, deteriorate_gn)
  cat("\nWilcoxon test (Improvement vs Deterioration): p =", 
      format.pval(direction_test$p.value, digits = 3), "\n\n")
}

# ==============================================================================
# 3. 分析不同初始状态下的药物压力响应
# ==============================================================================

cat("Step 3: Analyzing drug pressure response by initial CST state...\n\n")

# 3.1 从T1到T2的转换（首次药物暴露）
cat("3.1 T1 -> T2 Transitions (First Drug Exposure):\n")

T1_T2_transitions <- transitions %>%
  filter(from_timepoint == 1 & to_timepoint == 2)

if(nrow(T1_T2_transitions) > 0) {
  T1_T2_summary <- T1_T2_transitions %>%
    group_by(from_CST, to_CST) %>%
    summarise(
      n = n(),
      gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
      success_count = sum(pregnancy_outcome_binary, na.rm = TRUE),
      success_rate = success_count / n() * 100,
      .groups = "drop"
    ) %>%
    arrange(from_CST, desc(n))
  
  print(T1_T2_summary)
  cat("\n")
  
  # 计算每个初始CST的稳定性
  cat("Stability of each initial CST (T1 -> T2):\n")
  T1_stability <- T1_T2_transitions %>%
    mutate(stable = from_CST == to_CST) %>%
    group_by(from_CST) %>%
    summarise(
      n = n(),
      stable_count = sum(stable),
      stability_rate = stable_count / n() * 100,
      .groups = "drop"
    ) %>%
    arrange(desc(stability_rate))
  
  print(T1_stability)
  cat("\n")
}

# 3.2 分析每个初始CST在整个促排过程中的转换模式
cat("3.2 Transition Patterns by Initial T1 CST:\n")

participant_T1_CST <- T1_data %>%
  select(participant_id, T1_CST = CST_simple)

transitions_with_T1 <- transitions %>%
  left_join(participant_T1_CST, by = "participant_id") %>%
  filter(!is.na(T1_CST))

cat("DEBUG: Columns in transitions_with_T1:", paste(colnames(transitions_with_T1), collapse = ", "), "\n")
cat("DEBUG: Has pregnancy_outcome_binary:", "pregnancy_outcome_binary" %in% colnames(transitions_with_T1), "\n")
cat("DEBUG: nrow transitions_with_T1:", nrow(transitions_with_T1), "\n\n")

T1_CST_transitions <- transitions_with_T1 %>%
  group_by(T1_CST, transition_type) %>%
  summarise(
    n = n(),
    success_count = sum(pregnancy_outcome_binary, na.rm = TRUE),
    success_rate = success_count / n() * 100,
    .groups = "drop"
  ) %>%
  arrange(T1_CST, desc(n))

cat("\nTop transitions for each T1 CST:\n")
top_transitions_by_T1 <- T1_CST_transitions %>%
  group_by(T1_CST) %>%
  slice_max(order_by = n, n = 3) %>%
  ungroup()

print(top_transitions_by_T1)
cat("\n")

# ==============================================================================
# 4. 识别药物压力下的高风险转换路径
# ==============================================================================

cat("Step 4: Identifying high-risk transition pathways under drug pressure...\n\n")

# 4.1 定义高风险转换（成功率<40%）
high_risk_transitions <- transitions %>%
  group_by(transition_type) %>%
  summarise(
    n = n(),
    success_count = sum(pregnancy_outcome_binary, na.rm = TRUE),
    success_rate = success_count / n() * 100,
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n >= 3 & success_rate < 40) %>%
  arrange(success_rate)

cat("High-Risk Transitions (success rate < 40%, n >= 3):\n")
print(high_risk_transitions)
cat("\n")

# 4.2 定义保护性转换（成功率>70%）
protective_transitions <- transitions %>%
  group_by(transition_type) %>%
  summarise(
    n = n(),
    success_count = sum(pregnancy_outcome_binary, na.rm = TRUE),
    success_rate = success_count / n() * 100,
    gn_dose_mean = mean(gn_total_dose, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n >= 3 & success_rate > 70) %>%
  arrange(desc(success_rate))

cat("Protective Transitions (success rate > 70%, n >= 3):\n")
print(protective_transitions)
cat("\n")

# ==============================================================================
# 5. 保存结果
# ==============================================================================

cat("Step 5: Saving results...\n")

write.csv(gn_by_transition,
          file.path(output_dir, "gn_dose_by_transition_type.csv"),
          row.names = FALSE)

write.csv(gn_by_stability,
          file.path(output_dir, "gn_dose_stable_vs_transition.csv"),
          row.names = FALSE)

write.csv(gn_by_direction,
          file.path(output_dir, "gn_dose_improvement_vs_deterioration.csv"),
          row.names = FALSE)

write.csv(T1_CST_transitions,
          file.path(output_dir, "transitions_by_T1_CST.csv"),
          row.names = FALSE)

write.csv(high_risk_transitions,
          file.path(output_dir, "high_risk_transitions.csv"),
          row.names = FALSE)

write.csv(protective_transitions,
          file.path(output_dir, "protective_transitions.csv"),
          row.names = FALSE)

cat("  - Saved all results\n\n")

cat("=================================================================\n")
cat("DRUG PRESSURE SELECTION ANALYSIS COMPLETED!\n")
cat("=================================================================\n")

