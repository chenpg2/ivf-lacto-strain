#!/usr/bin/env Rscript
# ==============================================================================
# 功能基因差异分析（线性混合模型）
# 目的：使用LMM分析Failed vs Success的功能通路差异
# 作者：分析团队
# 日期：2024-12-19
# ==============================================================================

library(tidyverse)
library(lme4)
library(lmerTest)

# 设置工作目录
setwd("/home/data2/fangcong2/Cos_cohord")

# 创建输出目录
dir.create("result/functional_metabolome_analysis/01_functional_gene_analysis/results", 
           recursive = TRUE, showWarnings = FALSE)

# 创建日志
log_file <- "result/functional_metabolome_analysis/logs/02_functional_differential_LMM.log"
sink(log_file, split = TRUE)

cat("========================================\n")
cat("功能基因差异分析（LMM）\n")
cat("开始时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("========================================\n\n")

# ==============================================================================
# 1. 加载预处理数据
# ==============================================================================
cat("1. 加载预处理数据...\n")
pathway_meta <- read.csv("result/functional_metabolome_analysis/01_functional_gene_analysis/data/pathway_with_metadata.csv",
                         stringsAsFactors = FALSE)

cat("  - 样本数:", nrow(pathway_meta), "\n")
cat("  - 通路数:", ncol(pathway_meta) - 4, "\n\n")  # 减去sample_id, participant_id, timepoint, Pregnancy.Outcome

# ==============================================================================
# 2. 准备数据
# ==============================================================================
cat("2. 准备数据...\n")

# 提取通路列名
pathway_cols <- setdiff(names(pathway_meta), c("sample_id", "participant_id", "timepoint", "Pregnancy.Outcome"))
cat("  - 通路数:", length(pathway_cols), "\n")

# 转换为因子
pathway_meta$Outcome <- factor(pathway_meta$Pregnancy.Outcome, levels = c(0, 1), labels = c("Failed", "Success"))
pathway_meta$timepoint_f <- factor(pathway_meta$timepoint)
pathway_meta$participant_id <- factor(pathway_meta$participant_id)

cat("  - 妊娠成功:", sum(pathway_meta$Outcome == "Success"), "\n")
cat("  - 妊娠失败:", sum(pathway_meta$Outcome == "Failed"), "\n\n")

# ==============================================================================
# 3. LMM差异分析（总体）
# ==============================================================================
cat("3. 运行LMM差异分析（所有时间点）...\n")
cat("  - 模型公式: pathway_clr ~ Outcome + timepoint_f + (1|participant_id)\n\n")

# 初始化结果列表
lmm_results <- list()

# 进度条
pb <- txtProgressBar(min = 0, max = length(pathway_cols), style = 3)

for (i in seq_along(pathway_cols)) {
  pathway <- pathway_cols[i]
  
  # 构建数据框
  df <- data.frame(
    pathway_clr = pathway_meta[[pathway]],
    Outcome = pathway_meta$Outcome,
    timepoint_f = pathway_meta$timepoint_f,
    participant_id = pathway_meta$participant_id
  )
  
  # 拟合LMM
  tryCatch({
    model <- lmer(pathway_clr ~ Outcome + timepoint_f + (1|participant_id), data = df)
    
    # 提取结果
    coef_summary <- summary(model)$coefficients
    outcome_row <- coef_summary["OutcomeSuccess", ]
    
    lmm_results[[pathway]] <- data.frame(
      pathway = pathway,
      estimate = outcome_row["Estimate"],
      std_error = outcome_row["Std. Error"],
      df = outcome_row["df"],
      t_value = outcome_row["t value"],
      p_value = outcome_row["Pr(>|t|)"],
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    lmm_results[[pathway]] <- data.frame(
      pathway = pathway,
      estimate = NA,
      std_error = NA,
      df = NA,
      t_value = NA,
      p_value = NA,
      stringsAsFactors = FALSE
    )
  })
  
  setTxtProgressBar(pb, i)
}
close(pb)

# 合并结果
lmm_df <- bind_rows(lmm_results)

# FDR校正
lmm_df$q_value <- p.adjust(lmm_df$p_value, method = "BH")

# 排序
lmm_df <- lmm_df %>% arrange(p_value)

cat("\n  - 完成", nrow(lmm_df), "个通路的分析\n")
cat("  - 显著通路数（p < 0.05）:", sum(lmm_df$p_value < 0.05, na.rm = TRUE), "\n")
cat("  - 显著通路数（q < 0.1）:", sum(lmm_df$q_value < 0.1, na.rm = TRUE), "\n")
cat("  - 显著通路数（q < 0.05）:", sum(lmm_df$q_value < 0.05, na.rm = TRUE), "\n\n")

# ==============================================================================
# 4. 计算效应量（Cohen's d）
# ==============================================================================
cat("4. 计算效应量...\n")

# 计算每个通路的Cohen's d
cohens_d_list <- list()

for (pathway in pathway_cols) {
  failed_vals <- pathway_meta[[pathway]][pathway_meta$Outcome == "Failed"]
  success_vals <- pathway_meta[[pathway]][pathway_meta$Outcome == "Success"]
  
  mean_diff <- mean(success_vals, na.rm = TRUE) - mean(failed_vals, na.rm = TRUE)
  pooled_sd <- sqrt((var(failed_vals, na.rm = TRUE) + var(success_vals, na.rm = TRUE)) / 2)
  cohens_d <- mean_diff / pooled_sd
  
  cohens_d_list[[pathway]] <- data.frame(
    pathway = pathway,
    mean_failed = mean(failed_vals, na.rm = TRUE),
    mean_success = mean(success_vals, na.rm = TRUE),
    log2_fc = log2((mean(success_vals, na.rm = TRUE) + 1) / (mean(failed_vals, na.rm = TRUE) + 1)),
    cohens_d = cohens_d,
    stringsAsFactors = FALSE
  )
}

cohens_d_df <- bind_rows(cohens_d_list)

# 合并到LMM结果
lmm_final <- lmm_df %>%
  left_join(cohens_d_df, by = "pathway")

cat("  - 效应量计算完成\n\n")

# ==============================================================================
# 5. 保存结果
# ==============================================================================
cat("5. 保存结果...\n")

output_file <- "result/functional_metabolome_analysis/01_functional_gene_analysis/results/differential_pathways_LMM_overall.csv"
write.csv(lmm_final, output_file, row.names = FALSE)
cat("  - 已保存:", output_file, "\n\n")

# ==============================================================================
# 6. 显示Top结果
# ==============================================================================
cat("6. Top 20显著差异通路:\n")
top20 <- lmm_final %>%
  filter(!is.na(p_value)) %>%
  arrange(p_value) %>%
  head(20) %>%
  select(pathway, estimate, p_value, q_value, cohens_d)

print(top20, row.names = FALSE)

cat("\n========================================\n")
cat("功能基因差异分析（LMM）完成\n")
cat("结束时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("========================================\n")

sink()


