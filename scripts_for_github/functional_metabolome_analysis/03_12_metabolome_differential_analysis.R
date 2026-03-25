#!/usr/bin/env Rscript
# ==============================================================================
# 代谢组学差异分析
# 目的：LMM分析代谢物差异（Failed vs Success）
# 作者：分析团队
# 日期：2024-12-19
# ==============================================================================

library(tidyverse)
library(lme4)
library(lmerTest)

# 设置工作目录
setwd("/home/data2/fangcong2/Cos_cohord")

# 创建日志
log_file <- "result/functional_metabolome_analysis/logs/12_metabolome_differential.log"
sink(log_file, split = TRUE)

cat("========================================\n")
cat("代谢组学差异分析\n")
cat("开始时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("========================================\n\n")

# ==============================================================================
# 1. 加载数据
# ==============================================================================
cat("1. 加载代谢组学数据...\n")

metabo_data <- read.csv("result/functional_metabolome_analysis/02_metabolome_analysis/data/metabolites_with_metadata.csv",
                        stringsAsFactors = FALSE, check.names = FALSE)

cat("  - 样本数:", nrow(metabo_data), "\n")
cat("  - 总列数:", ncol(metabo_data), "\n")

# 提取代谢物列（排除元数据列）
meta_cols <- c("sample_id", "participant_id", "timepoint", "Pregnancy.Outcome")
metabolite_cols <- setdiff(names(metabo_data), meta_cols)

cat("  - 代谢物数:", length(metabolite_cols), "\n")

# 转换Pregnancy.Outcome为文本
metabo_data$Outcome <- ifelse(metabo_data$Pregnancy.Outcome == 1, "Success", "Failed")
metabo_data$Outcome <- factor(metabo_data$Outcome, levels = c("Failed", "Success"))

cat("  - 妊娠成功:", sum(metabo_data$Outcome == "Success"), "\n")
cat("  - 妊娠失败:", sum(metabo_data$Outcome == "Failed"), "\n\n")

# 转换时间点为因子
metabo_data$timepoint_f <- factor(metabo_data$timepoint, levels = 1:6)

# ==============================================================================
# 2. LMM总体差异分析
# ==============================================================================
cat("2. LMM总体差异分析...\n")
cat("  - 模型: metabolite ~ Outcome + timepoint_f + (1|participant_id)\n\n")

lmm_results <- data.frame()

for (i in 1:length(metabolite_cols)) {
  metabolite <- metabolite_cols[i]
  
  if (i %% 100 == 0) {
    cat("  - 进度:", i, "/", length(metabolite_cols), "\n")
  }
  
  tryCatch({
    # 准备数据
    test_data <- metabo_data %>%
      select(sample_id, participant_id, timepoint_f, Outcome, all_of(metabolite)) %>%
      rename(metabolite_value = all_of(metabolite)) %>%
      filter(!is.na(metabolite_value))
    
    # 检查是否有足够的数据
    if (nrow(test_data) < 20) next
    
    # 拟合LMM
    model <- lmer(metabolite_value ~ Outcome + timepoint_f + (1|participant_id),
                  data = test_data, REML = FALSE)
    
    # 提取结果
    coef_summary <- summary(model)$coefficients
    
    if ("OutcomeSuccess" %in% rownames(coef_summary)) {
      estimate <- coef_summary["OutcomeSuccess", "Estimate"]
      se <- coef_summary["OutcomeSuccess", "Std. Error"]
      t_value <- coef_summary["OutcomeSuccess", "t value"]
      p_value <- coef_summary["OutcomeSuccess", "Pr(>|t|)"]
      
      # 计算效应量（Cohen's d）
      residual_sd <- sigma(model)
      cohens_d <- estimate / residual_sd
      
      lmm_results <- rbind(lmm_results, data.frame(
        metabolite = metabolite,
        estimate = estimate,
        se = se,
        t_value = t_value,
        p_value = p_value,
        cohens_d = cohens_d,
        n_samples = nrow(test_data)
      ))
    }
  }, error = function(e) {
    # 跳过有问题的代谢物
  })
}

# 检查是否有结果
if (nrow(lmm_results) == 0) {
  cat("\n  - 警告: 没有成功分析的代谢物\n")
  sink()
  quit(save = "no")
}

# FDR校正
lmm_results$q_value <- p.adjust(lmm_results$p_value, method = "BH")

# 排序
lmm_results <- lmm_results %>%
  arrange(p_value)

cat("\n  - 分析完成的代谢物数:", nrow(lmm_results), "\n")
cat("  - 显著代谢物数（p<0.05）:", sum(lmm_results$p_value < 0.05), "\n")
cat("  - 显著代谢物数（q<0.1）:", sum(lmm_results$q_value < 0.1), "\n")
cat("  - 显著代谢物数（q<0.05）:", sum(lmm_results$q_value < 0.05), "\n\n")

cat("  - Top 20 显著代谢物:\n")
print(head(lmm_results, 20))
cat("\n")

# ==============================================================================
# 3. 保存结果
# ==============================================================================
cat("3. 保存结果...\n")

write.csv(lmm_results,
          "result/functional_metabolome_analysis/02_metabolome_analysis/results/differential_metabolites_LMM_overall.csv",
          row.names = FALSE)

cat("  - 已保存LMM总体分析结果\n\n")

cat("========================================\n")
cat("代谢组学差异分析完成\n")
cat("结束时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("========================================\n")

sink()

