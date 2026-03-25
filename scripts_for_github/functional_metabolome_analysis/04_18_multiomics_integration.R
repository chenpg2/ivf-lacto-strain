#!/usr/bin/env Rscript
# ============================================================================
# Script: 18_multiomics_integration.R
# Description: 多组学整合分析 - 关联功能通路与代谢物
# Author: Analysis Pipeline
# Date: 2025-12-20
# ============================================================================

library(tidyverse)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# 设置输出目录
output_dir <- "result/functional_metabolome_analysis/03_multiomics_integration"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "logs"), recursive = TRUE, showWarnings = FALSE)

# 设置日志
log_file <- file.path(output_dir, "logs", "18_multiomics_integration.log")
sink(log_file, append = FALSE, split = TRUE)

cat("========================================\n")
cat("多组学整合分析\n")
cat("========================================\n")
cat("开始时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# ============================================================================
# 1. 加载数据
# ============================================================================
cat("1. 加载数据...\n")

# 功能通路数据
pathway_data <- read.csv("result/functional_metabolome_analysis/01_functional_gene_analysis/data/pathway_with_metadata.csv")
pathway_diff <- read.csv("result/functional_metabolome_analysis/01_functional_gene_analysis/results/differential_pathways_LMM_overall.csv")

# 代谢组学数据
metabo_data <- read.csv("result/functional_metabolome_analysis/02_metabolome_analysis/data/metabolites_with_metadata.csv")
metabo_diff <- read.csv("result/functional_metabolome_analysis/02_metabolome_analysis/results/differential_metabolites_LMM_overall.csv")

cat("  - 功能通路: ", ncol(pathway_data) - 4, "个通路\n")
cat("  - 代谢物: ", ncol(metabo_data) - 4, "个代谢物\n")
cat("  - 显著通路 (p<0.05): ", sum(pathway_diff$p_value < 0.05), "个\n")
cat("  - 显著代谢物 (p<0.05): ", sum(metabo_diff$p_value < 0.05), "个\n\n")

# ============================================================================
# 2. 筛选显著特征
# ============================================================================
cat("2. 筛选显著特征...\n")

# 显著通路（p<0.05）
sig_pathways <- pathway_diff %>%
  filter(p_value < 0.05) %>%
  pull(pathway)

cat("  - 显著通路数量:", length(sig_pathways), "\n")

# 显著代谢物（p<0.05）
sig_metabolites <- metabo_diff %>%
  filter(p_value < 0.05) %>%
  pull(metabolite)

cat("  - 显著代谢物数量:", length(sig_metabolites), "\n\n")

# ============================================================================
# 3. 提取共同样本
# ============================================================================
cat("3. 提取共同样本...\n")

common_samples <- intersect(pathway_data$sample_id, metabo_data$sample_id)
cat("  - 共同样本数:", length(common_samples), "\n\n")

# 提取显著特征的丰度矩阵
pathway_matrix <- pathway_data %>%
  filter(sample_id %in% common_samples) %>%
  select(sample_id, all_of(sig_pathways)) %>%
  column_to_rownames("sample_id")

metabo_matrix <- metabo_data %>%
  filter(sample_id %in% common_samples) %>%
  select(sample_id, all_of(sig_metabolites)) %>%
  column_to_rownames("sample_id")

# 确保样本顺序一致
metabo_matrix <- metabo_matrix[rownames(pathway_matrix), ]

cat("  - 通路矩阵:", nrow(pathway_matrix), "样本 ×", ncol(pathway_matrix), "通路\n")
cat("  - 代谢物矩阵:", nrow(metabo_matrix), "样本 ×", ncol(metabo_matrix), "代谢物\n\n")

# ============================================================================
# 4. 计算Spearman相关性
# ============================================================================
cat("4. 计算Spearman相关性...\n")
cat("  - 这可能需要几分钟...\n")

# 初始化结果矩阵
cor_matrix <- matrix(NA, nrow = ncol(pathway_matrix), ncol = ncol(metabo_matrix))
rownames(cor_matrix) <- colnames(pathway_matrix)
colnames(cor_matrix) <- colnames(metabo_matrix)

p_matrix <- matrix(NA, nrow = ncol(pathway_matrix), ncol = ncol(metabo_matrix))
rownames(p_matrix) <- colnames(pathway_matrix)
colnames(p_matrix) <- colnames(metabo_matrix)

# 计算相关性
for (i in 1:ncol(pathway_matrix)) {
  if (i %% 10 == 0) cat("    进度:", i, "/", ncol(pathway_matrix), "\n")
  
  for (j in 1:ncol(metabo_matrix)) {
    test_result <- cor.test(pathway_matrix[, i], metabo_matrix[, j], 
                           method = "spearman", exact = FALSE)
    cor_matrix[i, j] <- test_result$estimate
    p_matrix[i, j] <- test_result$p.value
  }
}

cat("  - 相关性计算完成\n\n")

# ============================================================================
# 5. 筛选显著关联
# ============================================================================
cat("5. 筛选显著关联...\n")

# 转换为长格式
cor_long <- as.data.frame(cor_matrix) %>%
  rownames_to_column("pathway") %>%
  pivot_longer(cols = -pathway, names_to = "metabolite", values_to = "rho")

p_long <- as.data.frame(p_matrix) %>%
  rownames_to_column("pathway") %>%
  pivot_longer(cols = -pathway, names_to = "metabolite", values_to = "p_value")

# 合并
cor_results <- cor_long %>%
  left_join(p_long, by = c("pathway", "metabolite"))

# 筛选显著关联（|rho| > 0.3, p < 0.05）
sig_associations <- cor_results %>%
  filter(abs(rho) > 0.3, p_value < 0.05) %>%
  arrange(desc(abs(rho)))

cat("  - 显著关联数量 (|rho|>0.3, p<0.05):", nrow(sig_associations), "\n")
cat("  - 正相关:", sum(sig_associations$rho > 0), "\n")
cat("  - 负相关:", sum(sig_associations$rho < 0), "\n\n")

# 保存结果
write.csv(cor_results, 
          file.path(output_dir, "results", "pathway_metabolite_correlations_all.csv"),
          row.names = FALSE)

write.csv(sig_associations,
          file.path(output_dir, "results", "pathway_metabolite_correlations_significant.csv"),
          row.names = FALSE)

cat("  - 结果已保存\n\n")

# ============================================================================
# 6. 统计各通路的关联数量
# ============================================================================
cat("6. 统计各通路的关联数量...\n")

pathway_summary <- sig_associations %>%
  group_by(pathway) %>%
  summarise(
    n_associations = n(),
    n_positive = sum(rho > 0),
    n_negative = sum(rho < 0),
    mean_rho = mean(abs(rho)),
    max_rho = max(abs(rho))
  ) %>%
  arrange(desc(n_associations))

write.csv(pathway_summary,
          file.path(output_dir, "results", "pathway_association_summary.csv"),
          row.names = FALSE)

print(head(pathway_summary, 10))
cat("\n")

cat("完成时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
sink()

