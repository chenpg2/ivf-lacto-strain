#!/usr/bin/env Rscript
# ==============================================================================
# 功能基因数据预处理
# 目的：加载HUMAnN3通路丰度，过滤，CLR转换
# 作者：分析团队
# 日期：2024-12-19
# ==============================================================================

library(tidyverse)
library(compositions)  # For CLR transformation

# 设置工作目录
setwd("/home/data2/fangcong2/Cos_cohord")

# 创建输出目录
dir.create("result/functional_metabolome_analysis/01_functional_gene_analysis/data", 
           recursive = TRUE, showWarnings = FALSE)

# 创建日志
log_file <- "result/functional_metabolome_analysis/logs/01_functional_preprocessing.log"
sink(log_file, split = TRUE)

cat("========================================\n")
cat("功能基因数据预处理\n")
cat("开始时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("========================================\n\n")

# ==============================================================================
# 1. 加载元数据
# ==============================================================================
cat("1. 加载元数据...\n")
metadata <- read.csv("metadata_clinical.csv", stringsAsFactors = FALSE)
cat("  - 元数据样本数:", nrow(metadata), "\n\n")

# ==============================================================================
# 2. 加载HUMAnN3通路丰度数据
# ==============================================================================
cat("2. 加载HUMAnN3通路丰度数据...\n")
humann_file <- "humann3_analysis/output/merged/pathabundance/all_pathabundance_relab_named.tsv"

pathway_data <- read.table(humann_file, header = TRUE, sep = "\t", 
                           row.names = 1, check.names = FALSE, comment.char = "")
# 去除第一列名称中的"# "
rownames(pathway_data) <- sub("^# ", "", rownames(pathway_data))

cat("  - 原始通路数:", nrow(pathway_data), "\n")
cat("  - 原始样本数:", ncol(pathway_data), "\n\n")

# ==============================================================================
# 3. 过滤UNMAPPED和UNINTEGRATED
# ==============================================================================
cat("3. 过滤UNMAPPED和UNINTEGRATED...\n")
pathway_clean <- pathway_data[!grepl("UNMAPPED|UNINTEGRATED", rownames(pathway_data)), ]
cat("  - 过滤后通路数:", nrow(pathway_clean), "\n\n")

# ==============================================================================
# 4. 提取非分层通路（unstratified）
# ==============================================================================
cat("4. 提取非分层通路...\n")
pathway_unstratified <- pathway_clean[!grepl("\\|", rownames(pathway_clean)), ]
cat("  - 非分层通路数:", nrow(pathway_unstratified), "\n\n")

# ==============================================================================
# 5. 过滤低检出率通路
# ==============================================================================
cat("5. 过滤低检出率通路（检出率 > 10%）...\n")
detection_rate <- rowSums(pathway_unstratified > 0) / ncol(pathway_unstratified)
pathway_filtered <- pathway_unstratified[detection_rate > 0.1, ]
cat("  - 过滤前通路数:", nrow(pathway_unstratified), "\n")
cat("  - 过滤后通路数:", nrow(pathway_filtered), "\n")
cat("  - 检出率范围:", round(range(detection_rate[detection_rate > 0.1]), 3), "\n\n")

# ==============================================================================
# 6. CLR转换
# ==============================================================================
cat("6. 应用CLR转换...\n")

# CLR转换函数
clr_transform <- function(x, epsilon = 1e-6) {
  x_pseudo <- x + epsilon
  log_x <- log(x_pseudo)
  clr_x <- log_x - mean(log_x)
  return(clr_x)
}

# 对每个样本应用CLR转换（按列）
pathway_clr <- apply(pathway_filtered, 2, clr_transform)
rownames(pathway_clr) <- rownames(pathway_filtered)

cat("  - CLR转换完成\n")
cat("  - CLR值范围:", round(range(pathway_clr), 3), "\n\n")

# ==============================================================================
# 7. 与元数据合并
# ==============================================================================
cat("7. 与元数据合并...\n")

# 转置为样本×通路矩阵
pathway_clr_t <- t(pathway_clr)
pathway_df <- as.data.frame(pathway_clr_t)
pathway_df$sample_id <- rownames(pathway_df)

# 合并元数据
pathway_meta <- pathway_df %>%
  left_join(metadata %>% select(sample_id, participant_id, timepoint, Pregnancy.Outcome),
            by = "sample_id")

cat("  - 合并后样本数:", nrow(pathway_meta), "\n")
cat("  - 缺失结局信息样本数:", sum(is.na(pathway_meta$Pregnancy.Outcome)), "\n\n")

# ==============================================================================
# 8. 保存结果
# ==============================================================================
cat("8. 保存预处理结果...\n")

# 保存CLR转换后的通路丰度矩阵（通路×样本）
write.csv(pathway_clr, 
          "result/functional_metabolome_analysis/01_functional_gene_analysis/data/pathway_clr_matrix.csv",
          row.names = TRUE)

# 保存合并元数据的数据框（样本×通路+元数据）
write.csv(pathway_meta,
          "result/functional_metabolome_analysis/01_functional_gene_analysis/data/pathway_with_metadata.csv",
          row.names = FALSE)

# 保存原始过滤后的相对丰度矩阵
write.csv(pathway_filtered,
          "result/functional_metabolome_analysis/01_functional_gene_analysis/data/pathway_relab_filtered.csv",
          row.names = TRUE)

cat("  - 已保存CLR矩阵\n")
cat("  - 已保存合并元数据的数据框\n")
cat("  - 已保存原始相对丰度矩阵\n\n")

# ==============================================================================
# 9. 数据质量检查
# ==============================================================================
cat("9. 数据质量检查...\n")
cat("  - 通路数:", nrow(pathway_clr), "\n")
cat("  - 样本数:", ncol(pathway_clr), "\n")
cat("  - 妊娠成功样本数:", sum(pathway_meta$Pregnancy.Outcome == 1, na.rm = TRUE), "\n")
cat("  - 妊娠失败样本数:", sum(pathway_meta$Pregnancy.Outcome == 0, na.rm = TRUE), "\n")
cat("  - 各时间点样本分布:\n")
print(table(pathway_meta$timepoint, pathway_meta$Pregnancy.Outcome))

cat("\n========================================\n")
cat("功能基因数据预处理完成\n")
cat("结束时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("========================================\n")

sink()

