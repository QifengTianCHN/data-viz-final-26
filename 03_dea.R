# ============================================================
# 03_dea.R
# 差异表达分析 (Differential Expression Analysis)
# 方法: limma-voom (配对设计)
# 为什么选limma-voom:
#   1. voom将count数据转换为log2-CPM并计算精度权重，
#      使limma的线性模型框架适用于RNA-seq数据
#   2. limma支持配对设计（~patient + condition），
#      比DESeq2的配对设计更直观
#   3. moderated t检验借方差信息，小样本下统计power更高
# ============================================================

library(limma)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(stringr)

# ---- 加载数据 ----
# 尝试加载DGEList（count数据）或过滤后的表达矩阵
if (file.exists("data/gse348945_dge.RData")) {
  load("data/gse348945_dge.RData")
  data_type <- "count"
} else {
  load("data/gse348945_filtered.RData")
  data_type <- "log2"
}

# ---- 构建设计矩阵 ----
# 配对设计: ~ patient + group
# 为什么用配对设计: 同一患者的肿瘤和正常组织配对，
# 控制了个体间固有差异，只关注肿瘤vs正常的within-patient差异
# 这比独立样本t检验power更高，是配对实验的标准分析方法

if (data_type == "count") {
  # limma-voom流程
  # 设计矩阵: patient作为block，group作为感兴趣的比较
  design <- model.matrix(~ 0 + patient + group, data = sample_info)
  # 去掉参考水平对应的列以避免共线性
  # 实际上用~patient+group更标准
  design <- model.matrix(~ patient + group, data = sample_info)
  colnames(design) <- make.names(colnames(design))
  cat("设计矩阵:\n")
  print(head(design, 20))
  cat("列名:", colnames(design), "\n")

  # voom转换
  # 为什么用voom: 将count转换为log2-CPM并估计均值-方差关系
  # 生成精度权重，使limma能正确处理RNA-seq的异方差性
  v <- voom(dge, design, plot = TRUE)
  png("results/figures/fig00_voom_mean_var.png", width = 8, height = 6, units = "in", res = 300)
  v <- voom(dge, design, plot = TRUE)
  dev.off()

  # 线性模型拟合
  fit <- lmFit(v, design)

} else {
  # 已log2转换的数据，直接用limma
  design <- model.matrix(~ patient + group, data = sample_info)
  colnames(design) <- make.names(colnames(design))
  cat("设计矩阵:\n")
  print(head(design, 20))

  fit <- lmFit(expr_filtered, design)
}

# ---- 经验贝叶斯调整 ----
# 为什么用eBayes: moderated t检验
# 借用全基因组的信息来估计每个基因的方差，
# 使小样本下的t检验更稳定，这是limma的核心优势
fit <- eBayes(fit, trend = TRUE)

# ---- 提取差异表达结果 ----
# 找到groupTumor列
group_col <- grep("groupTumor|group_Tumor", colnames(design), value = TRUE)
if (length(group_col) == 0) {
  group_col <- colnames(design)[grep("group", colnames(design))]
}
cat(sprintf("比较列: %s\n", group_col))

de_results <- topTable(fit, coef = group_col, number = Inf, sort.by = "P")
de_results$gene <- rownames(de_results)

# ---- 定义显著性阈值 ----
# 为什么选这些阈值:
#   |log2FC| > 1: 即2倍变化，生物学上有意义的最低阈值
#   adj.P.Val < 0.05: FDR校正后5%，控制假阳性率
#   BH校正: 生信领域标准，控制FDR而非FWER，适合高维数据
lfc_threshold <- 1
fdr_threshold <- 0.05

de_results$significance <- "NS"
de_results$significance[de_results$adj.P.Val < fdr_threshold &
                          abs(de_results$logFC) >= lfc_threshold] <- "SIG"
de_results$direction <- "NS"
de_results$direction[de_results$adj.P.Val < fdr_threshold &
                       de_results$logFC >= lfc_threshold] <- "Up"
de_results$direction[de_results$adj.P.Val < fdr_threshold &
                       de_results$logFC <= -lfc_threshold] <- "Down"

n_up <- sum(de_results$direction == "Up")
n_down <- sum(de_results$direction == "Down")
cat(sprintf("\n差异基因: 上调 %d, 下调 %d, 总计 %d\n", n_up, n_down, n_up + n_down))

# ---- 保存结果 ----
write.csv(de_results, "results/tables/de_all_genes.csv", row.names = FALSE)

# 保存显著差异基因
de_sig <- de_results[de_results$significance == "SIG", ]
write.csv(de_sig, "results/tables/de_significant.csv", row.names = FALSE)

# 保存top基因（按p值排序，前50）
de_top <- head(de_results, 50)
write.csv(de_top, "results/tables/de_top50.csv", row.names = FALSE)

# 保存模型对象供可视化使用
if (data_type == "count") {
  save(fit, v, de_results, de_sig, design, sample_info,
       lfc_threshold, fdr_threshold,
       file = "data/dea_results.RData")
} else {
  save(fit, de_results, de_sig, design, sample_info,
       lfc_threshold, fdr_threshold,
       file = "data/dea_results.RData")
}

cat("\n差异表达分析完成!\n")
cat("结果已保存到 results/tables/\n")