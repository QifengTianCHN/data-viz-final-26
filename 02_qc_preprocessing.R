# ============================================================
# 02_qc_preprocessing.R
# 质量控制与数据预处理
# 包括: 探针注释、过滤、标准化、PCA
# ============================================================

library(limma)
library(edgeR)
library(ggplot2)
library(factoextra)
library(stringr)

# ---- 加载数据 ----
load("data/gse348945_raw.RData")

# ---- 步骤1: 探针ID -> 基因Symbol注释 ----
# 为什么需要注释: GEO数据的行名可能是探针ID或Ensembl ID，
# 需要映射到基因Symbol才能做生物学解释

# 检查行名格式
feature_ids <- rownames(expr_mat)
cat("前20个特征ID:\n")
print(head(feature_ids, 20))
cat(sprintf("总特征数: %d\n", length(feature_ids)))

# 调试: 检查ID格式分布
n_ensembl <- sum(str_detect(feature_ids, "^ENS"), na.rm = TRUE)
n_entrez  <- sum(str_detect(feature_ids, "^\\d+$"), na.rm = TRUE)
n_symbol  <- sum(str_detect(feature_ids, "^[A-Z][A-Z0-9_]*"), na.rm = TRUE)
cat(sprintf("ID格式: Ensembl=%d, Entrez=%d, Symbol-like=%d\n",
            n_ensembl, n_entrez, n_symbol))

# fdata 在新版流程中不再使用（count矩阵行名即为基因ID）
# 直接根据行名格式判断ID类型并注释
symbol_cols <- character(0)

# 方法1: 如果fData中有symbol列，直接使用
if (length(symbol_cols) > 0) {
  gene_symbols <- as.character(fdata[[symbol_cols[1]]])
  cat(sprintf("使用fData列 '%s' 作为基因Symbol\n", symbol_cols[1]))
} else {
  # 方法2: 用org.Hs.eg.db注释
  cat("使用org.Hs.eg.db进行注释...\n")
  suppressMessages(library(org.Hs.eg.db))

  # 判断主要ID类型 (用比例而非all，容忍少量异常ID)
  # 为什么用比例: 实际数据可能混入少量控制探针或异常ID
  # 只要>80%符合某格式就按该格式处理
  n_total <- length(feature_ids)
  id_ratio_ens <- if (n_total > 0) n_ensembl / n_total else 0
  id_ratio_ent <- if (n_total > 0) n_entrez / n_total else 0

  gene_symbols <- NULL

  if (id_ratio_ens > 0.8) {
    # Ensembl ID -> Symbol
    cat("主要ID类型: Ensembl\n")
    valid_keys <- feature_ids[str_detect(feature_ids, "^ENS")]
    mapping <- tryCatch(
      mapIds(org.Hs.eg.db, keys = valid_keys,
             column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"),
      error = function(e) { cat("Ensembl映射失败:", e$message, "\n"); NULL }
    )
    if (!is.null(mapping)) {
      gene_symbols <- setNames(rep(NA, length(feature_ids)), feature_ids)
      gene_symbols[valid_keys] <- mapping[valid_keys]
    }
  } else if (id_ratio_ent > 0.8) {
    # Entrez ID -> Symbol
    cat("主要ID类型: Entrez\n")
    valid_keys <- feature_ids[str_detect(feature_ids, "^\\d+$")]
    mapping <- tryCatch(
      mapIds(org.Hs.eg.db, keys = valid_keys,
             column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"),
      error = function(e) { cat("Entrez映射失败:", e$message, "\n"); NULL }
    )
    if (!is.null(mapping)) {
      gene_symbols <- setNames(rep(NA, length(feature_ids)), feature_ids)
      gene_symbols[valid_keys] <- mapping[valid_keys]
    }
  }

  # 方法3: 如果以上都失败，直接用feature_ids作为基因名
  if (is.null(gene_symbols)) {
    cat("ID映射失败或未识别格式，直接使用原始ID作为基因名\n")
    gene_symbols <- setNames(feature_ids, feature_ids)
  }
}

# 合并表达矩阵与注释
annot <- data.frame(
  feature_id = feature_ids,
  gene_symbol = gene_symbols,
  stringsAsFactors = FALSE
)

# 移除没有Symbol的行
annot <- annot[!is.na(annot$gene_symbol) & annot$gene_symbol != "", ]
cat(sprintf("注释成功: %d / %d 特征有基因Symbol\n", nrow(annot), length(feature_ids)))

# 多探针取最大表达值的代表基因
# 为什么取最大: 同一基因多个探针时，取表达最高的探针代表该基因
# 这是GEO分析中常用的策略，保留信息量最大的探针
expr_annot <- expr_mat[annot$feature_id, ]
rownames(expr_annot) <- annot$gene_symbol

# 去重: 同一基因多个探针，取行均值最大的
gene_means <- rowMeans(expr_annot, na.rm = TRUE)
dup_genes <- names(which(table(rownames(expr_annot)) > 1))
if (length(dup_genes) > 0) {
  cat(sprintf("处理 %d 个重复基因(取最高表达)...\n", length(dup_genes)))
  keep <- !duplicated(rownames(expr_annot)) | !duplicated(rownames(expr_annot), fromLast = TRUE)
  # 更精确: 按均值排序后取第一个
  ord <- order(gene_means, decreasing = TRUE)
  expr_annot <- expr_annot[ord, ]
  keep_idx <- !duplicated(rownames(expr_annot))
  expr_annot <- expr_annot[keep_idx, ]
}
cat("去重后基因数:", nrow(expr_annot), "\n")

# ---- 步骤2: 构建DGEList并过滤低表达基因 ----
# 为什么用edgeR的DGEList: edgeR是处理RNA-seq count的标准工具
# 但GEO数据可能已经是log2后的，需要逆转换或直接用limma

# 检查数据是否为count（整数）
is_count <- all(expr_annot == floor(expr_annot), na.rm = TRUE)

if (is_count) {
  cat("数据为count矩阵，使用edgeR流程...\n")
  dge <- DGEList(counts = expr_annot, samples = sample_info)

  # 过滤低表达基因
  # 为什么用filterByExpr: 这是edgeR推荐的自适应过滤方法
  # 保留在足够多样本中有足够高表达的基因，避免低表达基因占多重比较校正的额度
  keep <- filterByExpr(dge, group = sample_info$group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  cat(sprintf("过滤后保留 %d / %d 基因\n", sum(keep), length(keep)))

  # TMM标准化
  # 为什么用TMM: Trimmed Mean of M-values是RNA-seq标准标准化方法
  # 校正库大小和组成偏差，比简单的CPM更准确
  dge <- calcNormFactors(dge, method = "TMM")
  cat("TMM标准化完成\n")

  # 保存DGEList供后续使用
  save(dge, sample_info, file = "data/gse348945_dge.RData")

  # 计算log2 CPM用于质控可视化
  logcpm <- cpm(dge, log = TRUE, prior.count = 2)
} else {
  cat("数据为log2转换后的表达值，直接使用limma流程...\n")
  logcpm <- expr_annot

  # 简单过滤: 至少在2个样本中表达值>阈值
  keep <- rowSums(logcpm > 0) >= 2
  logcpm <- logcpm[keep, ]
  cat(sprintf("过滤后保留 %d 基因\n", nrow(logcpm)))

  # 保存用于后续分析
  expr_filtered <- logcpm
  save(expr_filtered, sample_info, expr_annot, file = "data/gse348945_filtered.RData")
}

# ---- 步骤3: 质量控制可视化 ----

# 图1: 样本表达分布箱线图（描述性统计图 - QC）
# 为什么画箱线图: 检查各样本表达分布是否一致，发现批次效应或异常样本
df_boxplot <- data.frame(
  sample = rep(colnames(logcpm), each = nrow(logcpm)),
  group = rep(sample_info$group, each = nrow(logcpm)),
  expression = as.vector(logcpm)
)
df_boxplot$sample <- factor(df_boxplot$sample, levels = colnames(logcpm))

p1 <- ggplot(df_boxplot, aes(x = sample, y = expression, fill = group)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.5) +
  scale_fill_manual(values = c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")) +
  labs(title = "Sample Expression Distribution (QC)",
       x = "Sample", y = "Log2 Expression",
       fill = "Group") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("results/figures/fig01_boxplot_qc.png", p1, width = 10, height = 6, dpi = 300)
cat("图1已保存: results/figures/fig01_boxplot_qc.png\n")

# 图2: PCA散点图（描述性统计图 - 分组分离）
# 为什么用PCA: 降维可视化，检查两组样本是否自然分离
# 分离良好说明差异显著，分析有意义
pca_result <- prcomp(t(logcpm), scale. = TRUE)
pca_df <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  group = sample_info$group,
  patient = sample_info$patient
)
var_explained <- round(100 * pca_result$sdev^2 / sum(pca_result$sdev^2), 1)

p2 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group, label = patient)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(size = 3, hjust = -0.2, vjust = 0.5) +
  stat_ellipse(level = 0.8, linetype = "dashed") +
  scale_color_manual(values = c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")) +
  labs(title = "PCA: Tumor vs Normal",
       x = sprintf("PC1 (%.1f%%)", var_explained[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained[2]),
       color = "Group") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("results/figures/fig02_pca.png", p2, width = 8, height = 6, dpi = 300)
cat("图2已保存: results/figures/fig02_pca.png\n")

# 保存PCA结果
save(pca_result, pca_df, var_explained, file = "data/pca_result.RData")

cat("\n质控与预处理完成!\n")