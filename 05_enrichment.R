# ============================================================
# 05_enrichment.R
# GO通路富集分析 (可选的第6张图)
# 为什么做富集: 差异基因列表本身不够，
# 需要知道这些基因在哪些生物学通路中富集，提供生物学解释
# ============================================================

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(stringr)

# ---- 加载差异表达结果 ----
load("data/dea_results.RData")

# ---- 准备基因列表 ----
# 将Symbol转为Entrez ID用于富集分析
de_sig_genes <- de_sig$gene
cat(sprintf("显著差异基因数: %d\n", length(de_sig_genes)))

# Symbol -> Entrez ID
entrez_ids <- mapIds(org.Hs.eg.db, keys = de_sig_genes,
                     column = "ENTREZID", keytype = "SYMBOL",
                     multiVals = "first")
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
cat(sprintf("映射到Entrez ID: %d\n", length(entrez_ids)))

# ---- GO富集分析 ----
# 为什么用enrichGO: 超几何检验检验差异基因在GO条目中是否过度代表
# 三个ontology: BP(生物过程), CC(细胞组分), MF(分子功能)
# BP最有生物学解释价值

# Biological Process (BP) 富集
ego_bp <- enrichGO(gene = entrez_ids,
                   OrgDb = org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05,
                   readable = TRUE)

cat(sprintf("BP富集到 %d 个GO条目\n", nrow(as.data.frame(ego_bp))))

# 保存富集结果
if (nrow(as.data.frame(ego_bp)) > 0) {
  write.csv(as.data.frame(ego_bp), "results/tables/go_enrichment_bp.csv", row.names = FALSE)

  # ---- 图6: GO富集气泡图 (进阶方法图) ----
  # 为什么画气泡图: 同时展示富集倍数、p值和基因数量
  # 是通路富集的标准可视化方式

  # 取top 20条目
  ego_df <- as.data.frame(ego_bp)
  ego_df <- head(ego_df, 20)
  ego_df$Description <- factor(ego_df$Description, levels = rev(ego_df$Description))

  # 计算基因比例
  ego_df$GeneRatio <- sapply(ego_df$GeneRatio, function(x) {
    parts <- str_split(x, "/")[[1]]
    as.numeric(parts[1]) / as.numeric(parts[2])
  })

  p6 <- ggplot(ego_df, aes(x = GeneRatio, y = Description, size = Count, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "#E64B35", high = "#4DBBD5", name = "adj.P.Val") +
    labs(title = "GO Biological Process Enrichment",
         x = "Gene Ratio",
         y = "GO Term",
         size = "Gene Count") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          axis.text.y = element_text(size = 8))

  ggsave("results/figures/fig06_go_enrichment.png", p6, width = 10, height = 8, dpi = 300)
  cat("图6已保存: results/figures/fig06_go_enrichment.png\n")
} else {
  cat("未富集到显著GO条目\n")
}

# ---- KEGG通路富集 (可选) ----
kegg_enrich <- enrichKEGG(gene = entrez_ids,
                          organism = "hsa",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05)

if (nrow(as.data.frame(kegg_enrich)) > 0) {
  write.csv(as.data.frame(kegg_enrich), "results/tables/kegg_enrichment.csv", row.names = FALSE)
  cat(sprintf("KEGG富集到 %d 个通路\n", nrow(as.data.frame(kegg_enrich))))
}

cat("\n富集分析完成!\n")