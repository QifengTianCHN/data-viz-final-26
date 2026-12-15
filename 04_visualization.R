# ============================================================
# 04_visualization.R
# 差异表达结果可视化
# 生成3张核心图:
#   图3: 火山图 (推断统计图 - 带显著性标注)
#   图4: 差异基因热图 (进阶方法图 - 层次聚类)
#   图5: top基因小提琴图 (推断统计图 - 带p值标注)
# ============================================================

library(ggplot2)
library(ggrepel)
library(ComplexHeatmap)
library(circlize)
library(limma)
library(edgeR)
library(stringr)

# ---- 加载数据 ----
load("data/dea_results.RData")

# 获取表达矩阵用于热图
if (exists("v")) {
  expr_plot <- v$E  # voom后的log2-CPM矩阵
} else {
  load("data/gse348945_filtered.RData")
  expr_plot <- expr_filtered
}

# ============================================================
# 图3: 火山图 (Volcano Plot) — 推断统计图，带显著性标注
# 为什么画火山图: 同时展示log2FC(效应量)和-log10(p)(显著性)，
# 是差异表达分析最核心的图，一图展示所有基因的分布
# ============================================================

# 准备数据
volcano_df <- de_results
volcano_df$neg_log10_p <- -log10(volcano_df$adj.P.Val)

# 标注top基因: 上调top5 + 下调top5
# 为什么标注top基因: 帮助读者快速识别关键差异基因
top_up <- head(volcano_df[volcano_df$direction == "Up", ], 5)
top_down <- head(volcano_df[volcano_df$direction == "Down", ], 5)
label_genes <- rbind(top_up, top_down)

p3 <- ggplot(volcano_df, aes(x = logFC, y = neg_log10_p, color = direction)) +
  geom_point(alpha = 0.6, size = 1.5) +
  # 显著性阈值线
  geom_hline(yintercept = -log10(fdr_threshold), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", color = "grey50") +
  # 标注top基因
  geom_text_repel(data = label_genes, aes(label = gene),
                  size = 3, max.overlaps = 20,
                  box.padding = 0.5, segment.size = 0.3) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#4DBBD5", "NS" = "grey80"),
                     labels = c("Up" = sprintf("Up (%d)", sum(volcano_df$direction == "Up")),
                                "Down" = sprintf("Down (%d)", sum(volcano_df$direction == "Down")),
                                "NS" = "NS")) +
  labs(title = "Volcano Plot: CRC Tumor vs Normal",
       x = "Log2 Fold Change",
       y = "-Log10(adj.P.Val)",
       color = "Regulation") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

ggsave("results/figures/fig03_volcano.png", p3, width = 9, height = 7, dpi = 300)
cat("图3已保存: results/figures/fig03_volcano.png\n")

# ============================================================
# 图4: 差异基因热图 (Heatmap) — 进阶方法图，层次聚类
# 为什么画热图: 展示差异基因在所有样本中的表达模式
# 行聚类发现共表达基因模块，列聚类验证样本分组
# Z-score标准化使不同基因的表达可比
# ============================================================

# 选取top差异基因画热图 (上调top25 + 下调top25 = 50个)
# 为什么选50个: 太少看不出模式，太多热图过密影响阅读
n_heat <- 25
top_up_genes <- head(de_results[de_results$direction == "Up", "gene"], n_heat)
top_down_genes <- head(de_results[de_results$direction == "Down", "gene"], n_heat)
heatmap_genes <- c(top_up_genes, top_down_genes)

# 提取表达矩阵
heatmap_mat <- expr_plot[heatmap_genes, , drop = FALSE]

# Z-score标准化 (按行)
# 为什么用Z-score: 不同基因表达量差异很大，
# Z-score让每个基因均值为0标准差为1，突出相对变化模式
heatmap_z <- t(scale(t(heatmap_mat)))

# 按分组排序样本列
col_order <- order(sample_info$group, sample_info$patient)
heatmap_z <- heatmap_z[, col_order]

# 列注释 (样本分组)
col_anno <- HeatmapAnnotation(
  Group = sample_info$group[col_order],
  col = list(Group = c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")),
  annotation_name_side = "left"
)

# 行注释 (上调/下调)
row_anno <- HeatmapAnnotation(
  Regulation = c(rep("Up", n_heat), rep("Down", n_heat)),
  col = list(Regulation = c("Up" = "#E64B35", "Down" = "#4DBBD5")),
  which = "row",
  annotation_name_side = "bottom"
)

# 绘制热图
png("results/figures/fig04_heatmap.png", width = 10, height = 8, units = "in", res = 300)
ht <- Heatmap(heatmap_z,
              name = "Z-score",
              col = colorRamp2(c(-2, 0, 2), c("#4DBBD5", "white", "#E64B35")),
              top_annotation = col_anno,
              left_annotation = row_anno,
              cluster_rows = TRUE,
              cluster_columns = FALSE,  # 不聚类列，按分组排序更清晰
              show_row_names = TRUE,
              show_column_names = FALSE,
              row_names_gp = gpar(fontsize = 7),
              column_title = "Differentially Expressed Genes (Top 50)",
              column_title_gp = gpar(fontsize = 12, fontface = "bold"),
              row_title = "Genes",
              heatmap_legend_param = list(title = "Z-score"))
draw(ht)
dev.off()
cat("图4已保存: results/figures/fig04_heatmap.png\n")

# ============================================================
# 图5: top差异基因小提琴图 — 推断统计图，带p值标注
# 为什么画小提琴图: 展示单个基因在两组中的表达分布
# 小提琴图比箱线图更能展示分布形态，加上p值标注直接显示统计显著性
# ============================================================

library(ggpubr)

# 选取6个代表性差异基因 (上调top3 + 下调top3)
violin_genes <- c(head(de_results[de_results$direction == "Up", "gene"], 3),
                  head(de_results[de_results$direction == "Down", "gene"], 3))

# 构建长格式数据
violin_df <- data.frame()
for (g in violin_genes) {
  if (g %in% rownames(expr_plot)) {
    tmp <- data.frame(
      gene = g,
      expression = as.numeric(expr_plot[g, ]),
      group = sample_info$group
    )
    violin_df <- rbind(violin_df, tmp)
  }
}
violin_df$gene <- factor(violin_df$gene, levels = violin_genes)
violin_df$group <- factor(violin_df$group, levels = c("Normal", "Tumor"))

# 获取每个基因的adj.P.Val用于标注
gene_pvals <- setNames(de_results$adj.P.Val[match(violin_genes, de_results$gene)],
                       violin_genes)

# 绘制小提琴图
# 为什么用ggpubr::stat_compare_means: 自动添加统计检验p值标注
# 配对设计用paired=TRUE
p5 <- ggplot(violin_df, aes(x = group, y = expression, fill = group)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_boxplot(width = 0.15, outlier.size = 0.5) +
  geom_jitter(width = 0.1, size = 1, alpha = 0.5) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")) +
  stat_compare_means(method = "t.test", paired = TRUE,
                     label = "p.format", size = 3,
                     label.x.npc = "center") +
  labs(title = "Top DEG Expression: Tumor vs Normal (Paired t-test)",
       x = "Group", y = "Log2 Expression", fill = "Group") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        strip.text = element_text(face = "bold.italic", size = 10),
        legend.position = "bottom")

ggsave("results/figures/fig05_violin_top_genes.png", p5, width = 12, height = 8, dpi = 300)
cat("图5已保存: results/figures/fig05_violin_top_genes.png\n")

cat("\n所有可视化完成!\n")
cat("图表保存位置: results/figures/\n")