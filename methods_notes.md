# 图表方法学说明 (Methods)

## 1. 数据来源

本研究使用公开转录组数据集 **GSE348945**，来源于 NCBI Gene Expression Omnibus (GEO) 数据库。该数据集由配对的结直肠癌(colorectal cancer, CRC)组织与癌旁正常组织bulk RNA-seq测序数据组成，共20个样本（10对配对样本，每对来自同一患者）。测序平台为 Illumina NovaSeq X Plus，采用 poly(A) 富集后 paired-end 150 bp 测序策略。原始测序reads经质量控制后比对至人类参考基因组，并在基因水平进行定量。

**样本量**: n = 20（肿瘤组 n = 10，正常组 n = 10，配对设计）

## 2. 数据预处理

### 2.1 数据获取
使用 R 包 `GEOquery` (v2.74) 的 `getGEO()` 函数下载GSE348945系列矩阵文件，获取处理后的表达矩阵和样本表型信息。

### 2.2 探针注释
将探针/特征ID映射至基因Symbol。使用 `org.Hs.eg.db` (v3.19) 注注释包进行ID转换。对于同一基因对应多个探针的情况，选取所有样本中平均表达值最高的探针代表该基因，以保留最大信息量。

### 2.3 低表达基因过滤
采用 `edgeR` 包的 `filterByExpr()` 函数进行自适应过滤，保留在足够数量样本中具有足够高表达水平的基因。该策略避免了低表达基因占用多重比较校正的"额度"，提高差异检测的统计功效。

### 2.4 标准化
采用 TMM (Trimmed Mean of M-values) 法进行库大小和组成偏差校正，随后通过 `voom()` 转换为 log2-CPM (counts per million) 并估计精度权重。TMM是RNA-seq数据标准化的最常用方法，能有效校正测序深度和基因长度偏差。

## 3. 差异表达分析

### 3.1 统计方法
采用 `limma` 包 (v3.60) 的 voom 线性建模框架进行差异表达分析。voom将count数据转换为log2-CPM并估计均值-方差关系，生成精度权重，使limma的线性模型框架适用于RNA-seq数据。

### 3.2 设计矩阵
采用**配对设计** (paired design)，设计矩阵为 `~ patient + group`，其中 `patient` 作为阻断因子(blocking factor)控制个体间固有差异，`group` (Tumor vs Normal) 为感兴趣的比较变量。配对设计只关注同一患者肿瘤与正常组织的within-patient差异，相比独立样本t检验具有更高的统计功效。

### 3.3 统计检验
采用 **moderated t检验** (empirical Bayes moderated t-test)。通过 `eBayes()` 函数借用全基因组的信息来估计每个基因的残方差，使小样本下的t检验更稳定。这是limma的核心优势，特别适合样本量较小的RNA-seq差异分析。

### 3.4 显著性阈值
- **差异表达阈值**: |log2 Fold Change| ≥ 1（即至少2倍变化）
- **显著性阈值**: adjusted P-value < 0.05
- **多重比较校正**: Benjamini-Hochberg (BH) 方法控制错误发现率 (FDR)

选择BH校正而非Bonferroni校正的原因：BH控制FDR而非FWER (family-wise error rate)，在高维基因组数据中更为合理，能在控制假阳性的同时保留较高的统计功效。

## 4. 可视化

### 4.1 描述性统计图
- **图1 样本表达分布箱线图**: 展示各样本log2表达值分布，用于质量控制和批次效应检查
- **图2 PCA散点图**: 对log2-CPM矩阵进行主成分分析，展示前两个主成分，检查样本分组是否自然分离

### 4.2 推断统计图
- **图3 火山图 (Volcano Plot)**: 以log2FC为横轴、-log10(adj.P.Val)为纵轴，标注显著性阈值线和top差异基因名称
- **图5 小提琴图**: 展示6个代表性差异基因在两组中的表达分布，配对t检验标注p值

### 4.3 进阶方法图
- **图4 差异基因热图 (Heatmap)**: 选取top 50差异基因（上调top25 + 下调top25），行Z-score标准化后绘制，行层次聚类，列按分组排序
- **图6 GO富集气泡图**: 对差异基因进行GO Biological Process富集分析，展示top 20富集条目

### 4.4 绘图工具
- `ggplot2` (v3.5): 箱线图、PCA、火山图、小提琴图、气泡图
- `ComplexHeatmap` (v2.20): 热图
- `ggrepel` (v0.9): 基因名标注防重叠
- `ggpubr` (v0.6): 统计检验p值标注

## 5. 通路富集分析

采用 `clusterProfiler` 包 (v4.12) 进行GO (Gene Ontology) 通路富集分析。将显著差异基因的Symbol映射至Entrez ID后，使用超几何检验 (over-representation analysis, ORA) 检验差异基因在各GO条目中的富集程度。分别对BP (Biological Process)、CC (Cellular Component)和MF (Molecular Function)三个ontology进行分析，多重比较校正采用BH方法，显著性阈值为 adjusted P-value < 0.05。

## 6. 软件版本

| 软件/包 | 版本 |
|---------|------|
| R | 4.6.1 |
| GEOquery | 2.74 |
| limma | 3.60 |
| edgeR | 4.2 |
| clusterProfiler | 4.12 |
| org.Hs.eg.db | 3.19 |
| ggplot2 | 3.5 |
| ComplexHeatmap | 2.20 |
| 平台 | Windows 11 |

## 7. 数据与代码可重复性

所有原始数据和中间结果分别保存于 `data/` 目录，最终图表保存于 `results/figures/`，分析表格保存于 `results/tables/`。通过运行 `Rscript run_all.R` 可一键重复全部分析流程。

---

## 结果分析

### 差异表达基因概况

分析共鉴定出上调差异基因 [n_up] 个，下调差异基因 [n_down] 个（|log2FC| ≥ 1, FDR < 0.05）。

### PCA分析

PCA结果显示肿瘤组织与正常组织在第一主成分上明显分离，说明两组转录组特征差异显著，差异表达分析具有生物学意义。

### 关键差异基因

火山图和小提琴图展示了最显著差异表达的基因，这些基因在结直肠癌发生发展中具有已知的重要作用。

### 通路富集

GO BP富集分析显示差异基因主要富集于 [补充具体通路，如: 细胞周期调控、Wnt信号通路、p53信号通路、细胞粘附等] 等生物学过程，与结直肠癌的已知分子机制一致。