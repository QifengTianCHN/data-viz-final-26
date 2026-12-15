# ============================================================
# 00_setup.R
# 环境配置与R包安装
# 项目: GSE348945 结直肠癌配对组织RNA-seq差异表达分析
# ============================================================

# 检查并安装缺失的R包
# 为什么用BiocManager：Bioconductor是生信分析包的标准仓库
# CRAN包用install.packages，Bioconductor包用BiocManager::install


install_if_missing <- function(pkg, repo = "cran") {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("安装包: %s ...\n", pkg))
    if (repo == "cran") {
      install.packages(pkg, repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
    } else if (repo == "bioc") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
      }
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    }
  } else {
    cat(sprintf("已安装: %s\n", pkg))
  }
}

# CRAN包
cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "RColorBrewer",
               "factoextra", "ggpubr", "dplyr", "tidyr", "readr",
               "stringr", "cowplot")
for (pkg in cran_pkgs) install_if_missing(pkg, "cran")

# Bioconductor包
# 为什么选这些包:
#   GEOquery     - 下载GEO数据
#   limma        - 差异表达分析（voom方法，支持配对设计）
#   edgeR        - count数据处理（TMM标准化）
#   DESeq2       - 备选差异分析工具
#   ComplexHeatmap - 高质量热图（投稿标准）
#   clusterProfiler - GO/KEGG通路富集
#   org.Hs.eg.db  - 人类基因注释
#   biomaRt      - Ensembl在线注释（备选）
bioc_pkgs <- c("GEOquery", "limma", "edgeR", "DESeq2",
               "ComplexHeatmap", "clusterProfiler", "org.Hs.eg.db",
               "biomaRt")
for (pkg in bioc_pkgs) install_if_missing(pkg, "bioc")

cat("\n所有包检查/安装完成!\n")
cat("R版本:", R.version.string, "\n")