# ============================================================
# 01_download_data.R
# 下载GSE348945数据集
# 数据集: Bulk RNA-seq of paired colorectal cancer and adjacent tissues
# 样本: 20个 (10对配对: Tumor_A-J vs Normal_A-J)
#
# 注意: GSE348945的series matrix不含表达数据，
# 需要从补充文件下载count矩阵
# ============================================================

library(GEOquery)
library(SummarizedExperiment)
library(stringr)

# ---- 参数设置 ----
gse_id <- "GSE348945"
data_dir <- "data"

# ============================================================
# 步骤1: 用getGEO获取样本信息（表达矩阵为空，只用pdata）
# ============================================================
cat(sprintf("正在下载 %s 样本信息...\n", gse_id))
gse <- getGEO(gse_id, destdir = data_dir, GSEMatrix = TRUE)
eset <- gse[[1]]
cat(sprintf("对象类: %s\n", class(eset)[1]))

# 提取样本表型信息
if (inherits(eset, "SummarizedExperiment")) {
  pdata <- as.data.frame(colData(eset))
} else {
  pdata <- pData(eset)
}
cat(sprintf("样本数: %d, 表型列数: %d\n", nrow(pdata), ncol(pdata)))

# ============================================================
# 步骤2: 下载补充文件 (raw counts gene-level)
# 为什么用RC.gene: 
#   1. gene-level比transcript-level更适合基因差异表达
#   2. Raw counts是limma-voom/edgeR/DESeq2的标准输入
#   3. TPM已标准化，不适合差异检验（破坏count的离散分布假设）
# ============================================================
supp_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE348nnn/GSE348945/suppl/GSE348945_RC.gene.txt.gz"
supp_file <- file.path(data_dir, "GSE348945_RC.gene.txt.gz")

if (!file.exists(supp_file)) {
  cat(sprintf("正在下载补充文件: %s\n", supp_url))
  download.file(supp_url, supp_file, mode = "wb")
  cat("下载完成!\n")
} else {
  cat("补充文件已存在，跳过下载\n")
}

# ============================================================
# 步骤3: 解析count矩阵
# ============================================================
cat("解析count矩阵...\n")
expr_mat <- as.matrix(read.table(gzfile(supp_file),
                                 header = TRUE, sep = "\t",
                                 row.names = 1, check.names = FALSE,
                                 stringsAsFactors = FALSE))

cat(sprintf("表达矩阵维度: %d 基因 x %d 样本\n", nrow(expr_mat), ncol(expr_mat)))
cat("前5个基因ID:", head(rownames(expr_mat), 5), "\n")
cat("前5个样本名:", head(colnames(expr_mat), 5), "\n")
cat("表达值范围:", range(expr_mat), "\n")
cat("是否为整数count:", all(expr_mat == floor(expr_mat)), "\n")

# ============================================================
# 步骤4: 匹配样本名并解析分组信息
# ============================================================
# 补充文件的列名可能是GSM号或样本名
# pdata中的样本名是GSM号
geo_ids <- rownames(pdata)  # GSM10084179 等
supp_cols <- colnames(expr_mat)

cat("\n补充文件列名:", head(supp_cols, 5), "\n")
cat("GEO样本ID:", head(geo_ids, 5), "\n")

# 尝试匹配: 补充文件列名可能包含GSM号或需要通过title匹配
if (all(supp_cols %in% geo_ids)) {
  # 列名就是GSM号，直接匹配
  cat("补充文件列名与GEO ID直接匹配\n")
  sample_order <- match(supp_cols, geo_ids)
} else {
  # 尝试从pdata的title列匹配
  if ("title" %in% colnames(pdata)) {
    # 补充文件列名可能是 Tumor_A, Normal_A 等
    # pdata title 也可能是类似格式
    cat("pdata title列:", head(pdata$title, 5), "\n")

    # 检查补充文件列名是否在title中
    if (all(supp_cols %in% pdata$title)) {
      sample_order <- match(supp_cols, pdata$title)
      cat("通过title列匹配成功\n")
    } else {
      # 尝试模糊匹配或直接用补充文件列名
      cat("无法自动匹配，使用补充文件列名作为样本信息\n")
      # 从补充文件列名解析分组
      sample_order <- NULL
    }
  } else {
    sample_order <- NULL
  }
}

# 解析分组和配对信息
if (!is.null(sample_order)) {
  sample_titles <- pdata$title[sample_order]
  sample_geo_ids <- geo_ids[sample_order]
} else {
  sample_titles <- supp_cols
  sample_geo_ids <- supp_cols
}

# 打印样本标题供调试
cat("\n样本标题:\n")
print(sample_titles)

# 解析分组: Tumor vs Normal
# 为什么用正则: 样本名中包含Tumor/Normal关键字
group <- ifelse(str_detect(sample_titles, "(?i)tumor"), "Tumor",
                ifelse(str_detect(sample_titles, "(?i)normal"), "Normal", "Unknown"))

# 解析配对信息: 提取字母标识 (A, B, C, ...)
patient_id <- str_extract(sample_titles, "[A-J]")

# 如果patient_id为空，尝试从列名提取
if (all(is.na(patient_id))) {
  patient_id <- str_extract(supp_cols, "[A-J]")
}

# 构建样本信息表
sample_info <- data.frame(
  sample_id = supp_cols,
  geo_id = sample_geo_ids,
  title = sample_titles,
  group = factor(group, levels = c("Normal", "Tumor")),
  patient = factor(patient_id),
  row.names = supp_cols
)

cat("\n样本信息表:\n")
print(sample_info)

# 检查配对完整性
pair_check <- table(sample_info$patient, sample_info$group)
cat("\n配对检查:\n")
print(pair_check)

# 检查分组是否正确识别
if (any(sample_info$group == "Unknown")) {
  cat("\n警告: 部分样本分组未识别!\n")
  cat("未识别样本:\n")
  print(sample_info[sample_info$group == "Unknown", ])
}

# ============================================================
# 步骤5: 保存数据
# ============================================================
# 重命名表达矩阵列名为样本ID
colnames(expr_mat) <- rownames(sample_info)

save(expr_mat, sample_info, pdata,
     file = file.path(data_dir, "gse348945_raw.RData"))

write.csv(sample_info, file = file.path(data_dir, "sample_info.csv"),
          row.names = FALSE)

cat(sprintf("\n数据已保存! %d 基因 x %d 样本\n", nrow(expr_mat), ncol(expr_mat)))
cat("文件: data/gse348945_raw.RData\n")
cat("样本信息: data/sample_info.csv\n")