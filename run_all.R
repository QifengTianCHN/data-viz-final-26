# ============================================================
# run_all.R
# 一键运行全部分析流程
# 使用方法: Rscript run_all.R
# ============================================================

# 设置工作目录 (修改为你的实际路径)
# setwd("D:/田奇峰/课程/数据分析与制图/期末作业/data and code")

# 记时开始
start_time <- Sys.time()
cat(sprintf("分析开始: %s\n\n", start_time))

# 步骤0: 环境配置 (首次运行需要)
cat("=" == rep("=", 60), "\n")
cat("步骤0: 检查R包\n")
cat("=" == rep("=", 60), "\n")
source("00_setup.R")

# 步骤1: 下载数据
cat("\n", rep("=", 60), "\n")
cat("步骤1: 下载GSE348945数据\n")
cat(rep("=", 60), "\n")
source("01_download_data.R")

# 步骤2: 质控与预处理
cat("\n", rep("=", 60), "\n")
cat("步骤2: 质控与预处理\n")
cat(rep("=", 60), "\n")
source("02_qc_preprocessing.R")

# 步骤3: 差异表达分析
cat("\n", rep("=", 60), "\n")
cat("步骤3: 差异表达分析\n")
cat(rep("=", 60), "\n")
source("03_dea.R")

# 步骤4: 可视化
cat("\n", rep("=", 60), "\n")
cat("步骤4: 可视化\n")
cat(rep("=", 60), "\n")
source("04_visualization.R")

# 步骤5: 通路富集
cat("\n", rep("=", 60), "\n")
cat("步骤5: GO富集分析\n")
cat(rep("=", 60), "\n")
source("05_enrichment.R")

# 计时结束
end_time <- Sys.time()
elapsed <- difftime(end_time, start_time, units = "mins")

cat("\n", rep("=", 60), "\n")
cat(sprintf("全部分析完成!\n"))
cat(sprintf("总耗时: %.1f 分钟\n", as.numeric(elapsed)))
cat(sprintf("结束时间: %s\n", end_time))
cat(rep("=", 60), "\n")
cat("\n输出文件:\n")
cat("  图表: results/figures/fig01-06*.png\n")
cat("  表格: results/tables/*.csv\n")
cat("  Methods说明: methods_notes.md\n")