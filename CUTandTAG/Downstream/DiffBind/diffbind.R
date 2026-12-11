# 加载核心包
library(DiffBind)
library(DESeq2)

cat(">>>>>>>>>>> Step 1: Loading SampleSheet and Peaks <<<<<<<<<<<\n")
# 1. 读入样本表，构建 DiffBind 核心对象
db_obj <- dba(sampleSheet="samplesheet.csv")

# 2. 统计各个样本之间 Peak 的重叠情况，并计算共识 Peak 区间 (Consensus)
# minOverlap=2 代表一个位点至少在 2 个样本中被检测到才纳入差异计算池
db_obj <- dba.count(db_obj, minOverlap=2, score=DBA_SCORE_READS)

# 
# cat("\n>>>>>>>>>>> Step 2: Injecting Greenlist Size Factors <<<<<<<<<<<\n")
# # 3. 读取你之前算好的 Greenlist 因子文件
# gl_data <- read.table("../greenlist_size_factors.txt", header=TRUE, sep="\t", check.names=FALSE)
# rownames(gl_data) <- db_obj$samples$SampleID
# 
# 
# # 💡 极其重要：确保因子的顺序与 DiffBind 对象内部的样本顺序完全一致！
# # 我们通过匹配 SampleID 来重新排序因子向量
# db_samples <- dba.show(db_obj)$ID
# matched_factors <- gl_data$SizeFactor[match(db_samples, rownames(gl_data))]
# names(matched_factors) <- db_samples
# 
# print("DiffBind 内部样本顺序：")
# print(db_samples)
# print("对应的 Greenlist 归一化因子：")
# print(matched_factors)

# 4. 核心文献复现：在归一化步骤中注入外部因子
# - dba.normalize 允许传入一个由名称对应的数值向量作为自定义大小因子 (sizeFactors)
# - library=DBA_LIBSIZE_USER 告诉 DiffBind 放弃使用总 Reads 数，强制使用用户给定的因子
db_obj <- dba.normalize(db_obj, 
                        # normalize=matched_factors, 
                        library=DBA_LIBSIZE_FULL,
                        method=DBA_DESEQ2)


cat("\n>>>>>>>>>>> Step 3: Running Differential Analysis <<<<<<<<<<<\n")
# 5. 建立对比矩阵：依据 Condition 列（即 Treat vs Control / Runx1 vs IgG）
db_obj <- dba.contrast(db_obj, categories=DBA_CONDITION)

# 6. 调用 DESeq2 算法执行差异分析
db_obj <- dba.analyze(db_obj, method=DBA_DESEQ2)


cat("\n>>>>>>>>>>> Step 4: Exporting Results & Plotting <<<<<<<<<<<\n")
# 7. 提取差异分析显著的位点 (默认阈值 FDR < 0.05)
diff_res <- dba.report(db_obj, method=DBA_DESEQ2, th = 1)

# 转换为标准的 Data.frame 并保存为 Excel 可读的 CSV 表格
diff_res_df <- as.data.frame(diff_res)
write.csv(diff_res_df, file="Runx1_vs_IgG_differential_peaks.csv", row.names=FALSE)
cat("差异分析完成！结果已保存至: Runx1_vs_IgG_differential_peaks.csv\n")

# 8. 绘制生信高分图表
# A. 样本间相关性热图（基于 Greenlist 矫正后的定量结果）
pdf("DiffBind_Sample_Correlation_Heatmap.pdf")
dba.plotHeatmap(db_obj, correlations=TRUE)
dev.off()

# B. 差异显著性火山图
pdf("DiffBind_Volcano_Plot.pdf")
dba.plotVolcano(db_obj)
dev.off()

# C. 差异结合模式的主成分分析图 (PCA)
pdf("DiffBind_PCA_Plot.pdf")
dba.plotPCA(db_obj, attributes=DBA_CONDITION)
dev.off()

