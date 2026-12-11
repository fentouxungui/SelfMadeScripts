library(Seurat)
library(SeuratDisk)
cds <- readRDS('./GSE308920_NGS2740.sce.Cohort0TumoronlyNoPrimary.sparse(1).rds')
cds
rownames(cds) <- rowData(cds)$Symbol
class(cds)
# 检查是否有重复的基因名
sum(duplicated(rownames(cds)))

# 如果有重复，使用 make.unique() 使其唯一
if (any(duplicated(rownames(cds)))) {
  rownames(cds) <- make.unique(rownames(cds))
  cat("已处理重复的基因名\n")
}

# 将下划线替换为短横线（Seurat 要求）
rownames(cds) <- gsub("_", "-", rownames(cds))

obj <- as.Seurat(cds)
obj

DimPlot(obj,group.by = 'cluster', split.by = 'Tissue', label = TRUE)
FeaturePlot(obj, features = c('Epcam', 'Pdgfra', 'Ptprc'))
head(obj@meta.data)
Reductions(obj)

# 也可以尝试以下代码
# 如果 as.Seurat() 失败，可以尝试下面注释掉的"方式2"
# # 方式2：手动创建 Seurat 对象（包含降维结果）
# obj <- CreateSeuratObject(counts = assay(cds), meta.data = as.data.frame(colData(cds)))
#
# # 导入降维结果
# # 检查 SCE 对象中有哪些降维结果
# reducedDims(cds)
#
# # 导入 PCA
# if ("PCA" %in% names(reducedDims(cds))) {
#   obj[["pca"]] <- CreateDimReducObject(
#     embeddings = reducedDim(cds, "PCA"),
#     key = "PC_",
#     assay = "RNA"
#   )
# }
#
# # 导入 UMAP
# if ("UMAP" %in% names(reducedDims(cds))) {
#   obj[["umap"]] <- CreateDimReducObject(
#     embeddings = reducedDim(cds, "UMAP"),
#     key = "UMAP_",
#     assay = "RNA"
#   )
# }
#
# # 导入 t-SNE（如果存在）
# if ("TSNE" %in% names(reducedDims(cds))) {
#   obj[["tsne"]] <- CreateDimReducObject(
#     embeddings = reducedDim(cds, "TSNE"),
#     key = "tSNE_",
#     assay = "RNA"
#   )
# }
