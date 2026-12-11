library(Seurat)
library(qs2)

seurat_obj <- qs_read('../merged.qs2')
table(seurat_obj@meta.data$orig.ident)
Idents(seurat_obj) <- 'orig.ident'
seurat_obj <- subset(seurat_obj, idents = 'mouse-SI-Ai14-pregnancy')

pbmc.data <- Read10X_h5(filename = "../../../../../CellBender/cellbender_seurat.h5", use.names = FALSE) # gene id
pbmc.data[1:5,1:5]
tail(pbmc.data)
pbmc.data <- pbmc.data[grepl("^ENSMUSG", rownames(pbmc.data)),]
pbmc.data <- pbmc.data[,colnames(seurat_obj)]
dim(pbmc.data)

all(colnames(pbmc.data) == rownames(seurat_obj@meta.data))
new_seurat <- CreateSeuratObject(counts = pbmc.data, meta.data = seurat_obj@meta.data)
new_seurat[["RNA"]] <- as(new_seurat[["RNA"]], "Assay")

library(sceasy)
library(reticulate)
use_condaenv("/home/xilab/software/miniconda-envs/scvi-tools", required = TRUE)
dir.create("h5ad_folder")
sceasy::convertFormat(new_seurat, from="seurat", to="anndata", outFile="h5ad_folder/eec.h5ad")
