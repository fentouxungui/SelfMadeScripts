library(DESeq2)

counts_data <- read.table("greenlist_counts.tab", header=TRUE)
counts_data <- counts_data[,c(-4,-7)]
dim(counts_data)
apply(counts_data[,-1:-3], 2, sum)

counts_data <- counts_data[,-1:-3]
dds <- DESeqDataSetFrosumdds <- DESeqDataSetFromMatrix(countData = counts_data, colData = data.frame(row.names=colnames(counts_data)), design = ~ 1)
dds <- estimateSizeFactors(dds)


size_factors <- sizeFactors(dds)
print(size_factors)
write.table(data.frame(SizeFactor = size_factors), file = "greenlist_size_factors_part.txt", quote = FALSE, sep = "\t")
