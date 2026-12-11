library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(GenomicRanges)

cat(">>>>>>>>>>> Step 6: Peak Annotation <<<<<<<<<<<\n")
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

diff_res <- read.csv('./Runx1_vs_IgG_differential_peaks.csv',stringsAsFactors = FALSE)
head(diff_res)
annotated_peaks <- annotatePeak( GRanges(diff_res), 
                                tssRegion = c(-3000, 3000), 
                                TxDb = txdb, 
                                annoDb = "org.Mm.eg.db")

annotated_df <- as.data.frame(annotated_peaks)
annotated_df <- annotated_df[order(annotated_df$FDR),]
annotated_df[annotated_df$SYMBOL == 'Wif1',]
annotated_df_sig <- annotated_df[annotated_df$p.value < 0.05,]
annotated_df_sig[annotated_df_sig$annotation %in% c('Distal Intergenic'),]

write.csv(annotated_df, file="Runx1_vs_IgG_annotated_peaks.csv", row.names=FALSE)
