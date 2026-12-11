# Find enhancers from ATACseq peaks

## Unique peaks (Optional)

```shell
bedtools intersect -v \
-a EE_peaks.narrowPeak \
-b EC_peaks.narrowPeak \
> EE_unique_peaks.bed
```

## Filter peaks by qvalue

```R
peaks_df <- read.delim('EE_unique_peaks.bed',header = FALSE)
colnames(peaks_df) <- c('chrom', 'start', 'end', 'name', 'score', 'strand', 'signalValue', 'pValue', 'qValue', 'peak')
hist(peaks_df$score, xlim = c(0, 1000), breaks = 5000)
hist(peaks_df$qValue, xlim = c(0, 200), breaks = 5000)
table(peaks_df$qValue > 20)
peaks_df <- peaks_df[peaks_df$qValue > 20,]
peaks_df <- peaks_df[!duplicated(peaks_df[,c('chrom','start', 'end')]),]
write.table(peaks_df, row.names = FALSE, quote = FALSE, col.names = FALSE,sep = '\t', file = 'filtered.narrowPeak')

```

## Motif enrichment - Run homer

```shell
findMotifsGenome.pl filtered.narrowPeak dm6 homer_motif_results  -size given  -len 8,10,12  -mask  -p 12
```



## Motif enrichment - MEME Suite SEA

upload a bed file to: https://meme-suite.org/meme/tools/sea with parameters checked!



## Filter peaks by a gene list

1. get FBgn number

```R
# get FBgn number
library(Seurat)
cds <- readRDS('~/yangfu/scRNAseq/Analysis/old/ee_seurat2_By_Yangfu/EEs-Seurat3.rds')
cds <- UpdateSeuratObject(cds)
DimPlot(cds)

nps_df <- read.csv('./peptides.csv',stringsAsFactors = FALSE, header = FALSE)
nps_df
table(nps_df$V2 %in% rownames(cds))

library(rtracklayer)
gene_df <- as.data.frame(import('~/reference/cellranger_reference/BDGP6/BDGP6.filtered.gtf'))
gene_df <- gene_df[!duplicated(gene_df$gene_id),]
table(nps_df$V1 %in% gene_df$gene_id)
gene_df <- gene_df[gene_df$gene_id %in% nps_df$V1,]
nps <- gene_df$gene_name
nps[!nps %in% rownames(cds)]
nps_kept <- gene_df[gene_df$gene_name %in% rownames(cds), c('gene_id', 'gene_name') ]
write.csv(nps_kept, file = 'NPs-kept.csv', row.names = FALSE, quote = FALSE)
```

2. subset genes from genes.bed file

```python
# subset-genes-bed.py
import pandas as pd

gene_df = pd.read_csv('NPs-kept.csv', header=None)
keep_genes = set(gene_df.iloc[:, 0].astype(str).str.strip('"\'; '))

bed = pd.read_csv('/home/xilab/reference/Genome/Drosophlia/Flybase/r6.56/genes.bed', sep='\t', header=None,
                  names=['chr','start','end','name','score','strand'])

bed['name'] = bed['name'].astype(str).str.strip('"\'; ')

filtered = bed[bed['name'].isin(keep_genes)]

filtered.to_csv('filtered_genes.bed', sep='\t', header=False, index=False)
```

3. extend genes

forward 40kb, backward 20 kb

```shell
# extend-gene-bed.sh
awk -v OFS='\t' '
    NR==FNR {
        chr_len[$1] = $2;
        next;
    }
    {
        chr = $1;
        start = $2;
        end = $3;
        strand = $6;
        
        len = chr_len[chr];
        if (len == "") {
            print "Warning: chromosome " chr " not found in chrom.sizes, skipping" > "/dev/stderr";
            next;
        }

        if (strand == "+") {
            new_start = start - 40000;
            new_end   = end + 20000;
        } else if (strand == "-") {

            new_start = start - 20000;
            new_end   = end + 40000;
        } else {
            new_start = start - 40000;
            new_end   = end + 20000;
        }
        
        if (new_start < 0) new_start = 0;
        if (new_end > len) new_end = len;
        
        if (new_start < new_end) {
            print chr, new_start, new_end, $4, $5, $6;
        } else {
            print "Warning: invalid region after extension for " $4 > "/dev/stderr";
        }
    }
' /home/xilab/reference/Genome/Drosophlia/Flybase/r6.56/chrom.sizes filtered_genes.bed > extended_filtered_genes.bed

```

4. change chrosome name (optional)

```shell
# change-chr-name.sh
awk -v OFS='\t' '{print "chr"$0}' extended_filtered_genes.bed > genes_with_chr.bed
```

5.  keep peaks nearby genes

```shell
# without mapped genes
bedtools intersect -a filtered.narrowPeak -b genes_with_chr.bed -u > filtered_peaks.bed

# keep mapped gene
bedtools intersect -a filtered.narrowPeak -b genes_with_chr.bed -wo > filtered_peaks_with_genename.bed
```

Then run homer or Meme Suite SEA

## Find motifs on peaks

1. get fasta file from bed files

```shell
bedtools getfasta -fi /home/xilab/reference/Genome/Drosophlia/UCSC/dm6/dm6.fa -bed filtered_peaks.bed -fo EE_specific_peaks.fa
```

2. fimo search

合并多个meme数据库：

```
meme2meme OnTheFly_2014_Drosophila.meme dmmpmm2009.meme fly_factor_survey.meme flyreg.v2.meme idmmpmm2009.meme > drosophila_all_merged.meme
```

run fimo:

```shell
fimo --oc ./fimo_all_merged_results \
--thresh 1e-5 \
./Fly/drosophila_all_merged.meme \
EE_specific_peaks.fa
```

注意果蝇的meme数据库，参考[fentouxungui/Consistent-annotation-for-all-fly-motif-db](https://github.com/fentouxungui/Consistent-annotation-for-all-fly-motif-db)。



3. 注释结果并去重

因为同一数据库或不同数据库存在同一TF的重复motif，有的是因为用不同方法得到的。

```R
# annotate-motif.R
ref <- read.delim('../5_keep-peaks-nearby-NPs/filtered_peaks_with_genename.bed',stringsAsFactors = FALSE, header = FALSE)
ref$sequence.name <- paste0(ref$V1,":",ref$V2,'-',ref$V3)
ref <- ref[,c('sequence.name', 'V4', 'V14')]
colnames(ref) <- c('sequence.name', 'peak_name', 'gene_id')
head(ref)

db <- read.csv('../3_filter-NPs-at-scRNAseq-level/NPs-kept.csv',stringsAsFactors = FALSE)
ref$gene_name <- db$gene_name[match(ref$gene_id, db$gene_id)]
head(ref)

library(stringr)
motif <- read.delim('./fimo_all_merged_results/fimo.txt', stringsAsFactors = FALSE)
motif$TF_source <- gsub('_FBgn.*$', '', motif$X.pattern.name)
motif$TF_FBgn <- str_extract(motif$X.pattern.name, "FBgn[0-9]+")
motif$TF_Symbol <- str_extract(motif$X.pattern.name, "(?<=FBgn[0-9]{7}_).*?(?=_[0-9]+)")
motif$Target_FBgn <- ref$gene_id[match(motif$sequence.name, ref$sequence.name)]
motif$Target_Symbol <- ref$gene_name[match(motif$sequence.name, ref$sequence.name)]

motif_dedup <- motif[!duplicated(motif[,c('sequence.name', 'start', 'stop', 'strand', 'TF_FBgn', 'Target_FBgn')]),]
res <- as.data.frame.matrix(table(motif_dedup$TF_Symbol, motif_dedup$Target_Symbol))
sort(apply(res, 1, sum),decreasing = TRUE)
sort(apply(res, 2, sum),decreasing = TRUE)
write.csv(motif_dedup,file = 'deduplicated-motif-bingdings.csv')
```

4. 加上来自单细胞测序的表达值水平

```R
# add-expression-level-from-scRNAseq.R
library(Seurat)
cds <- readRDS('~/yangfu/scRNAseq/Analysis/old/ee_seurat2_By_Yangfu/EEs-Seurat3.rds')
cds

df <- read.csv('./deduplicated-motif-bingdings.csv',stringsAsFactors = FALSE)
head(df)

table(df$TF_Symbol %in% rownames(cds))

library(rtracklayer)
gtf_df <- as.data.frame(import('~/reference/cellranger_reference/BDGP6/BDGP6/genes/genes.gtf'))
gtf_df <- gtf_df[,c('gene_id', 'gene_name')]
gtf_df <- gtf_df[!duplicated(gtf_df),]
dim(gtf_df)
gene_names <- data.frame(gene_id = gtf_df$gene_id[match(rownames(cds), gtf_df$gene_name)],
                         gene_name = rownames(cds))

head(gene_names)
table(df$TF_FBgn %in% gene_names$gene_id)
gene_names <- gene_names[gene_names$gene_id %in% df$TF_FBgn,]
genes <- unique(gene_names$gene_name)
library(SeuratExplorer)
expr_df <- SeuratExplorer:::summary_features(cds, features = genes, group.by = 'orig.ident', assay = 'RNA')
colnames(expr_df)[4:6] <- paste0('scRNAseq_', colnames(expr_df)[4:6])
expr_df$gene_id <- gene_names$gene_id[match(expr_df$Gene, gene_names$gene_name)]
df_anno <- merge(df, expr_df[,3:7], by.x = 'TF_FBgn', by.y = 'gene_id', all.x = TRUE)
df_anno <- df_anno[,c('sequence.name', 'start', 'stop', 'strand',   'score',  'p.value', 'q.value', 'matched.sequence', 'TF_FBgn', 'TF_Symbol', 'TF_source', 'Gene',
                      'scRNAseq_PCT', 'scRNAseq_Expr.mean', 'scRNAseq_Expr.median', 'Target_FBgn', 'Target_Symbol')]
colnames(df_anno)[12] <- 'scRNAseq_Gene'
head(df_anno)
write.csv(df_anno, file = 'TF-motif-mapping-results.csv')
```



