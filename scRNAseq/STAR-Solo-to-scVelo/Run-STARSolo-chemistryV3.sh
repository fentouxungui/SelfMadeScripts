#! /bin/bash
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate /home/xilab/software/miniconda-envs/bioinfo

mkdir -p ec_gxt
cd ec_gxt

genome_dir='/home/xilab/reference/STAR_index/Drosophlia/BDGP6_ensembl_old/STARindex_ReadsLengthDefault'
fastq_dir='/home/xilab/Data_Backup/GuoXingTing/scRNAseq/2018.07.24_scRNAseq_PE_Fly-Gut-EC/EC'
whitelist='/home/xilab/software/cellranger9/cellranger-9.0.1/lib/python/cellranger/barcodes/737K-august-2016.txt'
R2_files=$(ls $fastq_dir/*_R2_001.fastq.gz | paste -sd, -)
R1_files=$(ls $fastq_dir/*_R1_001.fastq.gz | paste -sd, -)


# chemistry v2
STAR \
--genomeDir $genome_dir \
--readFilesIn $R2_files $R1_files \
--soloCBwhitelist $whitelist \
--soloType CB_UMI_Simple \
--soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 --soloBarcodeReadLength 0 \
--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
--clipAdapterType CellRanger4 --outFilterScoreMin 30 --outSAMtype BAM SortedByCoordinate \
--outSAMattributes CR UR CY UY CB UB \
--soloFeatures Gene Velocyto \
--readFilesCommand zcat \
--runThreadN 12 \
--limitBAMsortRAM 30000000000


