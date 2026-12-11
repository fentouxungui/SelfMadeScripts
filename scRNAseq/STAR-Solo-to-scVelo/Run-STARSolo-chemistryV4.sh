#! /bin/bash
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate /home/xilab/software/miniconda-envs/bioinfo
sleep 2h

mkdir -p abdominal
cd abdominal

genome_dir='/home/xilab/reference/cellranger9_reference/customref-gex-mm10-2024-A/customref-gex-mm10-2024-A-STAR2_7_11'
fastq_dir='/home/xilab/Data_Backup/YanXinxin/scRNAseq/2026.03.17_scRNAseq_PE_Mouse-pdgfra-EGFP-abdominal-tumor-normal-colon-tumor/abdominal'
R2_files=$(ls $fastq_dir/*_R2_001.fastq.gz | paste -sd, -)
R1_files=$(ls $fastq_dir/*_R1_001.fastq.gz | paste -sd, -)

STAR \
--genomeDir $genome_dir \
--readFilesIn $R2_files $R1_files \
--soloCBwhitelist ../3M-3pgex-may-2023_TRU.txt \
--soloType CB_UMI_Simple \
--soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 --soloBarcodeReadLength 0 \
--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
--clipAdapterType CellRanger4 --outFilterScoreMin 30 --outSAMtype BAM SortedByCoordinate \
--outSAMattributes CR UR CY UY CB UB \
--soloFeatures Gene Velocyto \
--readFilesCommand zcat \
--runThreadN 12

