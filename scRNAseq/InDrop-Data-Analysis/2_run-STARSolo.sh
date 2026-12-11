STAR --runThreadN 12 \
     --genomeDir ./human_index \
     --readFilesIn pseudo_R2.fastq pseudo_R1.fastq \
     --soloType CB_UMI_Simple \
     --soloCBstart 1 \
     --soloCBlen 16 \
     --soloUMIstart 17 \
     --soloUMIlen 6 \
     --soloBarcodeReadLength 0 \
     --soloCBwhitelist None \
     --soloFeatures Gene Velocyto \
     --soloStrand Forward \
     --outFileNamePrefix ./output/ \
     --outSAMtype BAM SortedByCoordinate

# demo case
fastq_dir=/home/xilab/Data_Backup/Data_From_Paper/2019.12.02_PNAS_PMID31915294_A-cell-atlas-of-the-adult-Drosophila-midgut-scRNAseq/InDrop/InDrop-Data1/pseudo-paired
genome_dir=/home/xilab/reference/cellranger_reference/BDGP6/BDGP6-STARversion2.7.11
STAR --runThreadN 12 \
     --genomeDir $genome_dir \
     --readFilesIn ${fastq_dir}/hbc02022-ATAGAGAG_R2.fastq.gz,${fastq_dir}/hbc02123-CTCCTTAC_R2.fastq.gz ${fastq_dir}/hbc02022-ATAGAGAG_R1.fastq.gz,${fastq_dir}/hbc02123-CTCCTTAC_R1.fastq.gz \
     --soloType CB_UMI_Simple \
     --soloCBstart 1 \
     --soloCBlen 16 \
     --soloUMIstart 17 \
     --soloUMIlen 6 \
     --soloBarcodeReadLength 0 \
     --soloCBwhitelist None \
     --soloFeatures Gene Velocyto \
     --soloStrand Forward \
     --outFileNamePrefix ./output/ \
     --outSAMtype BAM SortedByCoordinate \
     --readFilesCommand zcat \
     --limitBAMsortRAM 40000000000