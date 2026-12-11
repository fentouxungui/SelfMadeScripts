samtools view -H /home/xilab/yanxinxin/scRNAseq/2026.03.17_scRNAseq_PE_Mouse-pdgfra-EGFP-abdominal-tumor-normal-colon-tumor/CellRanger/colon-control/outs/possorted_genome_bam.bam | grep "^@SQ" | head -10



gunzip -c /home/xilab/yanxinxin/scRNAseq/2026.03.17_scRNAseq_PE_Mouse-pdgfra-EGFP-abdominal-tumor-normal-colon-tumor/CellRanger/colon-control/outs/filtered_feature_bc_matrix/barcodes.tsv.gz > barcodes.txt

cellsnp-lite \
  -s possorted_genome_bam.bam \
  -O cellsnp_output \
  -b barcodes_filtered.txt \
  -p 48 \
  --chrom chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chrX,chrY \
  --gzip \
  --minMAF 0.05 \
 --minCOUNT 20


nohup cellsnp-lite \
  -s possorted_genome_bam.bam \
  -O cellsnp_output \
  -b barcodes_filtered.txt \
  -p 48 \
  --chrom chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chrX,chrY \
  --gzip \
  --minMAF 0.05 \
  --minCOUNT 20 \
  > cellsnp_lite.log 2>&1 &


  vireo \
  -c cellsnp_output \
  -N 3 \
  -o vireo_output \
  -p 48





