
export ALEVIN_FRY_HOME="/home/xilab/software/.alevin_fry"
simpleaf set-paths



REF_DIR="/home/xilab/reference/cellranger9_reference/refdata-gex-GRCm39-2024-A"
INDEX_OUT="./GRCm39_simpleaf_index"

simpleaf index \
  --output "${INDEX_OUT}" \
  --fasta "${REF_DIR}/fasta/genome.fa" \
  --gtf "${REF_DIR}/genes/genes.gtf" \
  --rlen 151 \
  --threads 16


simpleaf chemistry lookup --name '.*'
simpleaf chemistry fetch --name '.*10xv4.*'


FASTQ_DIR="/home/xilab/Data_Backup/YangDiyi/scRNAseq/2026.11.03_scRNAseq_PE_Mouse-Colon-duodenum-jujenum-ileum-Peg3-KO-Het/Ileum-Peg3-Het"

R1_FILES=$(ls ${FASTQ_DIR}/*_R1_*.fastq.gz | tr '\n' ',' | sed 's/,$//')
R2_FILES=$(ls ${FASTQ_DIR}/*_R2_*.fastq.gz | tr '\n' ',' | sed 's/,$//')

simpleaf quant \
  --reads1 "${R1_FILES}" \
  --reads2 "${R2_FILES}" \
  --index "${INDEX_OUT}/index" \
  --t2g-map "${INDEX_OUT}/index/t2g_3col.tsv" \
  --chemistry 10xv4-3p \
  --resolution cr-like \
  --expected-ori fw \
  --unfiltered-pl \
  --threads 24 \
  --output ./Ileum-Peg3-Het




