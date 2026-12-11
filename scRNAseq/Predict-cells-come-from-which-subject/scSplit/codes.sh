# /home/xilab/software/miniconda-envs/bioinfo
samtools view -b -S -q 10 -F 3844 -@ 12 /home/xilab/yanxinxin/scRNAseq/2026.03.17_scRNAseq_PE_Mouse-pdgfra-EGFP-abdominal-tumor-normal-colon-tumor/CellRanger/colon-control/outs/possorted_genome_bam.bam > filtered.bam

samtools index filtered.bam

# too slow, about 5 hours for 25GB data
umi_tools dedup \
  -I filtered.bam \
  -S filtered_dedup.bam \
  --method unique \
  --per-cell \
  --cell-tag=CB \
  --umi-tag=CR \
  --extract-umi-method=tag \
  --unmapped-reads=discard

# # or

# umicollapse bam -i filtered.bam -o filtered_dedup.bam # failed

# # or 
# ## succeed
# umi-tools-rs dedup \
#   -I filtered.bam \
#   -S filtered_dedup.bam \
#   --method unique \
#   --per-cell \
#   --cell-tag=CB \
#   --umi-tag=CR \
#   --extract-umi-method=tag \
#   --unmapped-reads=discard



# sudo curl -fsSL https://github.com/vertti/umi-tools-rs/releases/latest/download/umi-tools-rs-x86_64-unknown-linux-gnu.tar.gz | sudo tar xz -C /usr/local/bin
# sudo tar xz -C umi-tools-rs-x86_64-unknown-linux-gnu.tar.gz /usr/local/bin
# sudo chmod +x /usr/local/bin/umi-tools-rs


samtools sort -@ 12 -o filtered_dedup_sorted.bam filtered_dedup.bam
samtools index filtered_dedup_sorted.bam

# https://github.com/freebayes/freebayes/blob/master/scripts
fasta_generate_regions.py /home/xilab/reference/cellranger9_reference/customref-gex-mm10-2024-A/customref-gex-mm10-2024-A/fasta/genome.fa 100000 > regions.txt

freebayes-parallel regions.txt 32 \
  -f /home/xilab/reference/cellranger9_reference/customref-gex-mm10-2024-A/customref-gex-mm10-2024-A/fasta/genome.fa \
  -iXu -C 2 -q 1 \
  filtered_dedup_sorted.bam > snv.vcf

# freebayes -f /home/xilab/reference/cellranger9_reference/customref-gex-mm10-2024-A/customref-gex-mm10-2024-A/fasta/genome.fa -iXu -C 2 -q 1 filtered_dedup_sorted.bam > snv.vcf


grep '^#' snv.vcf | grep -v '^##contig' > header.txt
grep -v '^#' snv.vcf | awk '$6 > 30' > records.txt
cat header.txt records.txt > filtered.vcf
# /home/xilab/software/miniconda-envs/bioinfo2
python scSplit count -v ../filtered.vcf -i ../filtered_dedup_sorted.bam -b ../barcodes.txt -t CB -r ref_counts.csv -a alt_counts.csv


python scSplit count \
  -v ../filtered.vcf \
  -i ../filtered_dedup_sorted.bam \
  -b ../barcodes.txt \
  -t CB \
  -o ./ \
  -r ref_counts.csv \
  -a alt_counts.csv

python scSplit run -r ref_counts.csv -a alt_counts.csv -n 3 -o ./scSplit-run