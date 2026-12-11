greenlist_bed="./hglft_genome_mm10_CUTnRUN_greenlist.v1.bed"


multiBamSummary BED-file \
    --BED $greenlist_bed \
    --bamfiles ../3_aligned_Bowtie2/*.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam \
    --labels $(ls ../3_aligned_Bowtie2/*.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam | sed 's|../3_aligned_Bowtie2/||g; s|.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam||g') \
    -p 24 \
    --outFileName greenlist_counts.npz \
    --outRawCounts greenlist_counts.tab
