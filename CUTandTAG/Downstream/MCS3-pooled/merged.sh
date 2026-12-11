macs3 callpeak \
    -t ../3_aligned_Bowtie2/Apcmin-DSS-LI-Tu-Epi-Runx1-antibody-rep2.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.Sorted.bam ../3_aligned_Bowtie2/Apcmin-DSS-LI-Tu-Epi-Runx1-rep3.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.Sorted.bam \
    -c ../3_aligned_Bowtie2/Apcmin-DSS-LI-Tu-Epi-IgG-rep2.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.Sorted.bam ../3_aligned_Bowtie2/Apcmin-DSS-LI-Tu-Epi-IgG-rep3.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.Sorted.bam \
    -f BAMPE \
    -g mm \
    -n "merged" \
    --outdir ./ \
    -q 0.05 \
    --keep-dup all