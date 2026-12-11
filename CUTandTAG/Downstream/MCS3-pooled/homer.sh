findMotifsGenome.pl \
    "../../merged_peaks.narrowPeak" \
    mm10 \
    "./" \
    -size given \
    -mask \
    -p 24 \
    -S 10 \
    -len 8,10,12
