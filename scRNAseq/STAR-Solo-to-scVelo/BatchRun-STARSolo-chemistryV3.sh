#! /bin/bash
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate /home/xilab/software/miniconda-envs/bioinfo


# for 10x 3' v3
# cp /path/to/cellranger-9.0.1/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz 3M-february-2018_TRU.txt.gz
# gunzip 3M-february-2018_TRU.txt.gz


# STAR --runMode genomeGenerate \
#      --genomeDir /data0/reference/star_index_v2.7.11b_GRCh38 \
#      --genomeFastaFiles /data0/reference/refdata-gex-GRCh38-2024-A/fasta/genome.fa \
#      --sjdbGTFfile /data0/reference/refdata-gex-GRCh38-2024-A/genes/genes.gtf \
#      --runThreadN 12 \
#      --sjdbOverhang 100

genome_dir='/home/xilab/reference/STAR_index/Drosophlia/dm6-UCSC/STARindex_100bp'
whitelist_path="/home/xilab/paper-data-analysis/2026.05.20_TheEMBOJournal_PMID42162240_Autoinhibitory-feedback-preserves-intestinal-stem-cell-maintenance-and-fate-commitment/ReAnalysis/STARSolo/3M-february-2018_TRU.txt"
DATA_ROOT="/home/xilab/Data_Backup/Data_From_Paper/2026.05.20_TheEMBOJournal_PMID42162240_Autoinhibitory-feedback-preserves-intestinal-stem-cell-maintenance-and-fate-commitment"
START_DIR=$(pwd)

for fastq_dir in "$DATA_ROOT"/*/; do
	echo "Processing: $fastq_dir"
	
	[ -d "$fastq_dir" ] || continue
    fastq_dir="${fastq_dir%/}"
	sample_name=$(basename "$fastq_dir")

    if [ -d "$sample_name" ]; then
        echo "Message: $sample_name already existed, escaped."
        continue
    fi

    R2_files=$(ls "$fastq_dir"/*_R2_001.fastq.gz 2>/dev/null | paste -sd, -)
    R1_files=$(ls "$fastq_dir"/*_R1_001.fastq.gz 2>/dev/null | paste -sd, -)

    if [ -z "$R1_files" ] || [ -z "$R2_files" ]; then
        echo "Warning: $sample_name can not found related R1/R2 fastq files, escaped..."
        continue
    fi

	mkdir -p $sample_name
	(
		cd $sample_name  || exit 1

		STAR \
		--genomeDir $genome_dir \
		--readFilesIn $R2_files $R1_files \
		--soloCBwhitelist $whitelist_path \
		--soloType CB_UMI_Simple \
		--soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 --soloBarcodeReadLength 0 \
		--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
		--clipAdapterType CellRanger4 --outFilterScoreMin 30 --outSAMtype BAM SortedByCoordinate \
		--outSAMattributes CR UR CY UY CB UB \
		--soloFeatures Gene Velocyto \
		--readFilesCommand zcat \
		--runThreadN 12
	)
	cd $START_DIR
	echo "[OK] $sample_name Done"
done

