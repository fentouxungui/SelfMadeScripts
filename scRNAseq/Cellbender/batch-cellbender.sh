#! /bin/bash
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate /home/xilab/software/miniconda-envs/cellbender

# DATA_ROOT is the main directroy for all cellranger outputs
DATA_ROOT="/home/xilab/paper-data-analysis/2026.05.20_TheEMBOJournal_PMID42162240_Autoinhibitory-feedback-preserves-intestinal-stem-cell-maintenance-and-fate-commitment/ReAnalysis/CellRanger"
START_DIR=$(pwd)

for sample_dir in "$DATA_ROOT"/*/; do
	echo "Processing: $sample_dir"
	
	[ -d "$sample_dir" ] || continue
    sample_dir="${sample_dir%/}"
	sample_name=$(basename "$sample_dir")

    if [ -d "$sample_name" ]; then
        echo "Message: $sample_name already existed, escaped."
        continue
    fi

    raw_mat_file="${sample_dir}/outs/raw_feature_bc_matrix.h5"

    if [ -z "$raw_mat_file" ]; then
        echo "Warning: $sample_name can not found related matrix file, escaped..."
        continue
    fi

	mkdir -p $sample_name
	(
		cd $sample_name  || exit 1

		cellbender remove-background \
		                 --cuda \
		                 --input "${raw_mat_file}" \
		                 --output cellbender_output.h5

		ptrepack --complevel 5 cellbender_output.h5:/matrix cellbender_seurat.h5:/matrix
	)
	cd $START_DIR
	echo "[OK] $sample_name Done"
done

