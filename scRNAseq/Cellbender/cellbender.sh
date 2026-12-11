# conda activate /home/xilab/software/miniconda-envs/bioinfo

cellbender remove-background \
                 --cuda \
                 --input /home/xilab/yangdiyi/scRNAseq/mouse-small-intestine-EEC-p125/CellRanger/EEC_P125/outs/raw_feature_bc_matrix.h5 \
                 --output cellbender_output.h5

ptrepack --complevel 5 cellbender_output.h5:/matrix cellbender_seurat.h5:/matrix



cellbender remove-background \
                 --cuda \
                 --input /home/xilab/yangdiyi/scRNAseq/mouse-small-intestine-EEC-p125/CellRanger/EEC_Control/outs/raw_feature_bc_matrix.h5 \
                 --output cellbender_output.h5

ptrepack --complevel 5 cellbender_output.h5:/matrix cellbender_seurat.h5:/matrix