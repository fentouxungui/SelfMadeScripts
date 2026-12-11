# Peg deletion
## cell type level
python perturb_celltype_gene_mode.py --cell-type-key 'celltype' --celltypes all --output-dir ./Peg3_deletion_by_celltype
## all cells
python gene_perturbation.py -g Peg3 --type delete
python filter_affected_genes.py -i Peg3_deletion/Peg3_delete_results/Peg3_gene_embeddings.csv -o Peg3_deletion/filtered_strict.csv --n-det 50 --cosine 0.995


# overexpress
## cell type level
python perturb_celltype_gene_mode.py --cell-type-key 'celltype' --celltypes all --output-dir ./Peg3_overexpress_by_celltype --perturb-type overexpress --batch-size 1 
## --batch-size 1 : in case of error:  RuntimeError: The size of tensor a (2047) must match the size of tensor b (2048)
## all cells
python gene_perturbation.py -g Peg3 --type overexpress --output Peg3_overexpress --batch-size 1
python filter_affected_genes.py -i Peg3_overexpress/Peg3_overexpress_results/Peg3_gene_embeddings.csv -o Peg3_overexpress/filtered_strict.csv --n-det 50 --cosine 0.995