import os
import glob
import pandas as pd
import pyroe

quant_dirs = sorted(glob.glob("./*/af_quant"))

for q_dir in quant_dirs:
    sample_dir = os.path.dirname(q_dir)
    sample_name = os.path.basename(sample_dir)
    out_h5ad = os.path.join(sample_dir, f"{sample_name}_velocity.h5ad")

    if not os.path.exists(os.path.join(q_dir, "alevin", "quants_mat.mtx")):
        continue
    if os.path.exists(out_h5ad):
        print(f"[SKIP] {out_h5ad} 已存在，跳过。")
        continue

    print(f"[CONVERT] 正在转换样本: {sample_name} ...")
    adata = pyroe.load_fry(q_dir, output_format="velocity")

    # 1. 映射 Ensembl ID -> Gene Symbol，并清除 var 索引名避免同类冲突
    t2g_file = os.path.join(q_dir, "gene_id_to_name.tsv")
    t2g = pd.read_csv(t2g_file, sep="\t", header=None, names=["ensembl_id", "gene_name"])
    id2name = dict(zip(t2g["ensembl_id"], t2g["gene_name"]))

    adata.var["ensembl_id"] = adata.var_names
    adata.var_names = [str(id2name.get(gid, gid)) for gid in adata.var_names]
    adata.var.index.name = None
    adata.var_names_make_unique()

    # 2. 补全 "-1" 后缀，清除 obs.index.name 解决同名冲突
    adata.obs_names = adata.obs_names + "-1"
    adata.obs.index.name = None
    adata.obs["sample"] = sample_name

    adata.write_h5ad(out_h5ad, compression="gzip")
    print(f"[DONE] 已保存至: {out_h5ad}")
