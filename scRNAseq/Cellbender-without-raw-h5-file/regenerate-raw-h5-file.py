import scanpy as sc
import h5py
import numpy as np
from scipy.sparse import csc_matrix, issparse
from scipy.io import mmread
import pandas as pd
import argparse
import os
import gzip
import shutil

parser = argparse.ArgumentParser(
    description="Regenerate raw H5 file from CellRanger output directory.",
    formatter_class=argparse.RawDescriptionHelpFormatter,
    epilog="""
Examples:
  python regenerate-raw-h5-file.py -i ./raw_feature_bc_matrix
  python regenerate-raw-h5-file.py -i ./raw_feature_bc_matrix -o my_output.h5

Input directory should contain:
  barcodes.tsv / barcodes.tsv.gz
  features.tsv / features.tsv.gz
  matrix.mtx   / matrix.mtx.gz
    """
)
parser.add_argument("-i", "--input", required=True, help="Path to the CellRanger output directory containing MTX files")
parser.add_argument("-o", "--output", default="raw_feature_bc_matrix_reconstructed.h5",
                    help="Output H5 file name (default: raw_feature_bc_matrix_reconstructed.h5)")
args = parser.parse_args()


def read_maybe_gz(filepath):
    """读取文件，自动处理 gzip 压缩"""
    if os.path.exists(filepath + ".gz"):
        with gzip.open(filepath + ".gz", "rt") as f:
            return f.read()
    elif os.path.exists(filepath):
        with open(filepath, "r") as f:
            return f.read()
    else:
        raise FileNotFoundError(f"Did not find file {filepath} or {filepath}.gz")


def read_barcodes(input_dir):
    """读取 barcodes 文件"""
    content = read_maybe_gz(os.path.join(input_dir, "barcodes.tsv"))
    return [line.strip() for line in content.split("\n") if line]


def read_features(input_dir):
    """读取 features 文件"""
    content = read_maybe_gz(os.path.join(input_dir, "features.tsv"))
    features = []
    for line in content.split("\n"):
        if line:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                features.append((parts[0], parts[1], parts[2]))
    return features


def read_matrix(input_dir):
    """读取 matrix.mtx 文件"""
    mtx_path = os.path.join(input_dir, "matrix.mtx")
    if os.path.exists(mtx_path + ".gz"):
        # 需要解压到临时文件
        temp_path = mtx_path + "_temp.mtx"
        with gzip.open(mtx_path + ".gz", "rb") as f_in:
            with open(temp_path, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
        matrix = mmread(temp_path).T.tocsr()  # 转置为 cells x genes
        os.remove(temp_path)
    elif os.path.exists(mtx_path):
        matrix = mmread(mtx_path).T.tocsr()  # 转置为 cells x genes
    else:
        raise FileNotFoundError(f"Did not find file {mtx_path} or {mtx_path}.gz")
    return matrix


# 1. 读取 MTX 文件
barcodes = read_barcodes(args.input)
features = read_features(args.input)
matrix = read_matrix(args.input)

# 构建 AnnData 对象
adata = sc.AnnData(X=matrix)
adata.obs_names = barcodes
adata.var_names = [f[1] for f in features]  # gene name
adata.var["gene_ids"] = [f[0] for f in features]  # gene id
adata.var["feature_types"] = [f[2] for f in features]  # feature type

# 2. 字符串处理
adata.obs_names = adata.obs_names.astype(str).fillna("")
adata.var_names = adata.var_names.astype(str).fillna("")
adata.var["gene_ids"] = adata.var["gene_ids"].astype(str)
adata.var["feature_types"] = adata.var["feature_types"].astype(str)

# 3. 转置为 genes × cells 并转为 CSC 格式（列压缩）
X = adata.X.T
if not isinstance(X, csc_matrix):
    X = csc_matrix(X)  # 确保 CSC 格式

# 此时 X.shape = (n_genes, n_cells)
# X.indptr 长度 = n_cells + 1

# 5. 固定长度字节串编码
def encode_fixed_length(series, encoding='utf-8'):
    strings = series.tolist()
    byte_lengths = [len(s.encode(encoding)) for s in strings]
    max_len = max(byte_lengths) + 1
    return np.array([s.encode(encoding) for s in strings], dtype=f'S{max_len}')

# 6. 写入 H5 文件
with h5py.File(args.output, "w") as f:
    grp = f.create_group("matrix")
    grp.create_dataset("data", data=X.data.astype(np.int32))
    grp.create_dataset("indices", data=X.indices.astype(np.int32))
    grp.create_dataset("indptr", data=X.indptr.astype(np.int32))
    grp.create_dataset("shape", data=X.shape, dtype=np.int32)  # (genes, cells)

    grp.create_dataset("barcodes", data=encode_fixed_length(adata.obs_names))
    grp.create_dataset("features/id", data=encode_fixed_length(adata.var["gene_ids"]))
    grp.create_dataset("features/name", data=encode_fixed_length(adata.var_names))
    grp.create_dataset("features/feature_type", data=encode_fixed_length(adata.var["feature_types"]))
    grp.create_dataset("features/_all_tag_keys", data=np.array([b"id", b"name", b"feature_type"]))

print(f"✅ 生成完成：{args.output} (CSC 格式)")