#!/usr/bin/env python
# coding: utf-8

import anndata as ad
import scanpy as sc
import pandas as pd
import numpy as np
import os
import scipy as sci

def starsolo_velocity_anndata(input_dir):
    # Load Genes and Cells identifiers
    """
    input directory should contain barcodes.tsv, features.tsv with 3 mtx from spliced, ambigious, unspliced
    """
    # 强制把细胞 Barcode 读取为字符串
    obs = pd.read_csv(os.path.join(input_dir,'barcodes.tsv'), header = None, index_col = 0, dtype=str)
    obs.index.name = None

    # 1. 核心修复：先不设 index_col，全部作为普通列以字符串(str)格式读入，防止数字基因被误认成整型
    var = pd.read_csv(os.path.join(input_dir,"features.tsv"), sep='\t', header = None, dtype=str)
    
    # 2. 填充空值：如果有些行为空，用"Unknown"填充，防止变成 float 型的 NaN
    var.fillna("Unknown", inplace=True)
    
    # 3. 规范化列名和索引（将第二列作为基因名索引）
    if var.shape[1] >= 2:
        # 将第二列(第1索引列)设为 index，第一列(第0索引列)设为 gene_ids
        var.columns = ['gene_ids', 'feature_types'] + [f'col_{i}' for i in range(2, var.shape[1])]
        var.index = var['feature_types']
        # 确保 index 本身是纯字符串类型
        var.index = var.index.astype(str)
    else:
        # 兜底方案：如果只有一列
        var.columns = ['gene_ids']
        var.index = var['gene_ids'].astype(str)
        
    var.index.name = None

    spliced = sci.sparse.csr_matrix(sci.io.mmread(os.path.join(input_dir,"spliced.mtx")).T)
    ambiguous = sci.sparse.csr_matrix(sci.io.mmread(os.path.join(input_dir,"ambiguous.mtx")).T)
    unspliced = sci.sparse.csr_matrix(sci.io.mmread(os.path.join(input_dir,"unspliced.mtx")).T)
    
    adata = ad.AnnData(X=spliced, obs=obs, var=var, layers={'spliced':spliced, "ambiguous":ambiguous, "unspliced":unspliced})
    
    # 此时 var_names 已经是纯 string 数组，去重绝对不会报错
    adata.var_names_make_unique()
    return adata

# ==============================================================================
# 自动化遍历主目录
# ==============================================================================
base_dir = '/home/xilab/paper-data-analysis/2026.05.20_TheEMBOJournal_PMID42162240_Autoinhibitory-feedback-preserves-intestinal-stem-cell-maintenance-and-fate-commitment/ReAnalysis/STARSolo'

print(">>>>>>>>>>> 开始自动化批量构建 RNA Velocity AnnData 对象 <<<<<<<<<<<")

for sub_dir in os.listdir(base_dir):
    sub_dir_path = os.path.join(base_dir, sub_dir)
    
    if os.path.isdir(sub_dir_path):
        input_path = os.path.join(sub_dir_path, 'Solo.out/Velocyto/filtered')
        output_h5ad = os.path.join(sub_dir_path, 'Solo.out/Velocyto/Velocyto.h5ad')
        
        if os.path.exists(input_path) and os.path.exists(os.path.join(input_path, 'barcodes.tsv')):
            print(f"正在处理子目录: {sub_dir} ...")
            try:
                adata = starsolo_velocity_anndata(input_path)
                adata.write_h5ad(output_h5ad)
                print(f"  成功生成: {output_h5ad}")
                
            except Exception as e:
                print(f"❌ 警告: 样本 {sub_dir} 在转换时发生错误: {e}")
        else:
            print(f"跳过子目录: {sub_dir} (未找到有效的 STARSolo Velocyto 过滤结果)")

print(">>>>>>>>>>> 批量处理全部完成！ <<<<<<<<<<<")
