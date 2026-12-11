# regenerate-raw-h5-file.py

重新生成 CellRanger raw H5 文件的工具。

## 功能说明

当您只有 CellRanger 输出的 `raw_feature_bc_matrix` 目录（包含 MTX 格式文件），而缺少原始的 `raw_feature_bc_matrix.h5` 文件时，此脚本可以帮您从 MTX 文件重新生成 H5 格式文件。

H5 格式文件通常用于 **Cellbender** 等工具的输入，用于去除背景噪音和空液滴。

## 特性

- 自动检测并处理压缩（`.gz`）和未压缩文件
- 支持 CellRanger V3 输出格式
- 灵活的命令行参数

## 输入目录结构

`raw_feature_bc_matrix` 目录应包含以下文件：

```
raw_feature_bc_matrix/
├── barcodes.tsv    (或 barcodes.tsv.gz)
├── features.tsv    (或 features.tsv.gz)
└── matrix.mtx      (或 matrix.mtx.gz)
```

## 系统要求

```bash
pip install scanpy h5py numpy scipy pandas
```

## 使用方法

### 查看帮助

```bash
python regenerate-raw-h5-file.py -h
# 或
python regenerate-raw-h5-file.py --help
```

### 基本用法

```bash
python regenerate-raw-h5-file.py -i ./raw_feature_bc_matrix
```

### 自定义输出文件名

```bash
python regenerate-raw-h5-file.py -i ./raw_feature_bc_matrix -o my_output.h5
```

### 参数说明

| 参数 | 简写 | 说明 | 默认值 |
|------|------|------|--------|
| `--input` | `-i` | CellRanger 输出目录路径 | - (必填) |
| `--output` | `-o` | 输出的 H5 文件名 | `raw_feature_bc_matrix_reconstructed.h5` |

## 输出说明

脚本会生成一个符合 CellRanger V3 格式的 H5 文件，包含：

- CSC 格式的稀疏矩阵 (genes × cells)
- Barcodes (细胞条形码)
- Features (基因信息：id, name, feature_type)

## 测试环境

已在 CellRanger V3 输出数据上测试成功（包括 STAR-Solo 输出）。
