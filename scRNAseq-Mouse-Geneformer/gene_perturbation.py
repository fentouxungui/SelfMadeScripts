#!/usr/bin/env python3
"""
通用基因虚拟扰动分析脚本 (Generic Gene In Silico Perturbation Analysis)

使用 Mouse-Geneformer 对任意指定基因进行虚拟敲除/过表达分析

功能:
1. 加载 tokenized 单细胞数据集
2. 对指定基因进行虚拟扰动 (删除/过表达/抑制/激活)
3. 生成扰动结果和统计分析
4. 输出细胞级别和基因级别的嵌入变化

特点:
- 使用 emb_mode="cell_and_gene" 同时获取细胞和基因嵌入
- 识别受影响最大的下游基因
- 支持单基因或多基因扰动分析

作者: Claude Code
版本: 2.0
日期: 2026-03-06
更新: 修改为使用 cell_and_gene 模式以获取基因级别的扰动效果
"""

import torch
from geneformer import InSilicoPerturber
from geneformer import InSilicoPerturberStats
from datasets import load_from_disk
import pickle
import os
import sys
import argparse
from pathlib import Path


# =============================================================================
# 默认配置 (可根据需要修改)
# =============================================================================

# Mouse-Geneformer 模型和字典路径
DEFAULT_MODEL_PATH = '/home/xilab/zhangyc/softwares-tutorials/Python-Package-MouseGeneformer/models/mouse-Geneformer-L12-E20/mouse-Geneformer-L12-E20'
DEFAULT_TOKEN_DICT = '/home/xilab/zhangyc/softwares-tutorials/Python-Package-MouseGeneformer/MLM-re_token_dictionary_v1.pkl'
DEFAULT_GENE_NAME_DICT = '/home/xilab/zhangyc/softwares-tutorials/Python-Package-MouseGeneformer/MLM-re_token_dictionary_v1_GeneSymbol_to_EnsemblID.pkl'

# 数据集和输出路径
DEFAULT_DATASET_PATH = './output_dataset/eec_for_geneformer.dataset/'
DEFAULT_OUTPUT_BASE = './Peg3_overexpress'

# 处理参数
DEFAULT_BATCH_SIZE = 8
DEFAULT_MAX_NCELLS = None
DEFAULT_NPROC = 1


def parse_arguments():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(
        description='使用 Mouse-Geneformer 进行基因虚拟扰动分析',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 分析 Peg3 基因的敲除效果
  python gene_perturbation.py -g Peg3

  # 分析多个基因
  python gene_perturbation.py -g Peg3 -g Neurod1

  # 过表达分析
  python gene_perturbation.py -g Peg3 -t overexpress

  # 指定自定义数据集和输出目录
  python gene_perturbation.py -g Peg3 -i ./my_data.dataset/ -o ./my_results/

  # 限制处理的细胞数量
  python gene_perturbation.py -g Peg3 -n 100

扰动类型:
  delete      - 删除基因 (敲除)
  overexpress - 过表达基因
  inhibit     - 抑制基因
  activate    - 激活基因
        """
    )

    # 必需参数
    parser.add_argument(
        '-g', '--gene',
        dest='genes',
        action='append',
        required=True,
        help='要分析的基因名称 (可指定多个 -g 参数)'
    )

    # 可选参数
    parser.add_argument(
        '-t', '--type',
        dest='perturb_type',
        choices=['delete', 'overexpress', 'inhibit', 'activate'],
        default='delete',
        help='扰动类型 (默认: delete)'
    )

    parser.add_argument(
        '-i', '--input',
        dest='dataset_path',
        default=DEFAULT_DATASET_PATH,
        help=f'输入数据集路径 (默认: {DEFAULT_DATASET_PATH})'
    )

    parser.add_argument(
        '-o', '--output',
        dest='output_dir',
        default=DEFAULT_OUTPUT_BASE,
        help=f'输出基础目录 (默认: {DEFAULT_OUTPUT_BASE})'
    )

    parser.add_argument(
        '-m', '--model',
        dest='model_path',
        default=DEFAULT_MODEL_PATH,
        help=f'Mouse-Geneformer 模型路径 (默认: {DEFAULT_MODEL_PATH})'
    )

    parser.add_argument(
        '-n', '--max-cells',
        dest='max_ncells',
        type=int,
        default=DEFAULT_MAX_NCELLS,
        help='最大处理细胞数量 (默认: 全部)'
    )

    parser.add_argument(
        '-b', '--batch-size',
        dest='batch_size',
        type=int,
        default=DEFAULT_BATCH_SIZE,
        help=f'前向传播批次大小 (默认: {DEFAULT_BATCH_SIZE})'
    )

    parser.add_argument(
        '--no-stats',
        dest='generate_stats',
        action='store_false',
        help='跳过统计分析生成'
    )

    parser.add_argument(
        '--stats-mode',
        dest='stats_mode',
        choices=['aggregate_gene_shifts', 'aggregate_data', 'goal_state_shift', 'vs_null', 'mixture_model'],
        default='aggregate_gene_shifts',
        help='统计分析模式 (默认: aggregate_gene_shifts)'
    )

    return parser.parse_args()


def verify_gene_in_dict(gene_symbol, gene_to_ens, token_dict):
    """验证基因在字典中并返回 Ensembl ID"""
    ensembl_id = gene_to_ens.get(gene_symbol)

    if not ensembl_id:
        print(f"  ✗ ERROR: {gene_symbol} 未在基因名称字典中找到")
        return None

    if ensembl_id not in token_dict:
        print(f"  ✗ ERROR: {ensembl_id} 未在 token dictionary 中找到")
        return None

    token_id = token_dict[ensembl_id]
    print(f"  ✓ {gene_symbol} -> {ensembl_id} (token: {token_id})")

    return ensembl_id


def check_gene_expression(gene_symbol, gene_token, dataset, n_samples=100):
    """检查基因在数据集中的表达情况"""
    n_samples = min(n_samples, dataset.num_rows)
    cells_with_gene = 0

    for i in range(n_samples):
        cell = dataset[i]
        if gene_token in cell['input_ids']:
            cells_with_gene += 1

    return cells_with_gene, n_samples


def run_perturbation(args):
    """执行基因扰动分析"""

    # =============================================================================
    # 初始化
    # =============================================================================

    print("\n" + "="*80)
    print("GENE IN SILICO PERTURBATION ANALYSIS")
    print("="*80)

    # 设备配置
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"\nDevice: {device}")

    # 基因列表
    genes_to_analyze = args.genes
    perturb_type = args.perturb_type

    print(f"\nGenes to analyze ({len(genes_to_analyze)}): {', '.join(genes_to_analyze)}")
    print(f"Perturbation type: {perturb_type}")

    # =============================================================================
    # 加载字典
    # =============================================================================

    print(f"\n" + "-"*80)
    print("Loading dictionaries...")
    print("-"*80)

    # 加载 token dictionary
    print(f"Token dictionary: {args.model_path}")
    with open(DEFAULT_TOKEN_DICT, "rb") as f:
        token_dict = pickle.load(f)
    print(f"  ✓ Loaded {len(token_dict):,} tokens")

    # 加载 gene name dictionary
    print(f"Gene name dictionary: {DEFAULT_GENE_NAME_DICT}")
    with open(DEFAULT_GENE_NAME_DICT, "rb") as f:
        gene_to_ens = pickle.load(f)
    print(f"  ✓ Loaded {len(gene_to_ens):,} gene mappings")

    # =============================================================================
    # 验证基因并获取 Ensembl IDs
    # =============================================================================

    print(f"\n" + "-"*80)
    print("Verifying genes...")
    print("-"*80)

    gene_ensembl_ids = []
    for gene_symbol in genes_to_analyze:
        ensembl_id = verify_gene_in_dict(gene_symbol, gene_to_ens, token_dict)
        if ensembl_id:
            gene_ensembl_ids.append((gene_symbol, ensembl_id))
        else:
            print(f"\n  跳过 {gene_symbol}")
            print(f"  建议: 检查基因名称拼写或使用 Ensembl ID")
            continue

    if not gene_ensembl_ids:
        print("\n✗ ERROR: 没有有效的基因可以分析")
        sys.exit(1)

    # 使用第一个基因作为主分析基因
    primary_gene, primary_ensembl_id = gene_ensembl_ids[0]

    # =============================================================================
    # 加载和验证数据集
    # =============================================================================

    print(f"\n" + "-"*80)
    print("Loading dataset...")
    print("-"*80)

    print(f"Dataset: {args.dataset_path}")
    if not os.path.exists(args.dataset_path):
        print(f"✗ ERROR: 数据集路径不存在: {args.dataset_path}")
        sys.exit(1)

    dataset = load_from_disk(args.dataset_path)
    print(f"  ✓ Total cells: {dataset.num_rows:,}")
    print(f"  ✓ Columns: {', '.join(dataset.column_names)}")

    # 检查基因表达
    print(f"\nChecking gene expression (first {min(100, dataset.num_rows)} cells):")
    for gene_symbol, ensembl_id in gene_ensembl_ids:
        gene_token = token_dict[ensembl_id]
        n_detected, n_total = check_gene_expression(gene_symbol, gene_token, dataset)
        pct = 100.0 * n_detected / n_total
        print(f"  {gene_symbol}: {n_detected}/{n_total} cells ({pct:.1f}%)")

    # =============================================================================
    # 设置输出目录
    # =============================================================================

    output_dir = os.path.join(args.output_dir, f"{primary_gene}_{perturb_type}_results")
    stats_output_dir = os.path.join(args.output_dir, f"{primary_gene}_{perturb_type}_stats")

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(stats_output_dir, exist_ok=True)

    print(f"\n" + "-"*80)
    print("Output directories:")
    print("-"*80)
    print(f"  Perturbation results: {output_dir}")
    print(f"  Statistics: {stats_output_dir}")

    # =============================================================================
    # 初始化 InSilicoPerturber
    # =============================================================================

    print(f"\n" + "-"*80)
    print("Initializing InSilicoPerturber...")
    print("-"*80)

    print(f"  Perturbation type: {perturb_type}")
    print(f"  Gene(s): {', '.join([g for g, _ in gene_ensembl_ids])}")
    print(f"  Model type: Pretrained")
    print(f"  Embedding mode: cell_and_gene")
    print(f"  Batch size: {args.batch_size}")
    print(f"  Max cells: {args.max_ncells if args.max_ncells else 'All'}")

    ensembl_ids = [eid for _, eid in gene_ensembl_ids]

    isp = InSilicoPerturber(
        perturb_type=perturb_type,
        perturb_rank_shift=None,
        genes_to_perturb=ensembl_ids,
        combos=0,
        anchor_gene=None,
        model_type="Pretrained",
        token_dictionary_file=DEFAULT_TOKEN_DICT,
        emb_mode="cell_and_gene",
        cell_emb_style="mean_pool",
        filter_data=None,
        max_ncells=args.max_ncells,
        emb_layer=-1,
        forward_batch_size=args.batch_size,
        nproc=DEFAULT_NPROC
    )

    print("  ✓ InSilicoPerturber initialized")

    # =============================================================================
    # 运行扰动分析
    # =============================================================================

    print(f"\n" + "-"*80)
    print("Running in silico perturbation...")
    print("-"*80)
    print(f"  Model: {args.model_path}")
    print(f"  This may take a while...\n")

    try:
        isp.perturb_data(
            model_directory=args.model_path,
            input_data_file=args.dataset_path,
            output_directory=output_dir,
            output_prefix=f"{primary_gene}_{perturb_type}"
        )
        print(f"\n  ✓ Perturbation completed successfully!")
    except Exception as e:
        print(f"\n  ✗ ERROR during perturbation: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

    # =============================================================================
    # 生成统计分析 (可选)
    # =============================================================================

    if args.generate_stats:
        print(f"\n" + "-"*80)
        print("Generating statistics...")
        print("-"*80)
        print(f"  Mode: {args.stats_mode}")

        ispstats = InSilicoPerturberStats(
            mode=args.stats_mode,
            genes_perturbed=ensembl_ids,
            combos=0,
            anchor_gene=None,
            cell_states_to_model=None,
            token_dictionary_file=DEFAULT_TOKEN_DICT,
            gene_name_id_dictionary_file=DEFAULT_GENE_NAME_DICT
        )

        try:
            ispstats.get_stats(
                input_data_directory=output_dir,
                null_dist_data_directory=None,
                output_directory=stats_output_dir,
                output_prefix=f"{primary_gene}_stats"
            )
            print(f"  ✓ Statistics saved to: {stats_output_dir}")
        except Exception as e:
            print(f"  ⚠ WARNING: Could not generate statistics: {e}")
            import traceback
            traceback.print_exc()

    # =============================================================================
    # 生成结果摘要
    # =============================================================================

    print(f"\n" + "-"*80)
    print("Generating summary...")
    print("-"*80)

    # 保存嵌入值摘要
    import glob
    pickle_files = glob.glob(os.path.join(output_dir, "*.pickle"))

    if pickle_files:
        # 读取细胞嵌入和基因嵌入的单独文件
        cell_emb_file = None
        gene_emb_file = None

        for pf in pickle_files:
            if 'cell_embs' in pf:
                cell_emb_file = pf
            elif 'gene_embs' in pf:
                gene_emb_file = pf

        # 导出嵌入值
        import pandas as pd
        import numpy as np
        from collections import defaultdict

        print(f"\n  Processing embeddings...")

        # 处理细胞级别嵌入 (cell_emb)
        if cell_emb_file:
            with open(cell_emb_file, "rb") as f:
                cell_results = pickle.load(f)

            for gene_symbol, ensembl_id in gene_ensembl_ids:
                gene_token = token_dict[ensembl_id]
                cell_embs = cell_results.get((gene_token, 'cell_emb'))

                if cell_embs:
                    emb_array = np.array(cell_embs)
                    df = pd.DataFrame({
                        'cell_id': range(len(emb_array)),
                        'embedding_value': emb_array
                    })

                    embedding_csv = os.path.join(output_dir, f"{gene_symbol}_cell_embedding_values.csv")
                    df.to_csv(embedding_csv, index=False)
                    print(f"  ✓ Saved {gene_symbol} cell embeddings: {embedding_csv}")

                    print(f"\n  {gene_symbol} cell embedding statistics:")
                    print(f"    Mean:   {emb_array.mean():.6f}")
                    print(f"    Std:    {emb_array.std():.6f}")
                    print(f"    Min:    {emb_array.min():.6f}")
                    print(f"    Max:    {emb_array.max():.6f}")
                    print(f"    Median: {np.median(emb_array):.6f}")

        # 处理基因级别嵌入 (gene_embeddings)
        if gene_emb_file:
            with open(gene_emb_file, "rb") as f:
                gene_results = pickle.load(f)

            print(f"\n  Processing gene-level embeddings...")
            print(f"    Total genes in results: {len(gene_results)}")

            # 数据结构: (perturbed_gene_token, target_gene_token) -> list of embeddings
            gene_embedding_data = []

            for (perturbed_token, target_gene_token), emb_list in gene_results.items():
                # 跳过非整数token的条目
                if not isinstance(target_gene_token, int):
                    continue

                # 计算平均嵌入值
                if isinstance(emb_list, list) and len(emb_list) > 0:
                    mean_emb = np.mean(emb_list)

                    # 查找基因名称
                    gene_name = str(target_gene_token)  # 默认使用 token ID

                    # 尝试从 token_dict 反向查找 Ensembl ID，然后查找基因符号
                    for ensembl_id, token_id in token_dict.items():
                        if token_id == target_gene_token:
                            # 找到 Ensembl ID，现在查找基因符号
                            if ensembl_id in gene_to_ens.values():
                                # 反向查找
                                for gs, eid in gene_to_ens.items():
                                    if eid == ensembl_id:
                                        gene_name = gs
                                        break
                            break

                    gene_embedding_data.append({
                        'gene_name': gene_name,
                        'gene_token': target_gene_token,
                        'embedding_value': mean_emb,
                        'n_detections': len(emb_list)
                    })

            if gene_embedding_data:
                # 创建 DataFrame 并保存
                gene_df = pd.DataFrame(gene_embedding_data)
                gene_csv = os.path.join(output_dir, f"{primary_gene}_gene_embeddings.csv")
                gene_df.to_csv(gene_csv, index=False)
                print(f"  ✓ Saved gene-level embeddings: {gene_csv}")
                print(f"    Total genes with embeddings: {len(gene_df)}")

                # 显示一些统计信息
                print(f"\n  Top 10 most affected genes (by embedding value):")
                gene_df_sorted = gene_df.sort_values('embedding_value')
                for idx, row in gene_df_sorted.head(10).iterrows():
                    print(f"    {row['gene_name']:20s} | {row['embedding_value']:.6f} | n={int(row['n_detections'])}")
            else:
                print(f"  ⚠ No gene embeddings found")
        else:
            print(f"  ⚠ No gene embedding file found")

    # =============================================================================
    # 最终总结
    # =============================================================================

    print("\n" + "="*80)
    print("ANALYSIS COMPLETE!")
    print("="*80)

    print(f"""
Gene(s): {', '.join([g for g, _ in gene_ensembl_ids])}
Perturbation: {perturb_type}
Cells analyzed: {dataset.num_rows:,}

Output directories:
  • Perturbation results: {output_dir}/
  • Statistics: {stats_output_dir}/

Key output files:
  1. {primary_gene}_{perturb_type}*.pickle
     - Raw perturbation results (cell and gene embeddings)

  2. *_cell_embedding_values.csv
     - Cell-level embedding values for downstream analysis

  3. {primary_gene}_gene_embeddings.csv
     - Gene-level embedding changes (identifies most affected genes)

  4. {primary_gene}_stats.csv
     - Statistical summary (if generated)
""")

    # 列出所有输出文件
    all_files = glob.glob(f"{output_dir}/*") + glob.glob(f"{stats_output_dir}/*")
    if all_files:
        print("Generated files:")
        for f in sorted(all_files):
            if os.path.isfile(f):
                size_mb = os.path.getsize(f) / (1024*1024)
                print(f"  • {os.path.basename(f)} ({size_mb:.2f} MB)")

    print("\n" + "="*80)
    print("NEXT STEPS")
    print("="*80)
    print("""
1. 查看输出目录中的结果文件

2. 分析细胞级别的嵌入变化:
   • PCA/UMAP 降维分析
   • 散点图展示细胞状态变化
   • 文件: {primary_gene}_cell_embedding_values.csv

3. 分析基因级别的嵌入变化:
   • 识别受影响最大的下游基因
   • 热图展示受影响基因
   • 基因集富集分析
   • 文件: {primary_gene}_gene_embeddings.csv

4. 统计分析 (如果生成了 stats):
   • 查看 {primary_gene}_stats.csv
   • 识别显著受影响的基因 (基于余弦相似度)
   • 设置阈值筛选高置信度目标基因

5. 下游分析:
   • 差异表达分析验证
   • 细胞类型特异性效应分析
   • 比较不同基因的扰动效果

示例可视化代码:
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# 加载基因级别嵌入值
gene_df = pd.read_csv("{output_dir}/{primary_gene}_gene_embeddings.csv")

# 显示最受影响的基因
print("Top 20 most affected genes:")
print(gene_df.nsmallest(20, 'embedding_value'))

# 可视化前20个受影响的基因
top20 = gene_df.nsmallest(20, 'embedding_value')
plt.figure(figsize=(10, 6))
plt.barh(range(len(top20)), top20['embedding_value'])
plt.yticks(range(len(top20)), top20['gene_name'])
plt.xlabel('Embedding Value (lower = more affected)')
plt.title('{primary_gene} {perturb_type} - Top 20 Affected Genes')
plt.tight_layout()
plt.savefig('{output_dir}/{primary_gene}_top20_genes.png', dpi=300)
plt.show()

# 如果生成了统计文件，也可以加载查看
# stats_df = pd.read_csv("{stats_output_dir}/{primary_gene}_stats.csv")
```
""")
    print("="*80 + "\n")

    return 0


def main():
    """主函数"""
    args = parse_arguments()
    return run_perturbation(args)


if __name__ == "__main__":
    sys.exit(main())
