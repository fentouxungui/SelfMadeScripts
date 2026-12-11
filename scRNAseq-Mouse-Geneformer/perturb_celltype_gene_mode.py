#!/usr/bin/env python3
"""
按细胞类型分析 Peg3 的虚拟敲除效果（使用 emb_mode="cell_and_gene"）

这个脚本可以：
1. 读取带细胞类型标注的数据集
2. 对每个细胞类型使用 emb_mode="cell_and_gene" 进行 Peg3 虚拟敲除
3. 计算每个细胞类型中显著受影响的基因

用法:
    # 分析特定细胞类型
    python perturb_celltype_gene_mode.py --celltypes "0,1,2"

    # 分析所有细胞类型
    python perturb_celltype_gene_mode.py --celltypes all --max-cells 100

    # 从已有结果分析显著基因
    python perturb_celltype_gene_mode.py --analyze-results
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
from collections import Counter
import pandas as pd


# =============================================================================
# 默认配置
DEFAULT_MODEL_PATH = '/home/xilab/zhangyc/softwares-tutorials/Python-Package-MouseGeneformer/models/mouse-Geneformer-L12-E20/mouse-Geneformer-L12-E20'
DEFAULT_TOKEN_DICT = '/home/xilab/zhangyc/softwares-tutorials/Python-Package-MouseGeneformer/MLM-re_token_dictionary_v1.pkl'
DEFAULT_GENE_NAME_DICT = '/home/xilab/zhangyc/softwares-tutorials/Python-Package-MouseGeneformer/MLM-re_token_dictionary_v1_GeneSymbol_to_EnsemblID.pkl'

DEFAULT_DATASET_PATH = './output_dataset/eec_for_geneformer.dataset/'
DEFAULT_OUTPUT_BASE = './perturbation_output_celltype_gene_mode'


def verify_dataset(dataset_path, cell_type_key='cell_type'):
    """验证数据集"""

    print("\n" + "="*80)
    print("验证数据集")
    print("="*80)

    dataset = load_from_disk(dataset_path)
    print(f"数据集: {dataset_path}")
    print(f"细胞数: {dataset.num_rows}")
    print(f"列: {dataset.column_names}")
    print(f"使用的细胞类型列: {cell_type_key}")

    # 检查是否有细胞类型信息
    if cell_type_key in dataset.column_names:
        print(f"✓ 找到 {cell_type_key} 列")
        cell_types = dataset[:][cell_type_key]
        ct_counts = Counter(cell_types)
        print(f"\n细胞类型分布 ({len(ct_counts)} 个类型):")
        for ct, count in ct_counts.most_common():
            print(f"  {ct}: {count} 个细胞")
        return True, list(ct_counts.keys()), ct_counts
    else:
        print(f"✗ 没有找到 {cell_type_key} 列")
        print("可用的列:", dataset.column_names)
        return False, [], {}


def analyze_by_celltype(args):
    """按细胞类型分析（使用 emb_mode="cell_and_gene"）"""

    print("\n" + "="*80)
    print("按细胞类型分析 Peg3 扰动 (emb_mode='cell_and_gene')")
    print("="*80)

    # 验证数据集
    has_celltype, cell_types, ct_counts = verify_dataset(args.dataset_path, args.cell_type_key)

    if not has_celltype:
        print(f"\n错误: 数据集没有 {args.cell_type_key} 列")
        return 1

    # 确定要分析的细胞类型
    if args.celltypes == 'all':
        cell_types_to_analyze = cell_types
    else:
        cell_types_to_analyze = args.celltypes.split(',')
        cell_types_to_analyze = [ct.strip() for ct in cell_types_to_analyze]

        # 验证
        invalid = [ct for ct in cell_types_to_analyze if ct not in cell_types]
        if invalid:
            print(f"\n✗ 错误: 无效的细胞类型: {invalid}")
            print(f"可用的细胞类型: {cell_types}")
            return 1

    print(f"\n将分析 {len(cell_types_to_analyze)} 个细胞类型:")
    for ct in cell_types_to_analyze:
        print(f"  - {ct}: {ct_counts[ct]} 个细胞")

    # 为每个细胞类型运行分析
    results = {}

    for i, cell_type in enumerate(cell_types_to_analyze):
        print(f"\n{'='*80}")
        print(f"分析细胞类型 {i+1}/{len(cell_types_to_analyze)}: {cell_type}")
        print(f"{'='*80}")

        # 创建输出目录
        output_dir = os.path.join(args.output_dir, f"Peg3_{cell_type}_perturbation")
        stats_output_dir = os.path.join(args.output_dir, f"Peg3_{cell_type}_stats")

        os.makedirs(output_dir, exist_ok=True)
        os.makedirs(stats_output_dir, exist_ok=True)

        try:
            # 初始化 InSilicoPerturber - 使用 emb_mode="cell_and_gene"
            isp = InSilicoPerturber(
                perturb_type=args.perturb_type,
                perturb_rank_shift=None,
                genes_to_perturb=['ENSMUSG00000002265'],  # Peg3
                combos=0,
                anchor_gene=None,
                model_type="Pretrained",
                token_dictionary_file=args.token_dict,
                emb_mode="cell_and_gene",  # 关键：使用 cell_and_gene 模式
                cell_emb_style="mean_pool",
                filter_data={args.cell_type_key: [cell_type]},  # 只分析该细胞类型
                max_ncells=args.max_cells,
                emb_layer=-1,
                forward_batch_size=args.batch_size,
                nproc=args.nproc
            )

            # 运行扰动分析
            print(f"  运行 InSilicoPerturber (emb_mode='cell_and_gene')...")
            isp.perturb_data(
                model_directory=args.model,
                input_data_file=args.dataset_path,
                output_directory=output_dir,
                output_prefix=f"Peg3_{cell_type}",
            )

            print(f"  ✓ 扰动分析完成")

            # 生成统计
            print(f"  生成统计...")
            ispstats = InSilicoPerturberStats(
                mode="aggregate_gene_shifts",
                genes_perturbed=['ENSMUSG00000002265'],
                combos=0,
                anchor_gene=None,
                cell_states_to_model=None,
                token_dictionary_file=args.token_dict,
                gene_name_id_dictionary_file=args.gene_name_dict
            )

            ispstats.get_stats(
                input_data_directory=output_dir,
                null_dist_data_directory=None,
                output_directory=stats_output_dir,
                output_prefix=f"Peg3_{cell_type}_gene_mode_stats"
            )

            print(f"  ✓ 统计已保存")

            # 保存结果摘要
            results[cell_type] = {
                'status': 'completed',
                'cells_available': ct_counts[cell_type],
                'output_dir': output_dir,
                'stats_dir': stats_output_dir
            }

        except Exception as e:
            print(f"  ✗ 错误: {e}")
            results[cell_type] = {'status': 'failed', 'error': str(e)}
            import traceback
            traceback.print_exc()

    # 生成汇总报告
    generate_summary_report(results, cell_types_to_analyze, args.output_dir)

    # 分析显著基因
    if args.analyze_genes:
        print("\n" + "="*80)
        print("分析每个细胞类型的显著受影响基因")
        print("="*80)
        analyze_significant_genes_by_celltype(
            results, cell_types_to_analyze,
            args.output_dir,
            min_detections=args.min_detections,
            cosine_threshold=args.cosine_threshold
        )

    return 0


def analyze_significant_genes_by_celltype(results, cell_types, output_base,
                                          min_detections=20, cosine_threshold=0.995):
    """分析每个细胞类型的显著受影响基因"""

    all_significant_genes = {}

    for cell_type in cell_types:
        if results[cell_type]['status'] != 'completed':
            continue

        stats_dir = results[cell_type]['stats_dir']
        stats_file = os.path.join(stats_dir, f"Peg3_{cell_type}_gene_mode_stats.csv")

        if not os.path.exists(stats_file):
            print(f"  {cell_type}: 未找到统计文件 {stats_file}")
            continue

        print(f"\n分析细胞类型: {cell_type}")

        # 读取统计结果
        try:
            df = pd.read_csv(stats_file)

            # 过滤：只保留基因级别的行
            df_genes = df[df['Affected'] != 'cell_emb'].copy()

            # 按条件过滤
            df_filtered = df_genes[
                (df_genes['N_Detections'] >= min_detections) &
                (df_genes['Cosine_sim_mean'] < cosine_threshold)
            ].copy().sort_values('Cosine_sim_mean')

            print(f"  找到 {len(df_filtered)} 个显著受影响的基因")

            if len(df_filtered) > 0:
                print(f"  前10个基因:")
                for _, row in df_filtered.head(10).iterrows():
                    print(f"    {row['Affected_gene_name']:20s} | Cosine: {row['Cosine_sim_mean']:.6f}")

                # 保存结果
                output_file = os.path.join(output_base, f"{cell_type}_significant_genes.csv")
                df_filtered.to_csv(output_file, index=False)
                print(f"  保存: {output_file}")

                all_significant_genes[cell_type] = df_filtered

        except Exception as e:
            print(f"  错误: {e}")
            continue

    # 比较不同细胞类型的结果
    if len(all_significant_genes) > 1:
        print("\n" + "="*80)
        print("比较不同细胞类型的显著受影响基因")
        print("="*80)

        compare_celltypes(all_significant_genes, output_base)


def compare_celltypes(all_significant_genes, output_base):
    """比较不同细胞类型的显著受影响基因"""

    # 创建一个汇总表
    all_gene_names = set()
    for cell_type, df in all_significant_genes.items():
        all_gene_names.update(df['Affected_gene_name'].tolist())

    all_gene_names = sorted(list(all_gene_names))

    # 创建比较矩阵
    comparison_data = []
    for gene_name in all_gene_names:
        row = {'Gene': gene_name}
        for cell_type, df in all_significant_genes.items():
            gene_data = df[df['Affected_gene_name'] == gene_name]
            if len(gene_data) > 0:
                row[f"{cell_type}_cosine"] = gene_data.iloc[0]['Cosine_sim_mean']
                row[f"{cell_type}_present"] = 1
            else:
                row[f"{cell_type}_cosine"] = 1.0
                row[f"{cell_type}_present"] = 0
        comparison_data.append(row)

    comparison_df = pd.DataFrame(comparison_data)

    # 保存比较结果
    output_file = os.path.join(output_base, "celltype_gene_comparison.csv")
    comparison_df.to_csv(output_file, index=False)
    print(f"\n保存细胞类型比较结果: {output_file}")

    # 找出在所有细胞类型都受影响的基因
    if len(all_significant_genes) > 1:
        celltype_list = list(all_significant_genes.keys())
        common_genes = comparison_df[
            comparison_df[[f"{ct}_present" for ct in celltype_list]].sum(axis=1) == len(celltype_list)
        ]['Gene'].tolist()

        print(f"\n在所有 {len(celltype_list)} 个细胞类型都受影响的基因: {len(common_genes)}")
        if len(common_genes) > 0:
            print("  示例:", ", ".join(common_genes[:10]))

        # 找出细胞类型特异性基因
        print("\n细胞类型特异性基因:")
        for cell_type in celltype_list:
            specific_genes = comparison_df[
                (comparison_df[f"{cell_type}_present"] == 1) &
                (comparison_df[[f"{ct}_present" for ct in celltype_list if ct != cell_type]].sum(axis=1) == 0)
            ]['Gene'].tolist()

            print(f"  {cell_type}: {len(specific_genes)} 个特异性基因")
            if len(specific_genes) > 0:
                print(f"    示例: {', '.join(specific_genes[:5])}")


def generate_summary_report(results, cell_types, output_base):
    """生成汇总报告"""

    report_file = os.path.join(output_base, 'celltype_analysis_summary.txt')

    with open(report_file, 'w') as f:
        f.write("="*80 + "\n")
        f.write("Peg3 虚拟敲除 - 按细胞类型分析汇总报告 (emb_mode='cell_and_gene')\n")
        f.write("="*80 + "\n\n")

        f.write(f"分析的细胞类型: {len(cell_types)}\n")
        for ct in cell_types:
            r = results[ct]
            f.write(f"\n{ct}:\n")
            if r['status'] == 'completed':
                f.write(f"  状态: ✓ 完成\n")
                f.write(f"  可用细胞数: {r['cells_available']}\n")
                f.write(f"  结果目录: {r['output_dir']}\n")
                f.write(f"  统计目录: {r['stats_dir']}\n")
            else:
                f.write(f"  状态: ✗ 失败\n")
                f.write(f"  错误: {r.get('error', 'Unknown')}\n")

        f.write("\n" + "="*80 + "\n")
        f.write("输出文件:\n")
        f.write("-"*80 + "\n")
        for ct in cell_types:
            if results[ct]['status'] == 'completed':
                stats_dir = results[ct]['stats_dir']
                f.write(f"\n{ct}:\n")
                f.write(f"  - 统计文件: {stats_dir}/Peg3_{ct}_gene_mode_stats.csv\n")
                f.write(f"  - 显著基因: {output_base}/{ct}_significant_genes.csv\n")

        f.write("\n" + "="*80 + "\n")
        f.write("下一步:\n")
        f.write("1. 查看各个细胞类型的显著受影响基因\n")
        f.write("2. 比较不同细胞类型之间的差异\n")
        f.write("3. 识别对 Peg3 敏感的细胞类型特异性基因\n")

    print(f"\n汇总报告已保存: {report_file}")


def parse_arguments():
    """解析命令行参数"""

    parser = argparse.ArgumentParser(
        description='按细胞类型分析 Peg3 的虚拟敲除效果 (emb_mode="cell_and_gene")',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 分析特定细胞类型
  python perturb_celltype_gene_mode.py --celltypes "0,1,2" --max-cells 200

  # 分析所有细胞类型（每个类型最多100个细胞）
  python perturb_celltype_gene_mode.py --celltypes all --max-cells 100

  # 使用更多进程加速
  python perturb_celltype_gene_mode.py --celltypes all --max-cells 50 --nproc 8
        """
    )

    parser.add_argument(
        '--dataset-path',
        default=DEFAULT_DATASET_PATH,
        help='输入数据集路径'
    )

    parser.add_argument(
        '--cell-type-key',
        default='celltype',
        help='数据集中用于细胞类型的列名 (默认: celltype)'
    )

    parser.add_argument(
        '--celltypes',
        default='0',
        help='细胞类型列表（用逗号分隔）或 "all"'
    )

    parser.add_argument(
        '--perturb-type',
        default='delete',
        choices=['delete', 'overexpress', 'inhibit', 'activate'],
        help='扰动类型 (默认: delete)'
    )

    parser.add_argument(
        '--max-cells',
        type=int,
        default=None,
        help='每个细胞类型分析的最大细胞数'
    )

    parser.add_argument(
        '--batch-size',
        type=int,
        default=8,
        help='批次大小'
    )

    parser.add_argument(
        '--nproc',
        type=int,
        default=1,
        help='并行进程数'
    )

    parser.add_argument(
        '--model',
        default=DEFAULT_MODEL_PATH,
        help='模型路径'
    )

    parser.add_argument(
        '--output-dir',
        default=DEFAULT_OUTPUT_BASE,
        help='输出目录'
    )

    parser.add_argument(
        '--token-dict',
        default=DEFAULT_TOKEN_DICT,
        help='Token dictionary 路径'
    )

    parser.add_argument(
        '--gene-name-dict',
        default=DEFAULT_GENE_NAME_DICT,
        help='Gene name dictionary 路径'
    )

    parser.add_argument(
        '--no-gene-analysis',
        dest='analyze_genes',
        action='store_false',
        help='不分析显著受影响的基因'
    )

    parser.add_argument(
        '--min-detections',
        type=int,
        default=20,
        help='最小检测次数 (默认: 20)'
    )

    parser.add_argument(
        '--cosine-threshold',
        type=float,
        default=0.995,
        help='余弦相似度阈值 (默认: 0.995)'
    )

    return parser.parse_args()


def main():
    args = parse_arguments()

    # 创建输出目录
    os.makedirs(args.output_dir, exist_ok=True)

    return analyze_by_celltype(args)


if __name__ == "__main__":
    sys.exit(main())
