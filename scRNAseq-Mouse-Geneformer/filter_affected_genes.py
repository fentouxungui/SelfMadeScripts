#!/usr/bin/env python3
"""
根据检测次数和嵌入值筛选受影响基因

用法:
    python filter_affected_genes.py --input gene_embeddings.csv --output filtered_genes.csv
"""

import pandas as pd
import argparse
import sys


def filter_genes(df, n_detections_threshold, cosine_threshold):
    """筛选基因"""
    print(f"\n筛选条件:")
    print(f"  检测次数 >= {n_detections_threshold}")
    print(f"  Embedding value < {cosine_threshold}")

    df_filtered = df[
        (df['n_detections'] >= n_detections_threshold) &
        (df['embedding_value'] < cosine_threshold)
    ]

    print(f"\n筛选结果:")
    print(f"  原始基因数: {len(df)}")
    print(f"  筛选后基因数: {len(df_filtered)}")
    print(f"  保留比例: {100.0 * len(df_filtered) / len(df):.1f}%")

    return df_filtered


def main():
    parser = argparse.ArgumentParser(
        description='筛选受 Peg3 影响的基因',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 严格筛选（推荐用于发表）
  python filter_affected_genes.py -i gene_embeddings.csv -o filtered_strict.csv --n-det 50 --cosine 0.995

  # 中等筛选（平衡）
  python filter_affected_genes.py -i gene_embeddings.csv -o filtered_moderate.csv --n-det 20 --cosine 0.998

  # 宽松筛选（探索性）
  python filter_affected_genes.py -i gene_embeddings.csv -o filtered_loose.csv --n-det 10 --cosine 0.999
        """
    )

    parser.add_argument('-i', '--input', required=True, help='输入的基因嵌入 CSV 文件')
    parser.add_argument('-o', '--output', required=True, help='输出的筛选后 CSV 文件')
    parser.add_argument('--n-det', type=int, default=20, help='最小检测次数 (默认: 20)')
    parser.add_argument('--cosine', type=float, default=0.998, help='最大余弦相似度阈值 (默认: 0.998)')
    parser.add_argument('--top', type=int, help='只输出 top N 个基因')

    args = parser.parse_args()

    # 读取数据
    print(f"\n读取文件: {args.input}")
    df = pd.read_csv(args.input)
    print(f"  总基因数: {len(df)}")

    # 显示原始数据统计
    print(f"\n原始数据统计:")
    print(f"  检测次数: 最小={df['n_detections'].min()}, 最大={df['n_detections'].max()}, 平均={df['n_detections'].mean():.1f}")
    print(f"  Embedding value: 最小={df['embedding_value'].min():.6f}, 最大={df['embedding_value'].max():.6f}")

    # 筛选基因
    df_filtered = filter_genes(df, args.n_det, args.cosine)

    # 按 embedding value 排序
    df_filtered = df_filtered.sort_values('embedding_value')

    # 限制输出数量
    if args.top:
        df_filtered = df_filtered.head(args.top)
        print(f"\n只输出 top {args.top} 个基因")

    # 显示 Top 20
    print(f"\nTop 20 受影响的基因:")
    print("-" * 80)
    for idx, row in df_filtered.head(20).iterrows():
        print(f"{row['gene_name']:20s} | {row['embedding_value']:.6f} | n={int(row['n_detections']):4d}")

    # 保存结果
    df_filtered.to_csv(args.output, index=False)
    print(f"\n✓ 筛选结果已保存: {args.output}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
