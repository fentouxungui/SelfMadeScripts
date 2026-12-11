#!/bin/bash
#
# ATAC-seq Peak Calling脚本（考虑alignmentSieve Read Shifting）
#
# 用法: ./callpeaks_post_readshift.sh <sample_name> <bam_file> <genome>
#
# 参数说明:
#   sample_name: 样本名称
#   bam_file: BAM文件路径（Shifted或未Shifted）
#   genome: 基因组 (dm/mm/hs)
#
# 示例:
#   ./callpeaks_post_readshift.sh EE_rep2 \
#       results/3_aligned_Bowtie2/EE-rep2.Shifted.bam \
#       dm
#

set -euo pipefail

# ===== 参数检查 =====
if [[ $# -lt 2 ]]; then
    echo "用法: $0 <sample_name> <bam_file> [genome]"
    echo ""
    echo "参数:"
    echo "  sample_name: 样本名称"
    echo "  bam_file: BAM文件路径"
    echo "  genome: 基因组 (dm/mm/hs，默认: dm)"
    echo ""
    echo "示例:"
    echo "  # 双端数据（已Shifted）"
    echo "  $0 EE_rep2 results/3_aligned_Bowtie2/EE-rep2.Shifted.bam dm"
    echo ""
    echo "  # 单端数据（未Shifted）"
    echo "  $0 Sample1 results/3_aligned_Bowtie2/Sample1.rmBlacklist.bam mm"
    exit 1
fi

SAMPLE_NAME=$1
BAM_FILE=$2
GENOME=${3:-"dm"}
OUTPUT_DIR="peak_results"
THREADS=12

# ===== 自动检测BAM类型 =====
BAM_BASENAME=$(basename "${BAM_FILE}")
IS_SHIFTED=false

if [[ "$BAM_BASENAME" =~ .*Shifted.*\.bam ]]; then
    IS_SHIFTED=true
    echo "✓ 检测到Shifted BAM文件"
elif [[ "$BAM_BASENAME" =~ .*rmBlacklist.*\.bam ]]; then
    IS_SHIFTED=false
    echo "✓ 检测到未Shifted BAM文件（单端或双端最终文件）"
else
    echo "⚠ 警告: 无法自动判断BAM类型"
    read -p "BAM文件是否已经过Read Shifting? (y/n): " -n 1 -r
    echo
    if [[ $REPLY =~ ^[Yy]$ ]]; then
        IS_SHIFTED=true
    else
        IS_SHIFTED=false
    fi
fi

# ===== 根据BAM类型设置MACS3参数 =====
if [[ "$IS_SHIFTED" == true ]]; then
    # Shifted BAM: 不使用MACS3的shift，使用--nomodel
    echo "使用Shifted BAM参数: --shift 0 --nomodel"
    MACS3_SHIFT="--shift 0"
    MACS3_MODEL="--nomodel"
    EXTSIZE="200"
else
    # 未Shifted BAM: 使用MACS3的shift
    echo "使用未Shifted BAM参数: --shift -100 --nomodel"
    MACS3_SHIFT="--shift -100"
    MACS3_MODEL="--nomodel"
    EXTSIZE="200"
fi

# ===== 创建输出目录 =====
SAMPLE_DIR="${OUTPUT_DIR}/${SAMPLE_NAME}"
mkdir -p "${SAMPLE_DIR}"

echo ""
echo "=========================================="
echo "ATAC-seq Peak Calling"
echo "=========================================="
echo "样本: ${SAMPLE_NAME}"
echo "BAM文件: ${BAM_FILE}"
echo "基因组: ${GENOME}"
echo "BAM类型: $([ "$IS_SHIFTED" == true ] && echo "Shifted" || echo "未Shifted")"
echo "输出目录: ${SAMPLE_DIR}"
echo "MACS3参数:"
echo "  ${MACS3_MODEL}"
echo "  ${MACS3_SHIFT}"
echo "  --extsize ${EXTSIZE}"
echo "=========================================="
echo ""

# ===== 1. 检查BAM文件 =====
echo "[Step 1] 检查BAM文件..."

if [[ ! -f "$BAM_FILE" ]]; then
    echo "❌ 错误: BAM文件不存在: ${BAM_FILE}"
    exit 1
fi

# 检查索引
if [[ ! -f "${BAM_FILE}.bai" ]]; then
    echo "  - BAM索引不存在，正在创建..."
    samtools index "${BAM_FILE}" -@ "${THREADS}"
    echo "  ✓ 索引创建完成"
else
    echo "  ✓ BAM索引存在"
fi

# 统计reads
total_reads=$(samtools view -c "${BAM_FILE}")
echo "  ✓ 总reads数: ${total_reads}"

# ===== 2. Peak Calling =====
echo ""
echo "[Step 2] 运行MACS3 peak calling..."

if macs3 callpeak \
    -t "${BAM_FILE}" \
    -f BAM \
    -g "${GENOME}" \
    -n "${SAMPLE_NAME}" \
    --keep-dup all \
    ${MACS3_MODEL} \
    ${MACS3_SHIFT} \
    --extsize "${EXTSIZE}" \
    --qvalue 0.05 \
    --outdir "${SAMPLE_DIR}" \
    --call-summits 2>&1 | tee "${SAMPLE_DIR}/macs3.log"; then

    echo "  ✓ Peak calling成功"
else
    echo "  ❌ Peak calling失败"
    exit 1
fi

# ===== 3. 统计Peaks =====
echo ""
echo "[Step 3] 统计Peak信息..."

NARROW_PEAK="${SAMPLE_DIR}/${SAMPLE_NAME}_peaks.narrowPeak"
SUMMIT_BED="${SAMPLE_DIR}/${SAMPLE_NAME}_summits.bed"

if [[ -f "$NARROW_PEAK" ]]; then
    peak_count=$(wc -l < "$NARROW_PEAK")
    echo "  ✓ Peak数量: ${peak_count}"

    # Peak宽度统计
    avg_width=$(awk '{sum+=$3-$2; count++} END {printf "%.2f", sum/count}' "$NARROW_PEAK")
    min_width=$(awk '{print $3-$2}' "$NARROW_PEAK" | sort -n | head -1)
    max_width=$(awk '{print $3-$2}' "$NARROW_PEAK" | sort -n | tail -1)
    echo "  平均Peak宽度: ${avg_width} bp"
    echo "  Peak宽度范围: ${min_width} - ${max_width} bp"

    # 信号强度统计
    avg_signal=$(awk '{sum+=$7; count++} END {printf "%.2f", sum/count}' "$NARROW_PEAK")
    max_signal=$(awk '{print $7}' "$NARROW_PEAK" | sort -n | tail -1)
    min_signal=$(awk '{print $7}' "$NARROW_PEAK" | sort -n | head -1)
    echo "  平均信号强度: ${avg_signal}"
    echo "  信号强度范围: ${min_signal} - ${max_signal}"

    # Q-value统计
    median_qval=$(awk '{print $9}' "$NARROW_PEAK" | sort -n | awk '{a[NR]=$1} END {if(NR%2==1) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2}')
    num_significant=$(awk '$9 < 0.01' "$NARROW_PEAK" | wc -l)
    echo "  中位数q-value: ${median_qval}"
    echo "  高置信度peaks (q<0.01): ${num_significant} (${num_significant}*100/${peak_count}%)"

else
    echo "  ❌ Peak文件未生成"
    exit 1
fi

if [[ -f "$SUMMIT_BED" ]]; then
    summit_count=$(wc -l < "$SUMMIT_BED")
    echo "  ✓ Summit数量: ${summit_count}"
fi

# ===== 4. 生成统计报告 =====
echo ""
echo "[Step 4] 生成统计报告..."

cat > "${SAMPLE_DIR}/peak_calling_summary.txt" << EOF
========================================
ATAC-seq Peak Calling Summary
========================================
分析日期: $(date)
操作者: $(whoami)
主机: $(hostname)

----------------------------------------
样本信息
----------------------------------------
样本名称: ${SAMPLE_NAME}
BAM文件: ${BAM_FILE}
基因组: ${GENOME}
BAM类型: $([ "$IS_SHIFTED" == true ] && echo "Shifted (已使用alignmentSieve)" || echo "未Shifted")
总reads数: ${total_reads}

----------------------------------------
MACS3参数
----------------------------------------
${MACS3_MODEL}
${MACS3_SHIFT}
--extsize ${EXTSIZE}
--keep-dup all
--qvalue 0.05
--call-summits

----------------------------------------
Peak Calling结果
----------------------------------------
Peak总数: ${peak_count}
Summit总数: ${summit_count}

Peak宽度统计:
  - 平均宽度: ${avg_width} bp
  - 宽度范围: ${min_width} - ${max_width} bp

信号强度统计:
  - 平均强度: ${avg_signal}
  - 强度范围: ${min_signal} - ${max_signal}

质量统计:
  - 中位数q-value: ${median_qval}
  - 高置信度peaks (q<0.01): ${num_significant} (${num_significant}*100/${peak_count}%)

----------------------------------------
输出文件
----------------------------------------
主要文件:
  - ${SAMPLE_NAME}_peaks.narrowPeak (用于下游分析)
  - ${SAMPLE_NAME}_summits.bed (精确peak位置)
  - ${SAMPLE_NAME}_peaks.xls (Excel格式)

日志和报告:
  - macs3.log (MACS3运行日志)
  - peak_calling_summary.txt (本报告)

----------------------------------------
质量控制建议
----------------------------------------

✓ 健康的ATAC-seq数据应该有:
  - 果蝇: 5,000-50,000 peaks
  - 人类/小鼠: 20,000-100,000 peaks
  - 平均peak宽度: 200-400 bp

⚠ 如果peak数量异常:
  - 太少 (<5k for dm): 检查测序深度、比对质量
  - 太多 (>100k for dm): 可能需要提高q-value阈值

⚠ 如果peak宽度异常:
  - 太窄 (<150 bp): 可能需要增加extsize
  - 太宽 (>600 bp): 可能需要减小extsize

========================================
EOF

echo "  ✓ 报告已生成: ${SAMPLE_DIR}/peak_calling_summary.txt"

# ===== 5. Peak质量可视化（可选）=====
echo ""
echo "[Step 5] 生成质量图（需要Python）..."

if command -v python3 &> /dev/null; then
    cat > "${SAMPLE_DIR}/plot_peak_quality.py" << 'EOFPYTHON'
#!/usr/bin/env python3
import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

try:
    peaks = pd.read_csv('${NARROW_PEAK}', sep='\t', header=None,
                        names=['chr', 'start', 'end', 'name', 'score', 'strand',
                               'signal', 'pval', 'qval', 'summit'])

    peaks['width'] = peaks['end'] - peaks['start']

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # 1. Peak宽度分布
    axes[0, 0].hist(peaks['width'], bins=100, edgecolor='black', color='steelblue', alpha=0.7)
    axes[0, 0].axvline(peaks['width'].mean(), color='red', linestyle='--', linewidth=2, label=f"Mean: {peaks['width'].mean():.1f} bp")
    axes[0, 0].set_xlabel('Peak Width (bp)', fontsize=12)
    axes[0, 0].set_ylabel('Frequency', fontsize=12)
    axes[0, 0].set_title('Peak Width Distribution', fontsize=14, fontweight='bold')
    axes[0, 0].legend()

    # 2. 信号强度分布
    axes[0, 1].hist(peaks['signal'], bins=100, edgecolor='black', color='coral', alpha=0.7)
    axes[0, 1].axvline(peaks['signal'].mean(), color='red', linestyle='--', linewidth=2, label=f"Mean: {peaks['signal'].mean():.1f}")
    axes[0, 1].set_xlabel('Signal Value', fontsize=12)
    axes[0, 1].set_ylabel('Frequency', fontsize=12)
    axes[0, 1].set_title('Signal Intensity Distribution', fontsize=14, fontweight='bold')
    axes[0, 1].legend()

    # 3. Q-value分布
    axes[1, 0].hist(peaks['qval'], bins=100, edgecolor='black', color='seagreen', alpha=0.7)
    axes[1, 0].set_xlabel('Q-value', fontsize=12)
    axes[1, 0].set_ylabel('Frequency', fontsize=12)
    axes[1, 0].set_title('Q-value Distribution (Log Scale)', fontsize=14, fontweight='bold')
    axes[1, 0].set_xscale('log')

    # 4. Peak score分布
    axes[1, 1].hist(peaks['score'], bins=100, edgecolor='black', color='orchid', alpha=0.7)
    axes[1, 1].set_xlabel('Peak Score', fontsize=12)
    axes[1, 1].set_ylabel('Frequency', fontsize=12)
    axes[1, 1].set_title('Peak Score Distribution', fontsize=14, fontweight='bold')

    plt.tight_layout()
    plt.savefig('${SAMPLE_DIR}/peak_quality_plots.png', dpi=300, bbox_inches='tight')
    print(f"  ✓ 图表已保存: ${SAMPLE_DIR}/peak_quality_plots.png")

except Exception as e:
    print(f"  ✗ 图表生成失败: {e}")
    sys.exit(1)
EOFPYTHON

    chmod +x "${SAMPLE_DIR}/plot_peak_quality.py"
    python3 "${SAMPLE_DIR}/plot_peak_quality.py" 2>/dev/null || echo "  ⚠ Python图表生成跳过（需要pandas/matplotlib）"
else
    echo "  ⚠ Python3未安装，跳过图表生成"
fi

# ===== 完成 =====
echo ""
echo "=========================================="
echo "✓ Peak Calling完成！"
echo "=========================================="
echo ""
echo "结果目录: ${SAMPLE_DIR}"
echo ""
echo "主要文件:"
echo "  📊 ${SAMPLE_NAME}_peaks.narrowPeak"
echo "  📍 ${SAMPLE_NAME}_summits.bed"
echo "  📈 ${SAMPLE_DIR}/peak_quality_plots.png (如果生成)"
echo ""
echo "统计报告:"
echo "  📄 ${SAMPLE_DIR}/peak_calling_summary.txt"
echo "  📋 ${SAMPLE_DIR}/macs3.log"
echo ""
echo "快速查看peak数量:"
echo "  wc -l ${NARROW_PEAK}"
echo ""
echo "=========================================="

# ===== 更新全局统计 =====
GLOBAL_STATS="${OUTPUT_DIR}/all_samples_statistics.txt"
if [[ ! -f "$GLOBAL_STATS" ]]; then
    echo -e "Sample\tPeak_Count\tAvg_Width\tMedian_Qval\tBAM_Type" > "$GLOBAL_STATS"
fi
echo -e "${SAMPLE_NAME}\t${peak_count}\t${avg_width}\t${median_qval}\t$([ "$IS_SHIFTED" == true ] && echo "Shifted" || echo "Unshifted")" >> "$GLOBAL_STATS"
echo "  ✓ 全局统计已更新: ${GLOBAL_STATS}"
