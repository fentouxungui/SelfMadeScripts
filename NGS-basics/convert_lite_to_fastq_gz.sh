#!/bin/bash

################################################################################
# NCBI GSE .lite 文件转换为 gzip 压缩的 FASTQ 格式
# 使用方法: bash convert_lite_to_fastq_gz.sh
################################################################################

# 设置 conda 环境路径
CONDA_ENV="/home/xilab/software/miniconda-envs/bioinfo"
FASTQ_DUMP="${CONDA_ENV}/bin/fasterq-dump"

# 检查 conda 环境是否存在
if [ ! -d "$CONDA_ENV" ]; then
    echo "错误: conda 环境 $CONDA_ENV 不存在"
    exit 1
fi

# 检查 fasterq-dump 是否可用
if [ ! -x "$FASTQ_DUMP" ]; then
    echo "错误: fasterq-dump 不可用"
    exit 1
fi

echo "=========================================="
echo "NCBI GSE .lite 文件转换脚本"
echo "=========================================="
echo ""

# 步骤 1: 重命名 .lite.1 文件为 .lite
echo "[步骤 1/4] 重命名 .lite.1 文件为 .lite..."
rename_count=0
for file in *.lite.1; do
    if [ -f "$file" ]; then
        mv "$file" "${file%.1}"
        echo "  已重命名: $file -> ${file%.1}"
        ((rename_count++))
    fi
done
echo "  重命名完成，共处理 $rename_count 个文件"
echo ""

# 步骤 2: 使用 fasterq-dump 转换为 FASTQ 格式
echo "[步骤 2/4] 使用 fasterq-dump 转换为 FASTQ 格式..."
echo "  使用 $FASTQ_DUMP"
echo "  并行处理中..."

# 获取 CPU 核心数，用于设置线程数
cpu_cores=$(nproc)
threads=$((cpu_cores > 4 ? 4 : cpu_cores))

for lite_file in *.lite; do
    if [ -f "$lite_file" ]; then
        echo "  处理: $lite_file"
        $FASTQ_DUMP --split-3 -O . "$lite_file" 2>&1 | grep -E "spots read|reads written" &
    fi
done
wait
echo "  FASTQ 转换完成"
echo ""

# 步骤 3: 压缩 FASTQ 文件
echo "[步骤 3/4] 压缩 FASTQ 文件为 .gz 格式..."
for fastq_file in *.lite.fastq; do
    if [ -f "$fastq_file" ]; then
        base_name="${fastq_file%.lite.fastq}"
        echo "  压缩: $fastq_file -> ${base_name}.fastq.gz"
        gzip -c "$fastq_file" > "${base_name}.fastq.gz" &
    fi
done
wait
echo "  压缩完成"
echo ""

# 步骤 4: 清理中间文件
echo "[步骤 4/4] 清理中间文件..."
cleaned_count=0
for fastq_file in *.lite.fastq; do
    if [ -f "$fastq_file" ]; then
        rm -f "$fastq_file"
        echo "  已删除: $fastq_file"
        ((cleaned_count++))
    fi
done
echo "  清理完成，共删除 $cleaned_count 个中间文件"
echo ""

# 显示最终结果
echo "=========================================="
echo "转换完成！生成的文件："
echo "=========================================="
ls -lh *.fastq.gz 2>/dev/null || echo "未找到 .fastq.gz 文件"

echo ""
echo "原始 .lite 文件仍然保留，如需删除请手动执行："
echo "  rm -f *.lite"
