#!/bin/bash

# ================= 配置区域 =================
FASTQ_BASE_DIR="/home/xilab/Data_Backup/YangDiyi/scRNAseq/2026.11.03_scRNAseq_PE_Mouse-Colon-duodenum-jujenum-ileum-Peg3-KO-Het"
INDEX_OUT="./GRCm39_simpleaf_index"
OUT_BASE_DIR="."
THREADS=24
# ===========================================

for sample_dir in "${FASTQ_BASE_DIR}"/*; do
    # 必须是目录
    [ -d "${sample_dir}" ] || continue
    sample_name=$(basename "${sample_dir}")
    out_dir="${OUT_BASE_DIR}/${sample_name}"

    # 检查是否存在 R1 fastq 文件（排除非样本目录）
    r1_list=$(ls "${sample_dir}"/*_R1_*.fastq.gz 2>/dev/null)
    [ -z "${r1_list}" ] && continue

    # 如果结果文件夹已存在，自动跳过
    if [ -d "${out_dir}/af_quant/alevin" ]; then
        echo "[SKIP] 样本 ${sample_name} 已完成定量，跳过。"
        continue
    fi

    echo "------------------------------------------------------------"
    echo "[START] $(date '+%Y-%m-%d %H:%M:%S') 正在处理样本: ${sample_name}"

    R1_FILES=$(ls "${sample_dir}"/*_R1_*.fastq.gz | tr '\n' ',' | sed 's/,$//')
    R2_FILES=$(ls "${sample_dir}"/*_R2_*.fastq.gz | tr '\n' ',' | sed 's/,$//')

    simpleaf quant \
      --reads1 "${R1_FILES}" \
      --reads2 "${R2_FILES}" \
      --index "${INDEX_OUT}/index" \
      --t2g-map "${INDEX_OUT}/index/t2g_3col.tsv" \
      --chemistry 10xv4-3p \
      --resolution cr-like \
      --expected-ori fw \
      --unfiltered-pl \
      --threads "${THREADS}" \
      --output "${out_dir}"

    if [ $? -eq 0 ]; then
        echo "[DONE]  $(date '+%Y-%m-%d %H:%M:%S') 样本 ${sample_name} 完成！"
    else
        echo "[ERROR] $(date '+%Y-%m-%d %H:%M:%S') 样本 ${sample_name} 报错，清理残留目录。"
        rm -rf "${out_dir}"
    fi
done

echo "------------------------------------------------------------"
echo "所有样本处理完毕！"

