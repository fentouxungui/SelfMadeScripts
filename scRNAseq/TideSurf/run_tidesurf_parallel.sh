cat << 'EOF' > run_tidesurf_parallel.sh
#!/bin/bash

# ================= 配置区域 =================
CR_BASE_DIR="/data3/Xilab-Data-Analysis/yangdiyi/scRNAseq/2026.11.03_scRNAseq_PE_Mouse-Colon-duodenum-jujenum-ileum-Peg3-KO-Het/cellranger"
GTF_FILE="/home/xilab/reference/cellranger9_reference/refdata-gex-GRCm39-2024-A/genes/genes.gtf"
OUT_BASE_DIR="."

# 同时运行的样本数量（建议根据服务器CPU和磁盘I/O设为 4 或 8）
MAX_JOBS=4
# ===========================================

mkdir -p "${OUT_BASE_DIR}/logs"

# 定义单个样本的处理函数
process_sample() {
    sample_path="$1"
    gtf_file="$2"
    out_base="$3"

    sample_name=$(basename "${sample_path}")
    out_dir="${out_base}/${sample_name}"
    log_file="${out_base}/logs/${sample_name}.log"

    # 1. 检查输出目录是否已存在，存在则跳过
    if [ -d "${out_dir}" ]; then
        echo "[SKIP] $(date '+%H:%M:%S') 样本 ${sample_name} 已存在，跳过。"
        return 0
    fi

    echo "[START] $(date '+%H:%M:%S') 开始处理样本: ${sample_name}"

    # 2. 运行 tidesurf 并将独立日志写入 logs/ 文件夹
    tidesurf \
        --orientation sense \
        -o "${out_dir}" \
        "${sample_path}" \
        "${gtf_file}" > "${log_file}" 2>&1

    if [ $? -eq 0 ]; then
        echo "[DONE]  $(date '+%H:%M:%S') 样本 ${sample_name} 完成！"
    else
        echo "[ERROR] $(date '+%H:%M:%S') 样本 ${sample_name} 失败！详情请查看 ${log_file}"
        rm -rf "${out_dir}"
    fi
}

export -f process_sample

echo "开始并行扫描并处理目录: ${CR_BASE_DIR} (最大并行数: ${MAX_JOBS})"

# 筛选出包含 outs 文件夹的合法样本目录，并使用 xargs 开启多进程并发
find "${CR_BASE_DIR}" -mindepth 1 -maxdepth 1 -type d | while read -r dir; do
    if [ -d "${dir}/outs" ]; then
        echo "${dir}"
    fi
done | xargs -P "${MAX_JOBS}" -I {} bash -c 'process_sample "$@"' _ {} "${GTF_FILE}" "${OUT_BASE_DIR}"

echo "所有并行任务已结束！"
EOF
