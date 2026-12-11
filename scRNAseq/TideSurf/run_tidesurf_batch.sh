cat << 'EOF' > run_tidesurf_batch.sh
#!/bin/bash

# ================= 配置区域 =================
# Cell Ranger 样本总目录
CR_BASE_DIR="/data3/Xilab-Data-Analysis/yangdiyi/scRNAseq/2026.11.03_scRNAseq_PE_Mouse-Colon-duodenum-jujenum-ileum-Peg3-KO-Het/cellranger"

# 官方参考基因组 GTF 路径
GTF_FILE="/home/xilab/reference/cellranger9_reference/refdata-gex-GRCm39-2024-A/genes/genes.gtf"

# 输出根目录（默认为当前执行脚本的目录）
OUT_BASE_DIR="."
# ===========================================

echo "开始扫描目录: ${CR_BASE_DIR}"

# 遍历 CR_BASE_DIR 下的所有子目录
for sample_path in "${CR_BASE_DIR}"/*; do
    # 1. 确保是目录，且内部包含 Cell Ranger 的 outs 文件夹（排除非样本目录或日志文件夹）
    if [ -d "${sample_path}" ] && [ -d "${sample_path}/outs" ]; then
        sample_name=$(basename "${sample_path}")
        out_dir="${OUT_BASE_DIR}/${sample_name}"

        # 2. 检查输出目录是否已存在，存在则跳过
        if [ -d "${out_dir}" ]; then
            echo "[SKIP] 样本 ${sample_name} 的输出目录 (${out_dir}) 已存在，跳过处理。"
            continue
        fi

        echo "------------------------------------------------------------"
        echo "[START] $(date '+%Y-%m-%d %H:%M:%S') 正在处理样本: ${sample_name}"
        
        # 3. 运行 tidesurf
        tidesurf \
            --orientation sense \
            -o "${out_dir}" \
            "${sample_path}" \
            "${GTF_FILE}"

        # 检查上一步命令是否执行成功
        if [ $? -eq 0 ]; then
            echo "[DONE]  $(date '+%Y-%m-%d %H:%M:%S') 样本 ${sample_name} 处理完成！"
        else
            echo "[ERROR] $(date '+%Y-%m-%d %H:%M:%S') 样本 ${sample_name} 运行出错，已移除残留输出目录以便下次重跑。"
            rm -rf "${out_dir}"
        fi
    fi
done

echo "------------------------------------------------------------"
echo "所有样本扫描与处理结束！"
EOF
