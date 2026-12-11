#!/bin/bash

echo ">>>>>>>>>>> Step 5. Peak Calling with MACS3 (Independent Mode) <<<<<<<<<<<"

# 1. 明确定义输入与输出绝对路径
output_path="/data2/shared_data_backup/qiannn/CutTagseq/2026.07.10_CutTag_PE_Mouse-LI-DSS-Tumor-Runx1/results"
bowtie2_mapping_path="${output_path}/3_aligned_Bowtie2"

mkdir -p "${output_path}/6_macs3_peaks/single-call-peaks"
peaks_out_dir=$(cd "${output_path}/6_macs3_peaks/single-call-peaks" && pwd)

# 2. 自动包含所有合格样本的数组（已主动剔除测序量不足的 Rep1 样本）
samples=(
    "APCmin-DSS-LI-Tu-Epi-Runx1-antibody-Rep1" 
    "APCmin-DSS-LI-Tu-Epi-Control-Rep1"
    "Apcmin-DSS-LI-Tu-Epi-IgG-rep2"
    "Apcmin-DSS-LI-Tu-Epi-IgG-rep3"
    "Apcmin-DSS-LI-Tu-Epi-Runx1-antibody-rep2"
    "Apcmin-DSS-LI-Tu-Epi-Runx1-rep3"
)

# 3. 循环让每个样本独立进行 Peak Calling
for sample_name in "${samples[@]}"; do
    
    # 构建对应的输入 BAM 文件绝对路径
    # ⚠️ 请务必注意：这里使用的是你 ls 打印出来的 .Shifted.Sorted.bam 还是原本的 .bam？
    # 检查发现你提供的最新文件名后缀带有 Shifted.Sorted.bam，这里已为你更新为最准确的后缀：
    t_bam="${bowtie2_mapping_path}/${sample_name}.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.Sorted.bam"
    
    # 兜底验证：如果找不到带有 Shifted 的，则尝试寻找不带 Shifted 的原始命名
    if [[ ! -f "$t_bam" ]]; then
        t_bam="${bowtie2_mapping_path}/${sample_name}.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam"
    fi

    echo "=========================================================="
    echo "正在独立分析样本: ${sample_name} ..."
    echo "=========================================================="
    
    # 4. 执行不含对照组的 MACS3 Callpeak
    # -f BAMPE: 双端模式，MACS3 会自动把成对的 reads 视作一个片段片段进行精准定位
    # -g mm: 小鼠基因组大小
    # --keep-dup all: 极其重要！防止真实的高频剪切信号被 MACS3 误当成 PCR 重复抹去
    macs3 callpeak \
        -t "$t_bam" \
        -f BAMPE \
        -g mm \
        -n "${sample_name}" \
        --outdir "$peaks_out_dir" \
        -q 0.1 \
        --keep-dup all

done

echo "🎉 所有样本独立 Peak Calling 完成！"
echo "生成的 .narrowPeak 文件已存放在绝对路径: $peaks_out_dir"
