#! /bin/bash

#注意：一定要修改相关参数，包括后面的MACS3的物种信息

echo ">>>>>>>>>>> Step 5. Peak Calling with MACS3 & Blacklist Filtering <<<<<<<<<<<"

output_path="/data2/shared_data_backup/qiannn/CutTagseq/2026.07.10_CutTag_PE_Mouse-LI-DSS-Tumor-Runx1/results"
bowtie2_mapping_path="${output_path}/3_aligned_Bowtie2"


# 1. 创建输出目录
mkdir -p "${output_path}/6_macs3_peaks"
peaks_out_dir=$(cd "${output_path}/6_macs3_peaks" && pwd)

# # 2. 指定你的黑名单文件路径（以人类 hg38 为例）
# blacklist_bed="/path/to/hg38-blacklist.v2.bed"

# 3. 明确定义你的实验组和对照组（这里假设你的 BAM 文件命名很规整）
# 推荐通过数组的形式精确配对，防止 xargs 乱序
targets=("APCmin-DSS-LI-Tu-Epi-Runx1-antibody-Rep1" "Apcmin-DSS-LI-Tu-Epi-Runx1-antibody-rep2" "Apcmin-DSS-LI-Tu-Epi-Runx1-rep3")
controls=("APCmin-DSS-LI-Tu-Epi-Control-Rep1" "Apcmin-DSS-LI-Tu-Epi-IgG-rep2" "Apcmin-DSS-LI-Tu-Epi-IgG-rep3")

# 4. 循环进行一对一的 Peak Calling
for i in "${!targets[@]}"; do
    target_name="${targets[$i]}"
    control_name="${controls[$i]}"
    compare_name="${target_name}-vs-control"
    
    # 对应的 BAM 文件绝对路径
    t_bam="${bowtie2_mapping_path}/${target_name}.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam"
    c_bam="${bowtie2_mapping_path}/${control_name}.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam"
    
    echo "正在分析: ${target_name} vs ${control_name} ..."
    
    # 执行 MACS3
    # 💡 针对 CUT&Tag 的核心参数：
    # -f BAMPE: 必须是双端模式，MACS3 会自动利用双端测序的真实片段末端，无需估计 fragment size
    # -q 0.05: 窄峰（转录因子）推荐 q-value 0.05；如果是宽峰（如 H3K27me3）请改用 --broad 且 q-value 改为 0.1
    macs3 callpeak \
        -t "$t_bam" \
        -c "$c_bam" \
        -f BAMPE \
        -g mm \
        -n "${compare_name}" \
        --outdir "$peaks_out_dir" \
        -q 0.05 \
        --keep-dup all
        
    # # 5. 立刻使用 Blacklist 擦除假阳性峰
    # raw_peak="${peaks_out_dir}/${compare_name}_peaks.narrowPeak"
    # clean_peak="${peaks_out_dir}/${compare_name}_clean_peaks.narrowPeak"
    
    # if [[ -f "$raw_peak" ]]; then
    #     bedtools intersect -v -a "$raw_peak" -b "$blacklist_bed" > "$clean_peak"
    #     echo "成功生成过滤黑名单后的峰文件: $(basename $clean_peak)"
    # fi
done
