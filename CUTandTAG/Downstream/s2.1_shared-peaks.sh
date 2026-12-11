echo ">>>>>>>>>>> Step 6.1 Finding Consensus Peaks for N Replicates <<<<<<<<<<<"

output_path="/data2/shared_data_backup/qiannn/CutTagseq/2026.07.10_CutTag_PE_Mouse-LI-DSS-Tumor-Runx1/results"
peaks_out_dir="${output_path}/6_macs3_peaks"
consensus_dir="${output_path}/6.1_macs3_consensus_peaks"
mkdir -p "$consensus_dir"

# 1. 自动收集目录下所有 clean 峰文件到数组中
# 假设您的样本命名规则都是以 _clean_peaks.narrowPeak 结尾
peak_files=(${peaks_out_dir}/*_clean_peaks.narrowPeak)

# 计算实际找到的样本总数 N
total_reps=${#peak_files[@]}

if [[ $total_reps -le 2 ]]; then
    echo "错误: 找到的样本数 ($total_reps) 小于或等于2，请检查输入路径或样本文件！"
    exit 1
fi

echo "共检测到 $total_reps 个生物学重复样本。"

# 2. 动态计算通过阈值 (您可以根据需求修改此处逻辑)
# 策略：默认采用“过半数支持”，即 N/2 向上取整。如果是 3 重复则阈值为 2；4 重复阈值为 2；5 重复阈值为 3。
# 如果您固定想要“只要 >= 2 个样本重复即保留”，可以直接把下面的 min_support 设为 2
min_support=$(( (total_reps + 1) / 2 ))
echo "筛选阈值：一个 Peak 必须至少在 $min_support 个重复样本中被检测到。"

# 3. 合并所有重复的 Peak 并统计重叠频次
# 无论有多少个文件，cat "${peak_files[@]}" 都可以一次性将它们全部展开倒出来
cat "${peak_files[@]}" \
| bedtools sort -i - \
| bedtools merge -i - -c 4 -o count \
> "${consensus_dir}/all_merged_overlap_counts.bed"

# 4. 根据动态阈值进行筛选
awk -v min_rep="$min_support" '$4 >= min_rep' "${consensus_dir}/all_merged_overlap_counts.bed" \
> "${consensus_dir}/consensus_peaks_min_${min_support}.bed"

# 5. 从第一个样本（数组第0个元素）中捞回标准的 10 列 narrowPeak 格式，供下游分析
first_peak="${peak_files[0]}"
bedtools intersect \
    -a "$first_peak" \
    -b "${consensus_dir}/consensus_peaks_min_${min_support}.bed" \
    -u \
    > "${consensus_dir}/RUNX1_consensus_final.narrowPeak"

# 6. 打印统计报告
echo "=========================================================="
echo "各个重复样本的原始峰数："
for pf in "${peak_files[@]}"; do
    echo "  - $(basename "$pf"): $(wc -l < "$pf")"
done
echo "----------------------------------------------------------"
echo "最终筛选出 (总计 $total_reps 选 $min_support) 的 Consensus Peak 数量: $(wc -l < ${consensus_dir}/RUNX1_consensus_final.narrowPeak)"
echo "=========================================================="
