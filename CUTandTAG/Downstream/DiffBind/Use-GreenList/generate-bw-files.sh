echo ">>>>>>>>>>> Step 6. Batch Converting BAM to Normalized bigWig <<<<<<<<<<<"

# 1. 创建用于存放 bigWig 结果的输出目录
mkdir -p ./bigWig_tracks
bw_out_dir="./bigWig_tracks"
bam_dir="../3_aligned_Bowtie2"

# 2. 定义包含 4 个合格样本名和各自 SizeFactor 的关联映射
# 格式为: "样本名:SizeFactor"
samples=(
    "Apcmin-DSS-LI-Tu-Epi-IgG-rep2:0.759835685651593"
    "Apcmin-DSS-LI-Tu-Epi-IgG-rep3:1"
    "Apcmin-DSS-LI-Tu-Epi-Runx1-antibody-rep2:1.03133853772125"
    "Apcmin-DSS-LI-Tu-Epi-Runx1-rep3:1.38530672770764"
)

# 3. 循环遍历 4 个样本并执行 bamCoverage
for item in "${samples[@]}"; do
    # 解析出样本名和对应的因子
    sample_name="${item%%:*}"
    size_factor="${item#*:}"
    
    # 💡 核心数学转换：计算 1 / SizeFactor 作为乘数，保留 6 位小数
    scale_multiplier=$(echo "scale=6; 1 / $size_factor" | bc)
    
    # 构建输入 BAM 和输出 BW 的完整路径
    input_bam="${bam_dir}/${sample_name}.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.Sorted.bam"
    output_bw="${bw_out_dir}/${sample_name}.greenlist_norm.bw"
    
    # 确保输入的 BAM 文件存在，并且其对应的索引文件（.bam.bai）也存在
    if [[ -f "$input_bam" ]]; then
        # 如果没有建立索引，自动用 samtools 补建，否则 bamCoverage 会报错
        if [[ ! -f "${input_bam}.bai" ]]; then
            echo "正在为 $sample_name 补建 BAM 索引..."
            samtools index -@ 4 "$input_bam"
        fi
        
        echo "正在转换样本: ${sample_name} (SizeFactor: ${size_factor} -> ScaleFactor: ${scale_multiplier}) ..."
        
        # 4. 执行转换
        # --binSize 10: 分辨率设为 10bp（常用于转录因子窄峰的细腻展现）
        # --extendReads: 强烈建议开启，自动根据双端测序片段大小延伸填满，可以让峰型更顺滑
        bamCoverage \
            -b "$input_bam" \
            -o "$output_bw" \
            --scaleFactor "$scale_multiplier" \
            --binSize 10 \
            --extendReads \
            -p 24
            
        echo "成功生成 BW: ${sample_name}.greenlist_norm.bw"
    else
        echo "警告: 找不到输入文件 $input_bam，跳过此样本。"
    fi
done

echo "=========================================================="
echo "🎉 所有合格样本转换完成！结果存放在: $bw_out_dir"
echo "=========================================================="