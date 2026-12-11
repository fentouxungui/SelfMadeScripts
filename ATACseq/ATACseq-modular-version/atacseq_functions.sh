#!/bin/bash
#
# atacseq_functions.sh
# ATAC-seq 分析专用函数库
#
# 使用方法:
#   source atacseq_common.sh  # 先加载通用库
#   source atacseq_functions.sh
#

# 确保 atacseq_common.sh 已加载
if ! declare -F log_info &> /dev/null; then
    echo "错误: 请先加载 atacseq_common.sh" >&2
    exit 1
fi

###############################################
# Step 1: FASTQ QC (FastQC)
###############################################

run_fastqc() {
    local sample_file="$1"
    local output_dir="$2"
    local threads="${3:-4}"

    log_section "Step 1: FASTQ 质量控制 (FastQC)"

    mkdir -p "$output_dir"

    log_info "运行 FastQC..."
    log_info "  输入: ${sample_file}"
    log_info "  输出: ${output_dir}"
    log_info "  线程数: ${threads}"

    # 从元数据文件提取所有fastq文件路径（跳过表头）
    # 对于双端数据，提取第2列(R1)和第3列(R2)
    tail -n +2 "$sample_file" | awk '{print $2 "\n" $3}' | tr '\n' '\0' | \
        xargs -0 -r -P "$threads" fastqc -o "$output_dir" -t "$threads"

    log_info "✓ FastQC 完成"
}

###############################################
# Step 2: Trim Adapters (Cutadapt)
###############################################

run_cutadapt() {
    local sample_file="$1"
    local output_dir="$2"
    local min_length="${3:-25}"
    local threads="${4:-4}"
    local paired="${5:-false}"

    log_section "Step 2: 去除接头序列 (Cutadapt)"

    mkdir -p "$output_dir"

    local adapter="CTGTCTCTTATACACATCT"

    if [[ "$paired" == true ]]; then
        log_info "双端数据模式"
        tail -n +2 "$sample_file" | \
            xargs -P "$((threads/6))" -n 3 sh -c "
            cutadapt \
                -a ${adapter} \
                -A ${adapter} \
                -m ${min_length} \
                -j 6 \
                -o ${output_dir}/\${0}.cutadapt_R1.fastq \
                -p ${output_dir}/\${0}.cutadapt_R2.fastq \
                \$1 \$2 \
                > ${output_dir}/\${0}.cutadapt.log 2>&1
            "
    else
        log_info "单端数据模式"
        tail -n +2 "$sample_file" | \
            xargs -P "$((threads/6))" -n 2 sh -c "
            cutadapt \
                -a ${adapter} \
                -m ${min_length} \
                -j 6 \
                -o ${output_dir}/\${0}.cutadapt.fastq \
                \$1 \
                > ${output_dir}/\${0}.cutadapt.log 2>&1
            "
    fi

    log_info "✓ Cutadapt 完成"
    log_info "  输出目录: ${output_dir}"
}

###############################################
# Step 3: Alignment (Bowtie2)
###############################################

run_bowtie2() {
    local trim_dir="$1"
    local output_dir="$2"
    local index="$3"
    local threads="${4:-4}"
    local paired="${5:-false}"

    log_section "Step 3: 序列比对 (Bowtie2)"

    mkdir -p "$output_dir"

    cd "$trim_dir" || return 1

    if [[ "$paired" == true ]]; then
        log_info "双端数据比对"
        ls *.cutadapt_R1.fastq | while read -r r1_file; do
            local sample_name
            sample_name=$(basename "$r1_file" .cutadapt_R1.fastq)
            local r2_file="${r1_file/_R1/_R2}"

            log_info "比对样本: ${sample_name}"

            bowtie2 \
                -p "$threads" \
                --very-sensitive \
                -x "$index" \
                -1 "$r1_file" \
                -2 "$r2_file" \
                2> "${output_dir}/${sample_name}.bowtie2.log" | \
            samtools view -u -@ 4 - | \
            samtools sort -@ 4 -o "${output_dir}/${sample_name}.sorted.bam"

            log_info "  完成比对: ${sample_name}"
        done
    else
        log_info "单端数据比对"
        ls *cutadapt.fastq | while read -r fq_file; do
            local sample_name
            sample_name=$(basename "$fq_file" .cutadapt.fastq)

            log_info "比对样本: ${sample_name}"

            bowtie2 \
                -p "$threads" \
                --very-sensitive \
                -x "$index" \
                -U "$fq_file" \
                2> "${output_dir}/${sample_name}.bowtie2.log" | \
            samtools view -u -@ 4 - | \
            samtools sort -@ 4 -o "${output_dir}/${sample_name}.sorted.bam"

            log_info "  完成比对: ${sample_name}"
        done
    fi

    cd - > /dev/null || return 1

    log_info "✓ Bowtie2 比对完成"
}

###############################################
# Step 4: Remove Mitochondrial Reads
###############################################

remove_mito_reads() {
    local bam_dir="$1"
    local threads="${2:-4}"

    log_section "Step 4: 去除线粒体reads"

    cd "$bam_dir" || return 1

    # 建立索引
    log_info "建立BAM文件索引..."
    ls *.bam | xargs -P "$((threads/4))" -n 1 sh -c 'samtools index $0 -@ 4'

    # 统计原始reads
    log_info "统计原始reads..."
    ls *.sorted.bam | xargs -P "$threads" -n 1 sh -c '
        samtools idxstats $0 > ./${0%.sorted.bam}.idxstat.log
    '

    # 去除线粒体reads
    log_info "过滤线粒体reads..."
    ls *.sorted.bam | xargs -P "$((threads/9))" -n 1 sh -c '
        samtools view -@ 4 -h $0 | \
        grep -v chrM | \
        samtools sort -@ 4 -O bam -o ./${0%.sorted.bam}.rmChrM.bam
    '

    # 移动原始文件
    mkdir -p raw_bam
    mv *.sorted.bam *.sorted.bam.bai ./raw_bam

    # 重新建立索引
    ls *.bam | xargs -P "$((threads/4))" -n 1 sh -c 'samtools index $0 -@ 4'

    cd - > /dev/null || return 1

    log_info "✓ 线粒体reads去除完成"
}

###############################################
# Step 5: Remove PCR Duplicates
###############################################

remove_duplicates() {
    local bam_dir="$1"
    local threads="${2:-4}"
    local paired="${3:-false}"
    local perform_remove="${4:-false}"

    log_section "Step 5: 去除PCR重复"

    if [[ "$perform_remove" != true ]]; then
        log_warn "跳过PCR duplicate removal（推荐用于ATAC-seq）"
        log_info "创建符号链接以保持文件命名一致性"

        cd "$bam_dir" || return 1
        ls *rmChrM.bam | while read -r bam_file; do
            ln -sf "$bam_file" "${bam_file%.bam}.rmDup.bam"
        done
        cd - > /dev/null || return 1

        log_info "✓ 符号链接创建完成"
        return 0
    fi

    log_warn "正在执行PCR duplicate removal（不推荐用于ATAC-seq）"

    cd "$bam_dir" || return 1

    if [[ "$paired" == true ]]; then
        log_info "使用 picard MarkDuplicates (PE模式)"
        ls *rmChrM.bam | xargs -P "$threads" -n 1 sh -c '
            picard MarkDuplicates \
                I=$0 \
                O=${0%.bam}.rmDup.bam \
                REMOVE_DUPLICATES=true \
                VALIDATION_STRINGENCY=LENIENT \
                METRICS_FILE=${0%.rmChrM.bam}.rmDup.log
        '
    else
        log_info "使用 samtools markdup (SE模式)"
        ls *rmChrM.bam | xargs -P "$((threads/4))" -n 1 sh -c '
            samtools markdup -r -@ 4 -s $0 ${0%bam}rmDup.bam \
                > ${0%rmChrM.bam}rmDup.log 2>&1
        '
    fi

    cd - > /dev/null || return 1

    log_info "✓ PCR duplicate removal完成"
}

###############################################
# Step 6: Filter Multi-mapped Reads
###############################################

filter_multimapped() {
    local bam_dir="$1"
    local threads="${2:-4}"
    local mapq_threshold="${3:-20}"
    local perform_filter="${4:-true}"

    log_section "Step 6: 过滤多重比对reads"
    log_info "MAPQ阈值: ${mapq_threshold}"

    cd "$bam_dir" || return 1

    if [[ "$perform_filter" != true ]]; then
        log_warn "跳过多重比对reads过滤"
        log_info "创建符号链接以保持文件命名一致性"

        ls *rmDup.bam | while read -r bam_file; do
            ln -sf "$bam_file" "${bam_file%.bam}.rmMulti.sorted.bam"
        done

        cd - > /dev/null || return 1
        log_info "✓ 符号链接创建完成"
        return 0
    fi

    log_info "过滤MAPQ < ${mapq_threshold} 的reads..."

    ls *rmDup.bam | xargs -P "$((threads/4))" -n 1 sh -c "
        samtools view -h -@ 4 -q ${mapq_threshold} \$0 | \
        samtools sort -@ 4 -O bam -o \${0%.bam}.rmMulti.sorted.bam
    "

    # 清理中间文件
    rm -f *.rmMulti.bam
    rm -f *.rmDup.bam
    rm -f *.rmChrM.bam

    cd - > /dev/null || return 1

    log_info "✓ 多重比对reads过滤完成"
}

###############################################
# Step 7: Remove Blacklist Regions
###############################################

remove_blacklist() {
    local bam_dir="$1"
    local blacklist="$2"
    local threads="${3:-4}"

    log_section "Step 7: 去除黑名单区域"

    cd "$bam_dir" || return 1

    # 建立索引
    ls *rmMulti.sorted.bam | xargs -P "$((threads/4))" -n 1 sh -c 'samtools index ${0} -@ 4'

    # 去除黑名单区域
    log_info "去除黑名单区域..."
    for bam in *rmMulti.sorted.bam; do
        bedtools intersect -nonamecheck -v -abam "$bam" -b "${blacklist}" \
            > "${bam%.bam}.rmBlacklist.bam"
    done

    # 重新建立索引
    ls *rmBlacklist.bam | xargs -P "$((threads/4))" -n 1 sh -c 'samtools index $0 -@ 4'

    # 清理中间文件
    rm -f *.rmMulti.sorted.bam.bai
    rm -f *.rmMulti.sorted.bam

    cd - > /dev/null || return 1

    log_info "✓ 黑名单区域去除完成"
}

###############################################
# Step 8: Quality Control Plots
###############################################

generate_qc_plots() {
    local bam_dir="$1"
    local threads="${2:-4}"
    local paired="${3:-false}"

    log_section "Step 8: 生成质量控制图表"

    cd "$bam_dir" || return 1

    local bam_files
    bam_files=$(ls *rmBlacklist.bam)

    if [[ "$paired" == true ]]; then
        log_info "双端数据：使用 --extendReads"

        multiBamSummary bins \
            --bamfiles $bam_files \
            --minMappingQuality 20 \
            --labels $(ls *rmBlacklist.bam | xargs -n1 sh -c 'echo ${0//.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam}') \
            --numberOfProcessor "$threads" \
            --outFileName readCounts.npz \
            --outRawCounts readCounts.tab \
            --extendReads

        bamPEFragmentSize \
            -hist fragmentSize.png \
            -T "Fragment size of PE data" \
            --maxFragmentLength 1000 \
            -b $bam_files \
            --numberOfProcessors "$threads" \
            --samplesLabel $(ls *rmBlacklist.bam | xargs -n1 sh -c 'echo ${0//.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam}') \
            --table fragmentSize.table.txt \
            --outRawFragmentLengths fragmentSize.raw.txt
    else
        log_info "单端数据"

        multiBamSummary bins \
            --bamfiles $bam_files \
            --minMappingQuality 20 \
            --labels $(ls *rmBlacklist.bam | xargs -n1 sh -c 'echo ${0//.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam}') \
            --numberOfProcessor "$threads" \
            --outFileName readCounts.npz \
            --outRawCounts readCounts.tab
    fi

    # 绘制相关性图和PCA
    local bam_count
    bam_count=$(ls *.bam | wc -l)

    if [ "$bam_count" -ge 3 ]; then
        log_info "绘制相关性分析图表..."
        plot_correlation
    else
        log_info "样本数量少于3个，跳过相关性分析（需要至少3个样本）"
    fi

    # PCA需要至少2个样本
    if [ "$bam_count" -ge 2 ]; then
        log_info "绘制PCA图..."
        plotPCA \
            -in readCounts.npz \
            --plotTitle "PCA plot of Read Counts" \
            -o PCA_readCounts.pdf
    else
        log_warn "样本数量少于2个，跳过PCA分析（需要至少2个样本）"
    fi

    cd - > /dev/null || return 1

    log_info "✓ 质量控制图表生成完成"
}

###############################################
# 相关性分析
###############################################

plot_correlation() {
    log_info "生成相关性图表..."

    plotCorrelation \
        -in readCounts.npz \
        --corMethod pearson --skipZeros \
        --plotTitle "Pearson Correlation of Read Counts" \
        --whatToPlot scatterplot \
        -o scatterplot_PearsonCorr_BAMScores.png \
        --removeOutliers \
        --outFileCorMatrix PearsonCorr_BAMScores.tab &

    plotCorrelation \
        -in readCounts.npz \
        --corMethod spearman --skipZeros \
        --plotTitle "Spearman Correlation of Read Counts" \
        --whatToPlot scatterplot \
        -o scatterplot_SpearmanCorr_BAMScores.png \
        --removeOutliers \
        --outFileCorMatrix SpearmanCorr_BAMScores.tab &

    plotCorrelation \
        -in readCounts.npz \
        --corMethod spearman --skipZeros \
        --plotTitle "Spearman Correlation of Read Counts" \
        --whatToPlot heatmap --colorMap RdYlBu --plotNumbers \
        -o heatmap_SpearmanCorr_readCounts.png \
        --removeOutliers \
        --outFileCorMatrix SpearmanCorr_readCounts.tab &

    plotCorrelation \
        -in readCounts.npz \
        --corMethod pearson --skipZeros \
        --plotTitle "Pearson Correlation of Read Counts" \
        --whatToPlot heatmap --colorMap RdYlBu --plotNumbers \
        -o heatmap_PearsonCorr_readCounts.png \
        --removeOutliers \
        --outFileCorMatrix PearsonCorr_readCounts.tab &

    wait  # 等待所有后台任务完成

    log_info "✓ 相关性图表生成完成"
}

###############################################
# Step 9: Read Shifting
###############################################

perform_read_shifting() {
    local bam_dir="$1"
    local threads="${2:-4}"
    local paired="${3:-false}"

    log_section "Step 9: Read Shifting (alignmentSieve)"

    # 检查是否为双端数据
    if [[ "$paired" == false ]]; then
        log_warn "跳过Read Shifting：alignmentSieve仅支持双端测序数据"
        return 0
    fi

    cd "$bam_dir" || return 1

    log_info "创建统计文件..."
    echo -e "Sample\tInput_Reads\tOutput_Reads\tFiltered_Reads\tFiltered_Percent" \
        > alignmentSieve_filtering_stats.txt

    ls *rmBlacklist.bam | while read -r bam_file; do
        local sample_name
        sample_name=$(basename "$bam_file" .rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam)

        log_info "处理样本: ${sample_name}"

        # 统计输入reads
        local input_reads
        input_reads=$(samtools view -c "$bam_file")
        log_info "  输入reads数: ${input_reads}"

        # 执行shifting
        alignmentSieve \
            -b "$bam_file" \
            -o "${bam_file%.bam}.Shifted.bam" \
            --ATACshift \
            --numberOfProcessor "$threads"

        # 生成BED文件
        alignmentSieve \
            -b "$bam_file" \
            -o "${bam_file%.bam}.Shifted.bed" \
            --ATACshift \
            --numberOfProcessor "$threads" \
            --BED

        # 统计输出reads
        local output_reads
        output_reads=$(samtools view -c "${bam_file%.bam}.Shifted.bam")
        log_info "  输出reads数: ${output_reads}"

        # 计算过滤率
        local filtered_reads=$((input_reads - output_reads))
        local filtered_percent
        filtered_percent=$(echo "scale=2; $filtered_reads * 100 / $input_reads" | bc)
        log_info "  过滤reads数: ${filtered_reads} (${filtered_percent}%)"

        # 保存统计
        echo -e "${sample_name}\t${input_reads}\t${output_reads}\t${filtered_reads}\t${filtered_percent}%" \
            >> alignmentSieve_filtering_stats.txt

        log_info "  完成: ${sample_name}"
    done

    # 为Shifted BAM文件排序并建立索引（供后续BigWig生成使用）
    log_info "对Shifted BAM文件排序并建立索引..."
    for shifted_bam in *.Shifted.bam; do
        if [ -f "$shifted_bam" ]; then
            local sorted_bam="${shifted_bam%.bam}.sorted.bam"
            log_debug "排序: ${shifted_bam} -> ${sorted_bam}"
            samtools sort -@ "$threads" -o "$sorted_bam" "$shifted_bam"

            log_debug "建立索引: ${sorted_bam}"
            samtools index "$sorted_bam" -@ "$threads"

            # 删除未排序的文件，重命名排序后的文件
            rm -f "$shifted_bam"
            mv "$sorted_bam" "$shifted_bam"
            mv "${sorted_bam}.bai" "${shifted_bam}.bai"
        fi
    done

    log_info "✓ Read shifting完成"
    log_info "  统计文件: alignmentSieve_filtering_stats.txt"
}

###############################################
# Step 10: Generate BigWig Files
###############################################

generate_bigwig() {
    local bam_dir="$1"
    local bw_dir="$2"
    local threads="${3:-4}"
    local paired="${4:-false}"

    log_section "Step 10: 生成BigWig文件"

    mkdir -p "$bw_dir"

    cd "$bam_dir" || return 1

    if [[ "$paired" == true ]]; then
        log_info "双端数据：使用Read Shifting后的BAM文件和 --extendReads"
        ls *.Shifted.bam | while read -r bam_file; do
            local sample_name
            sample_name=$(basename "$bam_file" .rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.bam)

            log_info "生成BigWig: ${sample_name}"

            bamCoverage -b "$bam_file" \
                -o "${bw_dir}/${sample_name}.RPKM.bw" \
                -of bigwig \
                -p "$threads" \
                --extendReads \
                --normalizeUsing RPKM \
                -bs 1 \
                > "${sample_name}.bamCoverage.RPKM.log" 2>&1

            bamCoverage -b "$bam_file" \
                -o "${bw_dir}/${sample_name}.BPM.bw" \
                -of bigwig \
                -p "$threads" \
                --extendReads \
                --normalizeUsing BPM \
                -bs 1 \
                > "${sample_name}.bamCoverage.BPM.log" 2>&1
        done
    else
        log_info "单端数据"
        ls *rmBlacklist.bam | while read -r bam_file; do
            local sample_name
            sample_name=$(basename "$bam_file" .rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam)

            log_info "生成BigWig: ${sample_name}"

            bamCoverage -b "$bam_file" \
                -o "${bw_dir}/${sample_name}.RPKM.bw" \
                -of bigwig \
                -p "$threads" \
                --normalizeUsing RPKM \
                -bs 1 \
                > "${sample_name}.bamCoverage.log" 2>&1

            bamCoverage -b "$bam_file" \
                -o "${bw_dir}/${sample_name}.BPM.bw" \
                -of bigwig \
                -p "$threads" \
                --normalizeUsing BPM \
                -bs 1 \
                > "${sample_name}.bamCoverage.BPM.log" 2>&1
        done
    fi

    cd - > /dev/null || return 1

    log_info "✓ BigWig文件生成完成"
}

###############################################
# Step 11: MultiQC Report
###############################################

generate_multiqc() {
    local output_path="$1"
    local multiqc_output="$2"
    local config_file="${3:-}"

    log_section "Step 11: 生成MultiQC报告"

    mkdir -p "$multiqc_output"

    if [[ -n "$config_file" && -f "$config_file" ]]; then
        log_info "使用配置文件: ${config_file}"
        multiqc -f "$output_path" \
            --outdir "$multiqc_output" \
            -c "$config_file"
    else
        log_info "使用默认配置"
        multiqc -f "$output_path" \
            --outdir "$multiqc_output"
    fi

    log_info "✓ MultiQC报告生成完成"
    log_info "  报告位置: ${multiqc_output}"
}

###############################################
# 导出函数
###############################################

export -f run_fastqc
export -f run_cutadapt
export -f run_bowtie2
export -f remove_mito_reads
export -f remove_duplicates
export -f filter_multimapped
export -f remove_blacklist
export -f generate_qc_plots
export -f plot_correlation
export -f perform_read_shifting
export -f generate_bigwig
export -f generate_multiqc

###############################################
# 初始化检查
###############################################

if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
    log_info "atacseq_functions.sh - ATAC-seq分析函数库"
    log_info "使用方法: source atacseq_functions.sh"
fi
