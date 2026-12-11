#!/bin/bash
#
# ATAC-seq 分析流程 - 模块化版本
#
# 使用方法:
#   ./ATACseq_modular.sh [OPTIONS]
#
# 特点:
#   - 模块化设计，易于维护
#   - 完整的错误处理和日志
#   - 自动清理临时文件
#   - 灵活的参数配置
#

###############################################
# 脚本路径
###############################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON_LIB="${SCRIPT_DIR}/atacseq_common.sh"
FUNCTIONS_LIB="${SCRIPT_DIR}/atacseq_functions.sh"

###############################################
# 加载库文件
###############################################

if [ ! -f "$COMMON_LIB" ]; then
    echo "错误: 通用库文件未找到: ${COMMON_LIB}" >&2
    exit 1
fi

if [ ! -f "$FUNCTIONS_LIB" ]; then
    echo "错误: 函数库文件未找到: ${FUNCTIONS_LIB}" >&2
    exit 1
fi

# shellcheck source=atacseq_common.sh
source "$COMMON_LIB"

# shellcheck source=atacseq_functions.sh
source "$FUNCTIONS_LIB"

# 设置严格的错误处理（必须在加载库文件后）
set_common_strict_mode

###############################################
# 默认参数
###############################################

: "${BOWTIE2_INDEX:=/home/xilab/reference/bowtie2_index/drosophlia/ucsc-dm6/dm6}"
: "${BLACKLIST:=/data0/reference/encode-atac-seq-pipeline/dm6/dm6-blacklist.v2.bed}"
: "${GENES_BED:=/home/xilab/reference/Genome/Drosophlia/UCSC/dm6/dm6.refGene.bed}"
: "${READS_MIN_LENGTH:=25}"
: "${THREADS:=24}"
: "${OUTPUT:=results}"
: "${FASTQ:=fastq}"
: "${PAIRED:=false}"
: "${TEST:=false}"
: "${REMOVE_DUPLICATES:=false}"
: "${FILTER_MULTIMAPPED:=true}"
: "${MAPQ_THRESHOLD:=20}"
: "${DETAILED_SHIFT_ANALYSIS:=true}"
: "${INTERACTIVE:=false}"
: "${DEBUG:=false}"
: "${MULTIQC_CONFIG:=/home/xilab/reference/Scripts/config_example.yaml}"

###############################################
# 使用说明
###############################################

usage() {
    cat << EOF
$(basename "$0") - ATAC-seq 分析流程（模块化版本）

Usage:
    $0 [OPTIONS]

Options:
    -p <paired>                双端数据模式 (default: $PAIRED)
    -f <fastq_dir>             FASTQ文件目录 (default: $FASTQ)
    -j <threads>               线程数 (default: $THREADS)
    -m <min_length>            最小读长 (default: $READS_MIN_LENGTH)
    -i <bowtie2_index>         bowtie2索引文件
    -g <genes_bed>             基因注释BED文件
    -b <blacklist_bed>         黑名单区域BED文件
    -o <output_dir>            输出目录 (default: $OUTPUT)
    -t                         测试模式 (default: $TEST)
    -r <remove_dups>           是否去除PCR重复 (default: $REMOVE_DUPLICATES)
    -q <mapq_threshold>        MAPQ质量阈值 (default: $MAPQ_THRESHOLD)
    -fm <filter_multimapped>   是否过滤多重比对reads (default: $FILTER_MULTIMAPPED)
    --interactive              交互模式：删除旧目录前询问用户
    --debug                    调试模式
    -h                         显示帮助信息

Environment Variables:
    LOG_LEVEL                  日志级别: 0=DEBUG, 1=INFO, 2=WARN, 3=ERROR (default: 1)

Examples:
    # 果蝇ATAC-seq（双端数据）
    $0 -p true

    # 小鼠ATAC-seq（自定义参数）
    $0 -i /data0/reference/bowtie2_index/mm10/mm10 \\
       -g /data0/reference/UCSC/mm10/mm10.knownGene.bed \\
       -b /data0/reference/encode-atac-seq-pipeline/mm10/mm10.blacklist.bed \\
       -p true

    # 测试运行
    $0 -p true -t

    # 交互模式（删除旧目录前询问）
    $0 -p true --interactive

    # 调试模式
    $0 -p true --debug

EOF
    exit 0
}

###############################################
# 参数解析
###############################################

parse_arguments() {
    while getopts ":g:p:f:o:j:m:i:b:r:q:fm:t:h-:" opt; do
        case $opt in
            t)
                TEST="$OPTARG"
                log_info "启用测试模式: ${TEST}"
                ;;
            p)
                PAIRED="$OPTARG"
                log_info "设置双端数据模式: ${PAIRED}"
                ;;
            f)
                FASTQ="$OPTARG"
                log_info "设置FASTQ目录: ${FASTQ}"
                ;;
            j)
                THREADS="$OPTARG"
                log_info "设置线程数: ${THREADS}"
                ;;
            m)
                READS_MIN_LENGTH="$OPTARG"
                log_info "设置最小读长: ${READS_MIN_LENGTH}"
                ;;
            i)
                BOWTIE2_INDEX="$OPTARG"
                log_info "设置bowtie2索引: ${BOWTIE2_INDEX}"
                ;;
            o)
                OUTPUT="$OPTARG"
                log_info "设置输出目录: ${OUTPUT}"
                ;;
            g)
                GENES_BED="$OPTARG"
                log_info "设置基因注释: ${GENES_BED}"
                ;;
            b)
                BLACKLIST="$OPTARG"
                log_info "设置黑名单区域: ${BLACKLIST}"
                ;;
            r)
                REMOVE_DUPLICATES="$OPTARG"
                log_info "设置PCR重复去除: ${REMOVE_DUPLICATES}"
                ;;
            q)
                MAPQ_THRESHOLD="$OPTARG"
                log_info "设置MAPQ阈值: ${MAPQ_THRESHOLD}"
                ;;
            fm)
                FILTER_MULTIMAPPED="$OPTARG"
                log_info "设置多重比对过滤: ${FILTER_MULTIMAPPED}"
                ;;
            -)
                case "${OPTARG}" in
                    debug)
                        DEBUG=true
                        LOG_LEVEL=0
                        set -x
                        log_info "调试模式已启用"
                        ;;
                    interactive)
                        INTERACTIVE=true
                        log_info "交互模式已启用：删除旧目录前将询问用户"
                        ;;
                    *)
                        log_error "无效选项: --${OPTARG}"
                        usage
                        ;;
                esac
                ;;
            h)
                usage
                ;;
            \?)
                log_error "无效选项: -${OPTARG}"
                usage
                ;;
            :)
                log_error "选项 -${OPTARG} 需要参数"
                usage
                ;;
        esac
    done
}

###############################################
# 验证参数
###############################################

validate_arguments() {
    log_info "验证参数..."

    # 检查必需参数
    if [ -z "$OUTPUT" ] || [ -z "$BOWTIE2_INDEX" ] || [ -z "$BLACKLIST" ] || [ -z "$GENES_BED" ]; then
        log_error "缺少必需参数"
        usage
    fi

    # 将输出目录转换为绝对路径
    OUTPUT="$(cd "$(dirname "$OUTPUT")" && pwd)/$(basename "$OUTPUT")"
    log_debug "输出目录绝对路径: ${OUTPUT}"

    # 检查FASTQ目录
    check_dir "$FASTQ" "FASTQ目录" || return 1

    # 检查索引文件
    check_bowtie2_index "$BOWTIE2_INDEX" || return 1

    # 检查BED文件
    if [ ! -f "$BLACKLIST" ]; then
        log_warn "黑名单文件未找到: ${BLACKLIST}"
    fi

    if [ ! -f "$GENES_BED" ]; then
        log_warn "基因注释文件未找到: ${GENES_BED}"
    fi

    # 检查工具
    check_tools fastqc cutadapt bowtie2 samtools picard bedtools multiqc || return 1

    # 计算合适的线程数
    THREADS=$(calculate_threads "$THREADS")
    log_info "使用线程数: ${THREADS}"

    log_info "✓ 参数验证通过"
    return 0
}

###############################################
# 准备输出目录
###############################################

prepare_output_dirs() {
    local output_path="$1"

    log_info "准备输出目录结构..."

    # 检查是否存在旧的输出目录
    if [ -d "$output_path" ]; then
        log_warn "发现已存在的分析结果目录: ${output_path}"

        # 统计旧目录中的文件数量（用于提示）
        local old_file_count
        old_file_count=$(find "$output_path" -type f 2>/dev/null | wc -l)

        # 如果启用了交互模式，询问用户
        if [[ "$INTERACTIVE" == true ]]; then
            log_warn "旧目录包含 ${old_file_count} 个文件"

            if ! confirm_action "是否要删除旧的分析结果并重新运行？"; then
                log_error "用户取消操作，脚本退出"
                exit 1
            fi

            log_info "用户确认删除旧目录..."
        else
            log_warn "交互模式未启用，自动删除旧目录（使用 --interactive 参数启用确认提示）"
        fi

        # 删除旧的输出目录
        log_info "删除旧的输出目录: ${output_path}"
        rm -rf "$output_path"
    fi

    # 创建输出目录
    mkdir -p "$output_path"

    # 创建子目录
    mkdir -p "${output_path}/1_initial_qc"
    mkdir -p "${output_path}/2_trimmed_output"
    mkdir -p "${output_path}/3_aligned_Bowtie2"
    mkdir -p "${output_path}/4_bw_Bowtie2"
    mkdir -p "${output_path}/5_multiQC"

    log_info "✓ 输出目录准备完成: ${output_path}"
}

###############################################
# 生成样本元数据文件
###############################################

generate_sample_metadata() {
    local fastq_dir="$1"
    local output_file="$2"
    local paired="$3"

    log_info "生成样本元数据文件..."

    # 保存当前目录
    local current_dir
    current_dir="$(pwd)"

    # 获取样本列表
    local samples
    if [ -h "$fastq_dir" ]; then
        samples=($(ls -l "$(readlink "${fastq_dir}")" | grep "^[dl]" | awk '{print $9}'))
    else
        samples=($(ls -l "${fastq_dir}" | grep "^[dl]" | awk '{print $9}'))
    fi

    # 创建表头（使用绝对路径）
    if [[ "$paired" == true ]]; then
        echo -e 'SampleName\tR1\tR2' > "$output_file"
    else
        echo -e 'SampleName\tfastq' > "$output_file"
    fi

    # 处理每个样本
    for sample in "${samples[@]}"; do
        cd "${fastq_dir}/${sample}" || continue
        local fastq_files=($(ls *.gz 2>/dev/null))

        if [[ "$paired" == true ]]; then
            if [ ${#fastq_files[@]} -ne 2 ]; then
                log_warn "样本 ${sample} 的fastq文件数量不正确，跳过"
                cd "$current_dir" || continue
                continue
            fi

            if [[ ${fastq_files[0]/_R1_001.fastq.gz/_R2_001.fastq.gz} != ${fastq_files[1]} ]]; then
                log_warn "样本 ${sample} 的fastq文件名格式不正确，跳过"
                cd "$current_dir" || continue
                continue
            fi

            echo -e "${sample}\t${fastq_dir}/${sample}/${fastq_files[0]}\t${fastq_dir}/${sample}/${fastq_files[1]}" \
                >> "$output_file"
        else
            if [ ${#fastq_files[@]} -ne 1 ]; then
                log_warn "样本 ${sample} (单端模式) 的fastq文件数量不正确，跳过"
                cd "$current_dir" || continue
                continue
            fi

            echo -e "${sample}\t${fastq_dir}/${sample}/${fastq_files}" \
                >> "$output_file"
        fi

        cd "$current_dir" || true
    done

    log_info "✓ 样本元数据文件生成完成: ${output_file}"
    log_info "  找到 ${#samples[@]} 个样本"
}

###############################################
# 主函数
###############################################

main() {
    local start_time
    start_time=$(date +%s)

    log_section "ATAC-seq 分析流程开始"

    # 收集系统信息
    collect_system_info

    # 收集工具版本
    collect_tool_versions

    # 解析参数
    parse_arguments "$@"

    # 测试模式：创建数据子集
    if [[ "$TEST" == true ]]; then
        log_warn "启用测试模式：将从原始FASTQ文件提取前100000行..."

        local test_dir="test_fastq"
        if [ -d "$test_dir" ]; then
            log_info "测试模式：删除旧的测试目录..."
            rm -rf "$test_dir"
        fi

        mkdir -p "$test_dir"
        local test_fastq_dir="$(pwd)/${test_dir}"

        log_info "测试模式：创建数据子集..."

        # 获取样本列表
        local samples
        if [ -h "$FASTQ" ]; then
            samples=($(ls -l "$(readlink "${FASTQ}")" | grep "^[dl]" | awk '{print $9}'))
        else
            samples=($(ls -l "${FASTQ}" | grep "^[dl]" | awk '{print $9}'))
        fi

        # 为每个样本创建子集（使用原版的简单方式）
        for sample in "${samples[@]}"; do
            log_info "测试模式：处理样本 - ${sample}"

            mkdir -p "${test_fastq_dir}/${sample}"

            # 构建样本目录路径
            local sample_dir="${FASTQ}/${sample}"

            # 检查样本目录是否存在
            if [ ! -d "${sample_dir}" ]; then
                log_warn "样本目录不存在，跳过: ${sample_dir}"
                continue
            fi

            log_debug "样本目录: ${sample_dir}"

            # 使用 find + while read 方式（更可靠）
            find "${sample_dir}" -maxdepth 1 -name "*_001.fastq.gz" -type f | sort | while read -r fastq_file
            do
                if [ ! -f "$fastq_file" ]; then
                    log_warn "文件不存在，跳过: ${fastq_file}"
                    continue
                fi

                local filename
                filename=$(basename "${fastq_file}")

                log_info "测试模式：Subset 文件 ${filename}..."

                local temp_file="${test_fastq_dir}/${sample}/${filename%.gz}"

                # 提取前100000行（与原版完全一致）
                log_debug "提取文件: ${fastq_file} -> ${temp_file}"
                # 临时关闭错误检查，因为head关闭管道会导致zcat返回非零退出码
                set +e
                zcat "${fastq_file}" | head -n 100000 > "${temp_file}"
                local extract_status=$?
                set -e

                # 检查临时文件
                if [ ! -s "${temp_file}" ]; then
                    log_error "临时文件为空或创建失败: ${temp_file}"
                    continue
                fi

                log_debug "压缩文件: ${temp_file}"
                # 压缩文件
                gzip "${temp_file}"

                # 检查最终文件
                if [ ! -f "${temp_file}.gz" ]; then
                    log_error "压缩文件失败: ${temp_file}.gz"
                else
                    log_debug "测试文件创建成功: ${temp_file}.gz"
                fi
            done
        done

        # 验证测试数据创建成功
        local test_file_count
        test_file_count=$(find "$test_fastq_dir" -name "*.fastq.gz" | wc -l)
        if [ "$test_file_count" -eq 0 ]; then
            log_error "测试模式：未生成测试数据文件"
            exit 1
        fi

        log_info "测试模式：已生成 ${test_file_count} 个测试数据文件"

        # 更新FASTQ目录指向测试目录
        FASTQ="$test_fastq_dir"
        log_info "测试模式：使用测试数据目录 ${FASTQ}"
    fi

    # 验证参数
    validate_arguments || exit 1

    # 保存原始目录
    save_original_dir

    # 注册清理
    register_cleanup

    # 准备输出目录
    prepare_output_dirs "$OUTPUT"

    # 生成样本元数据
    local sample_meta_file="${OUTPUT}/sample_fastq_meta.txt"
    generate_sample_metadata "$FASTQ" "$sample_meta_file" "$PAIRED"

    # 定义路径变量
    local qc_path="${OUTPUT}/1_initial_qc"
    local trim_path="${OUTPUT}/2_trimmed_output"
    local bowtie2_path="${OUTPUT}/3_aligned_Bowtie2"
    local bw_path="${OUTPUT}/4_bw_Bowtie2"
    local multiqc_path="${OUTPUT}/5_multiQC"

    # 执行分析流程
    local step_start
    local step_end
    local step_duration

    # Step 1: FastQC
    step_start=$(date +%s)
    run_fastqc "$sample_meta_file" "$qc_path" "$THREADS"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 1 耗时: ${step_duration}秒"

    # Step 2: Cutadapt
    step_start=$(date +%s)
    run_cutadapt "$sample_meta_file" "$trim_path" "$READS_MIN_LENGTH" "$THREADS" "$PAIRED"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 2 耗时: ${step_duration}秒"

    # Step 3: Bowtie2
    step_start=$(date +%s)
    run_bowtie2 "$trim_path" "$bowtie2_path" "$BOWTIE2_INDEX" "$THREADS" "$PAIRED"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 3 耗时: ${step_duration}秒"

    # Step 4: Remove mitochondrial reads
    step_start=$(date +%s)
    remove_mito_reads "$bowtie2_path" "$THREADS"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 4 耗时: ${step_duration}秒"

    # Step 5: Remove PCR duplicates
    step_start=$(date +%s)
    remove_duplicates "$bowtie2_path" "$THREADS" "$PAIRED" "$REMOVE_DUPLICATES"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 5 耗时: ${step_duration}秒"

    # Step 6: Filter multi-mapped reads
    step_start=$(date +%s)
    filter_multimapped "$bowtie2_path" "$THREADS" "$MAPQ_THRESHOLD" "$FILTER_MULTIMAPPED"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 6 耗时: ${step_duration}秒"

    # Step 7: Remove blacklist regions
    step_start=$(date +%s)
    remove_blacklist "$bowtie2_path" "$BLACKLIST" "$THREADS"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 7 耗时: ${step_duration}秒"

    # Step 8: Generate QC plots
    step_start=$(date +%s)
    generate_qc_plots "$bowtie2_path" "$THREADS" "$PAIRED"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 8 耗时: ${step_duration}秒"

    # Step 9: Read shifting
    step_start=$(date +%s)
    if [[ "$PAIRED" == true ]]; then
        perform_read_shifting "$bowtie2_path" "$THREADS" "$PAIRED"
    else
        log_warn "跳过Read Shifting步骤：alignmentSieve仅支持双端测序数据"
    fi
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 9 耗时: ${step_duration}秒"

    # Step 10: Generate BigWig
    step_start=$(date +%s)
    generate_bigwig "$bowtie2_path" "$bw_path" "$THREADS" "$PAIRED"
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 10 耗时: ${step_duration}秒"

    # Step 11: MultiQC
    step_start=$(date +%s)
    if [ -f "$MULTIQC_CONFIG" ]; then
        generate_multiqc "$OUTPUT" "$multiqc_path" "$MULTIQC_CONFIG"
    else
        generate_multiqc "$OUTPUT" "$multiqc_path"
    fi
    step_end=$(date +%s)
    step_duration=$((step_end - step_start))
    log_info "Step 11 耗时: ${step_duration}秒"

    # 清理中间文件
    log_info "清理中间文件..."
    cd "$trim_path" || true
    rm -f *.fastq
    cd - > /dev/null || true

    # 计算总耗时
    local end_time
    end_time=$(date +%s)
    local total_duration
    total_duration=$((end_time - start_time))
    local hours=$((total_duration / 3600))
    local minutes=$(((total_duration % 3600) / 60))
    local seconds=$((total_duration % 60))

    log_section "分析完成！"
    log_info "总耗时: ${hours}小时 ${minutes}分钟 ${seconds}秒"
    log_info "输出目录: ${OUTPUT}"
    log_info "MultiQC报告: ${multiqc_path}/multiqc_report.html"

    return 0
}

###############################################
# 执行主函数
###############################################

main "$@"
