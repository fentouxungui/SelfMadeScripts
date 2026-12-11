#!/bin/bash
#
# atacseq_common.sh
# ATAC-seq 分析通用函数库
#
# 使用方法:
#   source atacseq_common.sh
#
# 提供:
#   - 日志函数
#   - 错误处理
#   - 工具检查
#   - 清理机制
#   - 通用工具函数
#

###############################################
# 严格错误处理
###############################################
set_common_strict_mode() {
    set -euo pipefail
}

###############################################
# 日志系统
###############################################

# 日志级别
readonly LOG_LEVEL_DEBUG=0
readonly LOG_LEVEL_INFO=1
readonly LOG_LEVEL_WARN=2
readonly LOG_LEVEL_ERROR=3

# 当前日志级别（可通过环境变量设置）
: "${LOG_LEVEL:=${LOG_LEVEL_INFO}}"

# 日志函数
log_debug() {
    if [ $LOG_LEVEL -le $LOG_LEVEL_DEBUG ]; then
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] [DEBUG] $*" >&2
    fi
}

log_info() {
    if [ $LOG_LEVEL -le $LOG_LEVEL_INFO ]; then
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] [INFO] $*"
    fi
}

log_warn() {
    if [ $LOG_LEVEL -le $LOG_LEVEL_WARN ]; then
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] [WARN] $*" >&2
    fi
}

log_error() {
    if [ $LOG_LEVEL -le $LOG_LEVEL_ERROR ]; then
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] [ERROR] $*" >&2
    fi
}

log_section() {
    local title="$1"
    local width=80

    log_info ""
    log_info "$(printf '=%.0s' $(seq 1 $width))"
    log_info "  $title"
    log_info "$(printf '=%.0s' $(seq 1 $width))"
}

###############################################
# 用户交互
###############################################

# 用户确认函数
# 参数:
#   $1: 提示信息
# 返回:
#   0: 用户确认（是）
#   1: 用户拒绝（否）
confirm_action() {
    local prompt="$1"
    local response

    # 循环直到获得有效输入
    while true; do
        # 显示提示信息
        echo -n "[$(date +'%Y-%m-%d %H:%M:%S')] [CONFIRM] ${prompt} [y/N]: " >&2

        # 尝试从终端读取，如果失败则从标准输入读取
        if [ -t 0 ]; then
            read -r response
        else
            # 在非交互式环境中，尝试打开终端
            if [ -t /dev/tty ]; then
                read -r response < /dev/tty 2>/dev/null || response=""
            else
                # 无法读取用户输入，默认返回1（拒绝）
                return 1
            fi
        fi

        # 转换为小写
        response=$(echo "$response" | tr '[:upper:]' '[:lower:]')

        # 检查响应
        case "$response" in
            y|yes)
                return 0
                ;;
            n|no|"")
                return 1
                ;;
            *)
                echo "无效输入，请输入 y/yes 或 n/no" >&2
                ;;
        esac
    done
}

###############################################
# 清理机制
###############################################

# 全局变量用于清理
declare -a CLEANUP_ITEMS=()
declare -a CLEANUP_FUNCTIONS=()

# 添加清理项（文件或目录）
add_cleanup_item() {
    CLEANUP_ITEMS+=("$1")
    log_debug "添加清理项: $1"
}

# 添加清理函数
add_cleanup_function() {
    CLEANUP_FUNCTIONS+=("$1")
    log_debug "添加清理函数: $1"
}

# 执行清理
_perform_cleanup() {
    local exit_code=$?

    if [ $exit_code -ne 0 ]; then
        log_error "脚本异常退出，退出码: ${exit_code}"
    else
        log_info "脚本正常退出，执行清理..."
    fi

    # 执行注册的清理函数
    for func in "${CLEANUP_FUNCTIONS[@]:-}"; do
        log_debug "执行清理函数: ${func}"
        eval "$func" || true
    done

    # 删除临时文件/目录
    if [ ${#CLEANUP_ITEMS[@]} -gt 0 ]; then
        if [ "${DEBUG:-false}" = true ]; then
            log_warn "调试模式：保留临时文件"
            log_info "临时文件列表:"
            printf '  - %s\n' "${CLEANUP_ITEMS[@]}"
        else
            log_info "清理临时文件..."
            for item in "${CLEANUP_ITEMS[@]}"; do
                if [ -e "$item" ]; then
                    log_debug "删除: ${item}"
                    rm -rf "$item" 2>/dev/null || true
                fi
            done
        fi
    fi

    # 恢复原始目录
    if [ -n "${ORIGINAL_DIR:-}" ] && [ "$(pwd)" != "$ORIGINAL_DIR" ]; then
        log_debug "恢复原始目录: ${ORIGINAL_DIR}"
        cd "$ORIGINAL_DIR" || true
    fi

    exit $exit_code
}

# 注册清理处理器
register_cleanup() {
    trap _perform_cleanup EXIT INT TERM
    log_debug "清理处理器已注册"
}

# 保存原始目录
save_original_dir() {
    ORIGINAL_DIR="$(pwd)"
    log_debug "保存原始目录: ${ORIGINAL_DIR}"
}

###############################################
# 工具检查
###############################################

# 检查单个工具
check_tool() {
    local tool="$1"
    local optional="${2:-false}"

    if command -v "$tool" &> /dev/null; then
        log_debug "找到工具: ${tool}"
        return 0
    else
        if [ "$optional" = false ]; then
            log_error "缺少必需工具: ${tool}"
            return 1
        else
            log_warn "缺少可选工具: ${tool}"
            return 0
        fi
    fi
}

# 检查多个工具
check_tools() {
    local tools=("$@")
    local missing=()

    log_info "检查必需工具..."

    for tool in "${tools[@]}"; do
        if ! check_tool "$tool" false; then
            missing+=("$tool")
        fi
    done

    if [ ${#missing[@]} -gt 0 ]; then
        log_error "以下工具未安装:"
        printf '  - %s\n' "${missing[@]}" >&2
        log_error "请使用 conda 安装: conda install -c bioconda ${missing[*]}"
        return 1
    fi

    log_info "✓ 所有必需工具已找到"
    return 0
}

# 检查文件
check_file() {
    local file="$1"
    local description="${2:-文件}"

    if [ ! -f "$file" ]; then
        log_error "${description}未找到: ${file}"
        return 1
    fi

    log_debug "${description}存在: ${file}"
    return 0
}

# 检查目录
check_dir() {
    local dir="$1"
    local description="${2:-目录}"

    if [ ! -d "$dir" ]; then
        log_error "${description}不存在: ${dir}"
        return 1
    fi

    log_debug "${description}存在: ${dir}"
    return 0
}

# 检查索引文件
check_bowtie2_index() {
    local index="$1"

    if [ -f "${index}.1.bt2" ] || [ -f "${index}.1.ebwt" ]; then
        log_debug "bowtie2 索引存在: ${index}"
        return 0
    else
        log_error "bowtie2 索引未找到: ${index}"
        return 1
    fi
}

###############################################
# 通用工具函数
###############################################

# 创建临时目录
create_temp_dir() {
    local prefix="${1:-atacseq}"

    local temp_dir
    temp_dir="$(mktemp -d -t "${prefix}.XXXXXXX")"

    if [ ! -d "$temp_dir" ]; then
        log_error "无法创建临时目录"
        return 1
    fi

    log_info "创建临时目录: ${temp_dir}"
    add_cleanup_item "$temp_dir"

    echo "$temp_dir"
}

# 获取文件绝对路径
get_absolute_path() {
    local path="$1"

    if [ -d "$path" ]; then
        (cd "$path" && pwd)
    elif [ -f "$path" ]; then
        local dir
        dir=$(dirname "$path")
        local filename
        filename=$(basename "$path")
        (cd "$dir" && echo "$(pwd)/${filename}")
    else
        log_error "路径不存在: ${path}"
        return 1
    fi
}

# 检查文件是否为空
check_file_not_empty() {
    local file="$1"
    local description="${2:-文件}"

    if [ ! -s "$file" ]; then
        log_error "${description}为空: ${file}"
        return 1
    fi

    log_debug "${description}非空: ${file}"
    return 0
}

# 统计文件行数
count_lines() {
    local file="$1"
    wc -l < "$file" 2>/dev/null || echo "0"
}

# 统计 reads 数目
count_reads() {
    local bam_file="$1"
    samtools view -c "$bam_file" 2>/dev/null || echo "0"
}

# 获取文件大小（人类可读）
get_file_size() {
    local file="$1"
    du -h "$file" | cut -f1
}

# 获取 CPU 核心数
get_cpu_cores() {
    if command -v nproc &> /dev/null; then
        nproc
    elif [ -f /proc/cpuinfo ]; then
        grep -c ^processor /proc/cpuinfo
    else
        echo "1"
    fi
}

# 获取系统内存（GB）
get_memory_gb() {
    if command -v free &> /dev/null; then
        free -g | awk '/^Mem:/{print $2}'
    else
        echo "Unknown"
    fi
}

###############################################
# 并发控制
###############################################

# 计算合适的线程数
calculate_threads() {
    local requested="$1"
    local max_ratio="${2:-0.75}"  # 默认使用75%的CPU核心

    local total_cores
    total_cores=$(get_cpu_cores)

    local max_threads
    max_threads=$(echo "${total_cores} * ${max_ratio}" | bc | cut -d. -f1)

    if [ "$requested" -gt "$max_threads" ]; then
        log_warn "请求的线程数 (${requested}) 超过最大值 (${max_threads})，使用最大值"
        echo "$max_threads"
    else
        echo "$requested"
    fi
}

###############################################
# 进度显示
###############################################

# 进度条（简单版）
show_progress() {
    local current=$1
    local total=$2
    local width=50
    local percentage=$((current * 100 / total))
    local filled=$((width * current / total))
    local empty=$((width - filled))

    printf "\r["
    printf "%${filled}s" | tr ' ' '='
    printf "%${empty}s" | tr ' ' ' '
    printf "] %d%% (%d/%d)" "$percentage" "$current" "$total"
}

# 完成进度条
finish_progress() {
    local total=$1
    show_progress "$total" "$total"
    echo ""
}

###############################################
# 错误处理增强
###############################################

# 安全的 cd 命令
safe_cd() {
    local dir="$1"

    if [ ! -d "$dir" ]; then
        log_error "目录不存在: ${dir}"
        return 1
    fi

    cd "$dir" || return 1
    log_debug "切换到目录: ${dir}"
}

# 安全的 source 命令
safe_source() {
    local file="$1"

    if [ ! -f "$file" ]; then
        log_error "文件不存在: ${file}"
        return 1
    fi

    # shellcheck source=...
    source "$file"
}

# 运行命令并记录
run_cmd() {
    local cmd="$1"
    local description="${2:-执行命令}"

    log_debug "${description}: ${cmd}"

    if eval "$cmd"; then
        log_debug "${description}成功"
        return 0
    else
        local exit_code=$?
        log_error "${description}失败，退出码: ${exit_code}"
        return $exit_code
    fi
}

###############################################
# 配置验证
###############################################

# 验证配置
validate_config() {
    local config_file="$1"
    local -n config_ref=$2  # nameref

    log_info "验证配置文件: ${config_file}"

    if [ ! -f "$config_file" ]; then
        log_error "配置文件不存在"
        return 1
    fi

    # source 配置文件
    safe_source "$config_file" || return 1

    # 验证必需参数
    local required_params=(
        "bowtie2_index"
        "blacklist"
        "genes_bed"
        "output"
        "fastq"
    )

    for param in "${required_params[@]}"; do
        if [ -z "${config_ref[$param]:-}" ]; then
            log_error "缺少必需参数: ${param}"
            return 1
        fi
    done

    log_info "✓ 配置验证通过"
    return 0
}

###############################################
# 统计信息收集
###############################################

# 收集系统信息
collect_system_info() {
    log_info "系统信息:"
    log_info "  主机名: $(hostname)"
    log_info "  用户: $(whoami)"
    log_info "  CPU 核心数: $(get_cpu_cores)"
    log_info "  总内存: $(get_memory_gb) GB"
    log_info "  工作目录: $(pwd)"
    log_info "  日期: $(date)"
}

# 收集工具版本信息
collect_tool_versions() {
    log_info "工具版本信息:"

    local tools=(fastqc cutadapt bowtie2 samtools picard bedtools multiqc)

    for tool in "${tools[@]}"; do
        if command -v "$tool" &> /dev/null; then
            local version
            case "$tool" in
                fastqc)
                    version=$(timeout 2 fastqc --version 2>&1 | head -1 || echo "fastqc (installed)")
                    ;;
                cutadapt)
                    version=$(timeout 2 cutadapt --version 2>&1 || echo "cutadapt (installed)")
                    ;;
                bowtie2)
                    version=$(timeout 2 bowtie2 --version 2>&1 | head -1 || echo "bowtie2 (installed)")
                    ;;
                samtools)
                    version=$(timeout 2 samtools --version 2>&1 | head -1 || echo "samtools (installed)")
                    ;;
                picard)
                    # picard 版本检查 - 简单检查是否安装
                    version="picard (installed)"
                    ;;
                bedtools)
                    version=$(timeout 2 bedtools --version 2>&1 || echo "bedtools (installed)")
                    ;;
                multiqc)
                    version=$(timeout 2 multiqc --version 2>&1 || echo "multiqc (installed)")
                    ;;
            esac
            log_info "  ${tool}: ${version}"
        fi
    done
}

###############################################
# 导出函数
###############################################

# 导出所有主要函数供其他脚本使用
export -f log_debug log_info log_warn log_error log_section
export -f add_cleanup_item add_cleanup_function register_cleanup save_original_dir
export -f check_tool check_tools check_file check_dir check_bowtie2_index
export -f create_temp_dir get_absolute_path check_file_not_empty
export -f count_reads count_lines get_file_size
export -f get_cpu_cores get_memory_gb calculate_threads
export -f show_progress finish_progress
export -f safe_cd safe_source run_cmd
export -f collect_system_info collect_tool_versions

###############################################
# 初始化（如果直接运行此脚本）
###############################################

if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
    log_info "atacseq_common.sh - 通用函数库"
    log_info "使用方法: source atacseq_common.sh"
fi
