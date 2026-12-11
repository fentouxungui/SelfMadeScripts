# MACS3 Peak Calling 指南 - ATAC-seq数据分析

## 目录

- [1. MACS3简介](#1-macs3简介)
- [2. ATAC-seq Peak Calling流程](#2-atac-seq-peak-calling流程)
- [3. 单样本Peak Calling](#3-单样本peak-calling)
- [4. 差异Peak分析](#4-差异peak分析)
- [5. 批量处理脚本](#5-批量处理脚本)
- [6. 参数优化指南](#6-参数优化指南)
- [7. 结果解读与质控](#7-结果解读与质控)
- [8. 常见问题解答](#8-常见问题解答)

---

## 1. MACS3简介

### 1.1 什么是MACS3?

**MACS3** (Model-based Analysis of ChIP-Seq) 是最常用的Peak Calling工具，虽然最初为ChIP-seq开发，但也广泛用于ATAC-seq数据分析。

**主要功能:**
- Peak Calling: 识别开放染色质区域
- 差异分析: 比较不同条件下的peak差异
- 可视化: 生成peak覆盖图

**ATAC-seq vs ChIP-seq:**
- ATAC-seq的peak更窄、更锐利
- 建议使用`--nomodel`和`--shift`参数
- Fragment size是关键参数

### 1.2 安装MACS3

```bash
# 使用conda安装（推荐）
conda install -c bioconda macs3

# 或使用pip安装
pip install MACS3

# 验证安装
macs3 --version
# 推荐: macs3 2.2.7 或更高版本
```

### 1.3 MACS3核心命令

```bash
# 单样本Peak Calling
macs3 callpeak -t treatment.bam -c control.bam -f BAM -g hs -n output_name

# 差异Peak分析
macs3 bdgdiff --t1 treatment1.bdg.gz --c1 control1.bdg.gz ...
```

---

## 2. ATAC-seq Peak Calling流程

### 2.1 标准流程

```
ATAC-seq数据
    ↓
[可选] 对照样本 (Input或Control)
    ↓
Peak Calling (MACS3)
    ↓
Peak文件 (narrowPeak/summit.bed)
    ↓
下游分析
```

### 2.2 输入文件要求

**必需文件:**
- **Treatment BAM**: 实验组比对文件（最终分析用的BAM）
  - 双端: `*.Shifted.bam` (Read Shifting后)
  - 单端: `*.rmBlacklist.bam`
- **Control BAM** (可选): 对照样本
  - Input DNA（如果有的话）
  - 或使用其他样本作为对照

**文件准备:**
```bash
# 检查BAM文件是否已排序和建立索引
samtools view -H Sample.Shifted.bam | head -n 3
ls -lh Sample.Shifted.bam.bai

# 如果没有索引，建立索引
samtools index Sample.Shifted.bam
```

### 2.3 ATAC-seq特有参数

| 参数 | 说明 | ATAC-seq推荐值 |
|-----|------|---------------|
| `--format BAM` | 输入文件格式 | `BAM` |
| `--keep-dup all` | 保留所有reads | `all` (不去重复) |
| `--nomodel` | 不构建模型 | ✅ 使用 |
| `--shift` | reads偏移 | `-100` (见说明) |
| `--extsize` | 扩展大小 | `200` |
| `--qvalue` | q值阈值 | `0.05` |
| `--broad` | 宽peak模式 | ATAC-seq通常不用 |

**关键参数说明:**

1. **`--shift -100 --extsize 200`**
   - ATAC-seq的Tn5切割位点在开放区域中心
   - 负shift使peak中心对齐到开放区域
   - extsize=200模拟fragment size

2. **`--keep-dup all`**
   - ATAC-seq的PCR重复可能反映真实信号
   - 与流程设计保持一致（默认不去重复）

3. **`--nomodel`**
   - 不使用MACS的模型构建
   - 配合shift/extsize手动指定

---

## 3. 单样本Peak Calling

### 3.1 无对照的Peak Calling

最简单的场景，没有对照样本：

```bash
#!/bin/bash

# ATAC-seq Peak Calling (无对照)
# 使用方法: ./callpeaks_single.sh <sample_name> <bam_file>

SAMPLE_NAME=$1
BAM_FILE=$2
GENOME_SIZE="dm"  # 果蝇: dm, 小鼠: mm, 人类: hs
THREADS=8

echo "Peak Calling for ${SAMPLE_NAME}..."

macs3 callpeak \
    -t "${BAM_FILE}" \
    -f BAM \
    -g "${GENOME_SIZE}" \
    -n "${SAMPLE_NAME}" \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --qvalue 0.05 \
    --outdir peaks_${SAMPLE_NAME} \
    --call-summits

echo "Peak Calling completed!"
echo "Results: peaks_${SAMPLE_NAME}/"
```

**使用示例:**
```bash
# 果蝇ATAC-seq
./callpeaks_single.sh EE_rep2 \
    results/3_aligned_Bowtie2/EE-rep2.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.bam

# 小鼠ATAC-seq
./callpeaks_single.sh Mouse_atac \
    results/3_aligned_Bowtie2/Mouse.Sample.Shifted.bam
```

**输出文件:**
```
peaks_EE_rep2/
├── EE_rep2_peaks.narrowPeak     # 主要peak文件（供下游分析）
├── EE_rep2_summits.bed          # Peak summits（精确定位）
├── EE_rep2_peaks.xls            # Excel格式（方便查看）
└── EE_rep2_control_lambda.txt   # 统计信息
```

### 3.2 有对照的Peak Calling

如果有对照样本（Input DNA）：

```bash
#!/bin/bash

# ATAC-seq Peak Calling (有对照)
# 使用方法: ./callpeaks_with_control.sh <name> <treatment_bam> <control_bam>

NAME=$1
TREATMENT_BAM=$2
CONTROL_BAM=$3
GENOME_SIZE="hs"  # 人类: hs, 小鼠: mm, 果蝇: dm
THREADS=8

echo "Peak Calling for ${NAME} with control..."

macs3 callpeak \
    -t "${TREATMENT_BAM}" \
    -c "${CONTROL_BAM}" \
    -f BAM \
    -g "${GENOME_SIZE}" \
    -n "${NAME}" \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --qvalue 0.05 \
    --outdir peaks_${NAME} \
    --call-summits

echo "Peak Calling completed!"
```

**使用示例:**
```bash
./callpeaks_with_control.sh \
    Treatment_vs_Input \
    results/3_aligned_Bowtie2/Treatment.Shifted.bam \
    results/3_aligned_Bowtie2/Input.Shifted.bam
```

### 3.3 简化版（直接命令）

**双端数据:**
```bash
macs3 callpeak \
    -t Sample.Shifted.bam \
    -f BAM \
    -g dm \
    -n Sample \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --qvalue 0.05 \
    --call-summits
```

**单端数据:**
```bash
macs3 callpeak \
    -t Sample.rmBlacklist.bam \
    -f BAM \
    -g dm \
    -n Sample \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --qvalue 0.05 \
    --call-summits
```

---

## 4. 差异Peak分析

### 4.1 使用MACS3 bdgdiff

**场景**: 比较两个条件（如Treatment vs Control）的peak差异

```bash
#!/bin/bash

# 差异Peak分析
# 需要先使用macs3 callpeak生成bdg文件

# Step 1: 使用--BDG选项生成bedgraph文件
echo "Step 1: Generating bedgraph files..."

# 条件1 (Treatment)
macs3 callpeak \
    -t Treatment.Shifted.bam \
    -f BAM \
    -g dm \
    -n Treatment \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --BDG \
    --outdir bdg_Treatment

# 条件2 (Control)
macs3 callpeak \
    -t Control.Shifted.bam \
    -f BAM \
    -g dm \
    -n Control \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --BDG \
    --outdir bdg_Control

# Step 2: 差异分析
echo "Step 2: Differential peak analysis..."

macs3 bdgdiff \
    --t1 bdg_Treatment/Treatment_treat_pileup.bdg.gz \
    --c1 bdg_Treatment/Treatment_control_lambda.bdg.gz \
    --t2 bdg_Control/Control_treat_pileup.bdg.gz \
    --c2 bdg_Control/Control_control_lambda.bdg.gz \
    --gsize 130000000 \
    --l2fc 1.0 \
    --o-prefix diff_Treatment_vs_Control

echo "Differential analysis completed!"
echo "Results: diff_Treatment_vs_Control_*"
```

**输出文件:**
```
diff_Treatment_vs_Control_0.fasta      # 差异区域序列
diff_Treatment_vs_Control_0.bed        # 差异peak BED文件
diff_Treatment_vs_Control_conservative.bed  # 保守差异peaks
```

### 4.2 使用diffBind（R包）

更推荐的差异peak分析方法：

```r
# 安装diffBind
# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")
# BiocManager::install("DiffBind")

library(DiffBind)

# 创建样本表
samples <- read.csv("samples.csv", header=TRUE)
# samples.csv格式:
# SampleID, Condition, Replicate, bamReads, bamControl, Peaks
# EE_rep1, EE, 1, EE_rep1.Shifted.bam, , EE_rep1_peaks.narrowPeak
# EE_rep2, EE, 2, EE_rep2.Shifted.bam, , EE_rep2_peaks.narrowPeak
# ProsIR_rep1, ProsIR, 1, ProsIR_rep1.Shifted.bam, , ProsIR_rep1_peaks.narrowPeak
# ProsIR_rep2, ProsIR, 2, ProsIR_rep2.Shifted.bam, , ProsIR_rep2_peaks.narrowPeak

# 创建DBA对象
dba <- dba(sampleSheet="samples.csv")

# 计算亲和力矩阵
dba <- dba.count(dba)

# 建立对比
dba <- dba.contrast(dba, categories=DBA_CONDITION)
dba <- dba.analyze(dba, method=DBA_DESEQ2)

# 提取差异peaks
diff_peaks <- dba.report(dba, th=0.05)

# 导出结果
write.csv(diff_peaks, "differential_peaks.csv", row.names=FALSE)

# 可视化
dba.plotPCA(dba)
dba.plotHeatmap(dba)
```

---

## 5. 批量处理脚本

### 5.1 批量Peak Calling

处理多个样本的Peak Calling：

```bash
#!/bin/bash
#
# 批量ATAC-seq Peak Calling
#

set -euo pipefail

# 配置参数
BAM_DIR="results/3_aligned_Bowtie2"
OUTPUT_DIR="peaks_all"
GENOME_SIZE="dm"  # 根据物种修改: dm/mm/hs
THREADS=12
PAIRED="true"  # true=双端, false=单端

# 创建输出目录
mkdir -p "${OUTPUT_DIR}"

# 确定BAM文件类型
if [[ "$PAIRED" == true ]]; then
    BAM_PATTERN="*.Shifted.bam"
else
    BAM_PATTERN="*.rmBlacklist.bam"
fi

# 计数器
total=0
success=0
failed=0

# 遍历所有BAM文件
for bam_file in "${BAM_DIR}"/${BAM_PATTERN}; do
    [[ -e "$bam_file" ]] || continue

    total=$((total + 1))

    # 获取样本名
    basename_bam=$(basename "${bam_file}")

    if [[ "$PAIRED" == true ]]; then
        sample_name=$(basename "${bam_file}" .rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.bam)
    else
        sample_name=$(basename "${bam_file}" .rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam)
    fi

    echo "========================================"
    echo "Processing ${total}: ${sample_name}"
    echo "========================================"

    # 检查BAM文件索引
    if [[ ! -f "${bam_file}.bai" ]]; then
        echo "[WARN] BAM索引不存在，正在创建..."
        samtools index "${bam_file}"
    fi

    # 创建样本输出目录
    sample_out_dir="${OUTPUT_DIR}/${sample_name}"
    mkdir -p "${sample_out_dir}"

    # 运行MACS3
    echo "Running MACS3..."
    if macs3 callpeak \
        -t "${bam_file}" \
        -f BAM \
        -g "${GENOME_SIZE}" \
        -n "${sample_name}" \
        --keep-dup all \
        --nomodel \
        --shift -100 \
        --extsize 200 \
        --qvalue 0.05 \
        --outdir "${sample_out_dir}" \
        --call-summits; then
        echo "[✓] Success: ${sample_name}"
        success=$((success + 1))
    else
        echo "[✗] Failed: ${sample_name}"
        failed=$((failed + 1))
    fi

    echo ""
done

# 汇总统计
echo "========================================"
echo "Peak Calling Batch Summary"
echo "========================================"
echo "Total samples:  ${total}"
echo "Successful:     ${success}"
echo "Failed:         ${failed}"
echo "Output directory: ${OUTPUT_DIR}"
echo "========================================"

# 生成汇总报告
if [[ $success -gt 0 ]]; then
    echo ""
    echo "Generating peak statistics..."

    # 统计每个样本的peak数量
    echo -e "Sample\tPeak_Count\tSummit_Count" > "${OUTPUT_DIR}/peak_statistics.txt"

    for peak_dir in "${OUTPUT_DIR}"/*/; do
        [[ -d "$peak_dir" ]] || continue

        sample=$(basename "${peak_dir}")
        narrow_peak="${peak_dir}/${sample}_peaks.narrowPeak"
        summit_bed="${peak_dir}/${sample}_summits.bed"

        if [[ -f "$narrow_peak" ]]; then
            peak_count=$(wc -l < "$narrow_peak")
        else
            peak_count=0
        fi

        if [[ -f "$summit_bed" ]]; then
            summit_count=$(wc -l < "$summit_bed")
        else
            summit_count=0
        fi

        echo -e "${sample}\t${peak_count}\t${summit_count}" >> "${OUTPUT_DIR}/peak_statistics.txt"
    done

    echo "Statistics saved to: ${OUTPUT_DIR}/peak_statistics.txt"
fi
```

**使用方法:**
```bash
# 修改脚本中的配置参数
# BAM_DIR: BAM文件目录
# GENOME_SIZE: 基因组大小 (dm/mm/hs)
# PAIRED: 是否为双端数据

# 运行脚本
chmod +x batch_peakcalling.sh
./batch_peakcalling.sh
```

### 5.2 自动化完整脚本（从BAM到Peak）

```bash
#!/bin/bash
#
# 完整ATAC-seq分析流程: 从BAM到Peak
#

set -euo pipefail

# 配置
BAM_DIR=$1
GENOME=${2:-"dm"}  # 默认果蝇
OUTPUT_DIR="peaks_$(date +%Y%m%d)"
THREADS=12

# 基因组大小映射
declare -A GENOME_SIZES=(
    ["dm"]=130000000    # 果蝇 dm6
    ["mm"]=2652783500   # 小鼠 mm10
    ["hs"]=2913022398   # 人类 hg38
)

# 验证基因组参数
if [[ -z "${GENOME_SIZES[$GENOME]}" ]]; then
    echo "错误: 不支持的基因组 '$GENOME'"
    echo "支持的基因组: dm, mm, hs"
    exit 1
fi

echo "ATAC-seq Peak Calling Pipeline"
echo "================================"
echo "BAM目录: ${BAM_DIR}"
echo "基因组: ${GENOME}"
echo "输出目录: ${OUTPUT_DIR}"
echo "线程数: ${THREADS}"
echo ""

# 创建输出目录
mkdir -p "${OUTPUT_DIR}"

# 处理所有BAM文件
count=0
for bam_file in "${BAM_DIR}"/*.Shifted.bam "${BAM_DIR}"/*.rmBlacklist.bam; do
    [[ -f "$bam_file" ]] || continue

    count=$((count + 1))
    basename_bam=$(basename "${bam_file}")
    sample_name=$(basename "${bam_file}" .bam)

    # 去掉后缀
    sample_name=${sample_name%.rmChrM.rmDup.rmMulti.sorted.rmBlacklist}
    sample_name=${sample_name%.Shifted}

    echo "[$count] Processing: ${sample_name}"

    # 创建样本目录
    sample_dir="${OUTPUT_DIR}/${sample_name}"
    mkdir -p "${sample_dir}"

    # 建立索引（如果需要）
    if [[ ! -f "${bam_file}.bai" ]]; then
        echo "  - 建立BAM索引..."
        samtools index "${bam_file}" -@ "${THREADS}"
    fi

    # 统计reads数
    echo "  - 统计reads数..."
    total_reads=$(samtools view -c "${bam_file}")
    echo "    总reads数: ${total_reads}"

    # Peak Calling
    echo "  - 运行MACS3..."
    macs3 callpeak \
        -t "${bam_file}" \
        -f BAM \
        -g "${GENOME}" \
        -n "${sample_name}" \
        --keep-dup all \
        --nomodel \
        --shift -100 \
        --extsize 200 \
        --qvalue 0.05 \
        --outdir "${sample_dir}" \
        --call-summits 2>&1 | tee "${sample_dir}/macs3.log"

    # 统计peak数
    if [[ -f "${sample_dir}/${sample_name}_peaks.narrowPeak" ]]; then
        peak_count=$(wc -l < "${sample_dir}/${sample_name}_peaks.narrowPeak")
        echo "  ✓ Peak数量: ${peak_count}"
    else
        echo "  ✗ Peak calling失败"
    fi

    echo ""
done

echo "================================"
echo "分析完成!"
echo "结果保存在: ${OUTPUT_DIR}"
```

**使用方法:**
```bash
./complete_peakcalling.sh results/3_aligned_Bowtie2 dm
```

---

## 6. 参数优化指南

### 6.1 基因组大小参数

`--gsize` 参数非常重要，影响峰值检测的灵敏度：

| 物种 | 基因组版本 | 基因组大小 | MACS3参数 |
|-----|-----------|-----------|-----------|
| 果蝇 | dm6 | 1.3×10⁸ | `--gsize 1.3e8` 或 `-g dm` |
| 小鼠 | mm10/mm39 | 2.65×10⁹ | `--gsize 2.65e9` 或 `-g mm` |
| 人类 | hg38 | 2.91×10⁹ | `--gsize 2.91e9` 或 `-g hs` |
| 斑马鱼 | danRer11 | 1.4×10⁹ | `--gsize 1.4e9` |
| 拟南芥 | TAIR10 | 1.2×10⁸ | `--gsize 1.2e8` |

**自定义基因组大小:**
```bash
# 方法1: 直接使用数字
macs3 callpeak ... --gsize 130000000

# 方法2: 使用科学计数法
macs3 callpeak ... --gsize 1.3e8

# 方法3: 使用预定义缩写
macs3 callpeak ... -g dm
```

### 6.2 Fragment Size参数

ATAC-seq的fragment size分布影响参数选择：

**检查fragment size分布:**
```bash
# 使用deepTools分析（双端数据）
bamPEFragmentSize \
    -b Sample.Shifted.bam \
    --histogram fragment_size.png \
    --samplesLabel Sample \
    --plotTitle "Fragment Size Distribution"

# 读取主要fragment size
# 通常: <100bp (NFR), ~180bp (mononucleosome), ~360bp (dinucleosome)
```

**参数调整:**

| Fragment Size主要分布 | --extsize | --shift |
|---------------------|-----------|---------|
| <100bp (NFR为主) | 150 | -75 |
| ~200bp (mono为主) | 200 | -100 |
| 混合分布 | 200 | -100 (推荐) |

### 6.3 q-value阈值

控制假阳性率：

| q-value | 严格度 | Peak数量 | 适用场景 |
|---------|--------|---------|---------|
| 0.01 | 非常严格 | 较少 | 高质量数据、寻找最强信号 |
| 0.05 | 严格 ✅ | 适中 | **标准分析** |
| 0.1 | 宽松 | 较多 | 探索性分析、寻找弱信号 |

### 6.4 特殊场景参数

#### 场景1: Peak数量太少

```bash
# 降低q-value阈值
macs3 callpeak ... --qvalue 0.1

# 不使用--call-summits（合并相近peaks）
macs3 callpeak ... --qvalue 0.1

# 减小extsize（更灵敏）
macs3 callpeak ... --extsize 150 --shift -75
```

#### 场景2: Peak数量太多

```bash
# 提高q-value阈值
macs3 callpeak ... --qvalue 0.01

# 使用更严格的FDR
macs3 callpeak ... --fold-enrichment 2
```

#### 场景3: 宽开放区域（如enhancers）

```bash
# 使用broad peak模式
macs3 callpeak \
    ... \
    --broad \
    --broad-cutoff 0.1
```

---

## 7. 结果解读与质控

### 7.1 输出文件说明

**主要文件:**

| 文件 | 格式 | 说明 | 用途 |
|-----|------|------|------|
| `*_peaks.narrowPeak` | narrowPeak | **主要peak文件** | 下游分析 |
| `*_summits.bed` | BED | Peak summits | 精确定位 |
| `*_peaks.xls` | Excel | 可读格式 | 快速查看 |
| `*_control_lambda.txt` | TXT | 统计信息 | 质控 |

**narrowPeak格式 (10列):**
```
chr    start    end    name    score    strand    signalValue    pValue    qValue    summit
chr2L  1000    1200   Peak1   500      .        235.4          1.2e-15   3.4e-10  1085
```

**重要列:**
- **1-3**: 染色体坐标（用于基因组浏览器可视化）
- **5**: Peak score（分数越高越显著）
- **7**: 信号强度（可用于筛选）
- **9**: q-value（FDR校正后的p值）
- **10**: Summit位置（相对于起始位置）

### 7.2 Peak质量评估

**基本统计:**
```bash
# 统计peak数量
wc -l Sample_peaks.narrowPeak

# 统计peak宽度分布
awk '{print $3-$2}' Sample_peaks.narrowPeak | sort -n | uniq -c

# 平均peak宽度
awk '{sum+=$3-$2; count++} END {print sum/count}' Sample_peaks.narrowPeak
```

**ATAC-seq健康指标:**
- Peak数量: 5,000 - 50,000（果蝇）
- Peak数量: 20,000 - 100,000（人类/小鼠）
- 平均Peak宽度: 200-400bp
- Peak summits分布: 均匀分布在基因组

**可视化peak分布:**
```python
#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt

# 读取narrowPeak文件
peaks = pd.read_csv('Sample_peaks.narrowPeak',
                    sep='\t',
                    header=None,
                    names=['chr', 'start', 'end', 'name', 'score', 'strand',
                           'signal', 'pval', 'qval', 'summit'])

# 计算peak宽度
peaks['width'] = peaks['end'] - peaks['start']

# 绘制宽度分布
plt.figure(figsize=(10, 6))
plt.hist(peaks['width'], bins=100, edgecolor='black')
plt.xlabel('Peak Width (bp)')
plt.ylabel('Frequency')
plt.title('ATAC-seq Peak Width Distribution')
plt.savefig('peak_width_distribution.png', dpi=300)
print("Plot saved to: peak_width_distribution.png")

# 打印统计
print(f"Total peaks: {len(peaks)}")
print(f"Mean width: {peaks['width'].mean():.2f} bp")
print(f"Median width: {peaks['width'].median():.2f} bp")
print(f"Peak width range: {peaks['width'].min()} - {peaks['width'].max()} bp")
```

### 7.3 基因组注释

**使用ChIPseeker (R):**
```r
# 安装ChIPseeker
# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")
# BiocManager::install("ChIPseeker")
# BiocManager::install("org.Dm.eg.db")  # 根据物种选择

library(ChIPseeker)
library(org.Dm.eg.db)  # 果蝇
# library(org.Mm.eg.db)  # 小鼠
# library(org.Hs.eg.db)  # 人类

# 读取peak文件
peak <- readPeakFile("Sample_peaks.narrowPeak")

# Peak注释
peak_anno <- annotatePeak(peak,
                         TxDb=org.Dm.eg.db,
                         tssRegion=c(-3000, 3000),
                         annoDb="org.Dm.eg.db")

# 查看注释结果
as.data.frame(peak_anno)

# 可视化
plotAnnoBar(peak_anno)
plotDistToTSS(peak_anno)
```

**使用bedtools（命令行）:**
```bash
# 将peaks转换为BED格式
cut -f1-3 Sample_peaks.narrowPeak > Sample_peaks.bed

# 与基因TSS相交
bedtools closest \
    -a Sample_peaks.bed \
    -b genes.bed \
    -d \
    -t first > Sample_peaks_annotated.txt

# 统计启动子区域peaks（TSS ± 2kb）
bedtools intersect \
    -a Sample_peaks.bed \
    -b promoters.bed \
    -u | wc -l
```

### 7.4 信号强度质控

**生成交互信号图:**
```bash
# 使用IGV Tools (需要Java)
# 或者使用pyGenomeTracks

# 方法1: 转换为bigWig（已有）
# 使用流程生成的: Sample.RPKM.bw

# 方法2: 生成bedGraph（用于IGV）
# 从narrowPeak生成
cut -f1-3,7 Sample_peaks.narrowPeak > Sample_peaks_signal.bedGraph

# 转换为bigWig
bedGraphToBigWig Sample_peaks_signal.bedGraph chrom.sizes Sample_peaks_signal.bw
```

**Peak强度分布:**
```python
#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# 读取数据
peaks = pd.read_csv('Sample_peaks.narrowPeak', sep='\t', header=None,
                    names=['chr', 'start', 'end', 'name', 'score', 'strand',
                           'signal', 'pval', 'qval', 'summit'])

# 创建图表
fig, axes = plt.subplots(1, 3, figsize=(15, 5))

# 1. Signal value分布
axes[0].hist(peaks['signal'], bins=50, edgecolor='black', color='blue')
axes[0].set_xlabel('Signal Value')
axes[0].set_ylabel('Frequency')
axes[0].set_title('Signal Value Distribution')

# 2. Q-value分布 (-log10)
axes[1].hist(-np.log10(peaks['qval']), bins=50, edgecolor='black', color='red')
axes[1].set_xlabel('-log10(q-value)')
axes[1].set_ylabel('Frequency')
axes[1].set_title('Q-value Distribution')

# 3. Peak score分布
axes[2].hist(peaks['score'], bins=50, edgecolor='black', color='green')
axes[2].set_xlabel('Peak Score')
axes[2].set_ylabel('Frequency')
axes[2].set_title('Peak Score Distribution')

plt.tight_layout()
plt.savefig('peak_quality_metrics.png', dpi=300)
print("Quality plots saved to: peak_quality_metrics.png")
```

---

## 8. 常见问题解答

### 8.1 安装和运行问题

**Q1: MACS3安装后找不到命令?**
```bash
# 检查PATH
echo $PATH

# 查找macs3安装位置
which macs3

# 如果conda安装，确保环境已激活
conda activate atacseq
which macs3
```

**Q2: 运行时提示"Cannot access bam file"?**
```bash
# 原因: BAM文件路径错误或未排序

# 解决1: 使用绝对路径
macs3 callpeak -t /full/path/to/Sample.bam ...

# 解决2: 检查BAM是否排序
samtools view -H Sample.bam | grep SO:coordinate
# 如果没有，排序:
samtools sort -o Sample.sorted.bam Sample.bam
```

**Q3: "chr name mismatch"错误?**
```bash
# 原因: 染色体命名不一致 (chr1 vs 1)

# 检查BAM文件染色体命名
samtools view -H Sample.bam | grep @SQ

# 检查基因组大小文件
# 解决: 统一命名格式
# 使用samtools修改
```

### 8.2 Peak Calling问题

**Q4: Peak数量为0或很少?**

**可能原因和解决:**

1. **测序深度不足**
   ```bash
   # 检查reads数
   samtools view -c Sample.Shifted.bam
   # 建议: >20M unique reads (人类/小鼠), >5M (果蝇)
   ```

2. **比对质量差**
   ```bash
   # 检查比对率
   samtools flagstat Sample.Shifted.bam
   # 建议: >80% uniquely mapped
   ```

3. **参数太严格**
   ```bash
   # 降低q-value
   macs3 callpeak ... --qvalue 0.1

   # 或放宽fold-enrichment
   macs3 callpeak ... --fold-enrichment 1
   ```

4. **对照不合适**
   ```bash
   # 如果对照比实验信号强，尝试不使用对照
   macs3 callpeak -t Sample.bam ...
   ```

**Q5: Peak数量太多(>100k)?**

```bash
# 提高阈值
macs3 callpeak ... --qvalue 0.01

# 或添加fold-enrichment过滤
macs3 callpeak ... --fold-enrichment 2

# 后续过滤
awk '$7 > 100' Sample_peaks.narrowPeak > Sample_peaks_filtered.narrowPeak
```

**Q6: Peak太宽或太窄?**

```bash
# 调整extsize
# Peak太宽: 减小extsize
macs3 callpeak ... --extsize 150

# Peak太窄: 增加extsize
macs3 callpeak ... --extsize 250
```

### 8.3 ATAC-seq特有问题

**Q7: ATAC-seq是否需要对照?**

**答案: 视情况而定**

- **有对照** (Input DNA): 更准确，推荐
- **无对照**: 使用`--nolambda`，也可以接受
- **假对照**: 不如无对照

```bash
# 无对照分析
macs3 callpeak \
    -t Sample.bam \
    --nolambda \
    ... # 其他参数
```

**Q8: 为什么使用`--shift -100`?**

**解释:**
- ATAC-seq的Tn5酶在开放区域两端切割
- 切割位点在开放区域边缘，不是中心
- 负shift将peak中心对齐到真正的开放区域
- -100配合extsize=200适用于大多数情况

**验证方法:**
```bash
# 检查peak与TSS的分布
# 正确的shift应该使peak富集在TSS周围
```

**Q9: 如何选择broad vs narrow模式?**

**ATAC-seq通常用narrow模式:**
```bash
# 标准ATAC-seq
macs3 callpeak ... # 默认narrow模式

# 寻找增强子等宽区域（特殊情况）
macs3 callpeak ... --broad --broad-cutoff 0.1
```

### 8.4 下游分析问题

**Q10: 如何比较两个样本的peaks?**

```bash
# 使用bedtools intersect
# 找共同peaks
bedtools intersect \
    -a Sample1_peaks.narrowPeak \
    -b Sample2_peaks.narrowPeak \
    -u > common_peaks.bed

# 找Sample1特有peaks
bedtools intersect \
    -a Sample1_peaks.narrowPeak \
    -b Sample2_peaks.narrowPeak \
    -v > Sample1_unique_peaks.bed
```

**Q11: 如何根据peak数量筛选?**

```bash
# 筛选高信号peaks (signal > 100)
awk '$7 > 100' Sample_peaks.narrowPeak > Sample_peaks_high_signal.narrowPeak

# 筛选高质量peaks (q-value < 1e-10)
awk '$9 < 1e-10' Sample_peaks.narrowPeak > Sample_peaks_high_confidence.narrowPeak
```

**Q12: 如何整合生物学重复?**

**方法1: 合并BAM再call peaks**
```bash
# 合并重复的BAM文件
samtools merge Sample_merged.bam \
    Sample_rep1.Shifted.bam \
    Sample_rep2.Shifted.bam

# 对合并的BAM call peaks
macs3 callpeak -t Sample_merged.bam ...
```

**方法2: IDR分析（推荐）**
```python
# 使用IDR (Irreproducible Discovery Rate)
# https://github.com/nboley/idr

# Step 1: 分别对每个重复call peaks
macs3 callpeak -t rep1.bam -n rep1 ...
macs3 callpeak -t rep2.bam -n rep2 ...

# Step 2: 运行IDR
idr --samples rep1_peaks.narrowPeak rep2_peaks.narrowPeak \
    --output-file idr_peaks.txt \
    --plot \
    --log-output-file idr.log
```

---

## 附录

### A. 完整示例脚本

```bash
#!/bin/bash
#
# 完整ATAC-seq Peak Calling示例
# 包含质控、Peak calling、结果统计
#

set -euo pipefail

# ===== 配置参数 =====
SAMPLE_NAME=$1
BAM_FILE=$2
GENOME="dm"  # 修改为你的基因组: dm/mm/hs
OUTPUT_DIR="peak_results"
THREADS=12

# ===== 基因组大小 =====
declare -A GENOME_MAP=(["dm"]="dm" ["mm"]="mm" ["hs"]="hs")
GENOME_PARAM="${GENOME_MAP[$GENOME]}"

# ===== 创建输出目录 =====
SAMPLE_DIR="${OUTPUT_DIR}/${SAMPLE_NAME}"
mkdir -p "${SAMPLE_DIR}"

echo "=========================================="
echo "ATAC-seq Peak Calling: ${SAMPLE_NAME}"
echo "=========================================="
echo "BAM file: ${BAM_FILE}"
echo "Genome: ${GENOME}"
echo "Output: ${SAMPLE_DIR}"
echo ""

# ===== 1. 质控检查 =====
echo "[Step 1] Quality Control..."

# 检查BAM文件
if [[ ! -f "$BAM_FILE" ]]; then
    echo "错误: BAM文件不存在"
    exit 1
fi

# 检查索引
if [[ ! -f "${BAM_FILE}.bai" ]]; then
    echo "  - 建立BAM索引..."
    samtools index "${BAM_FILE}" -@ "${THREADS}"
fi

# 统计reads
total_reads=$(samtools view -c "${BAM_FILE}")
mapped_reads=$(samtools view -F 4 -c "${BAM_FILE}")
proper_paired=$(samtools view -f 2 -c "${BAM_FILE}")

echo "  总reads数: ${total_reads}"
echo "  比对reads: ${mapped_reads} ($((mapped_reads*100/total_reads))%)"
if [[ $total_reads -gt 0 ]]; then
    echo "  正确配对: ${proper_paired} ($((proper_paired*100/total_reads))%)"
fi

# ===== 2. Peak Calling =====
echo ""
echo "[Step 2] Peak Calling with MACS3..."

macs3 callpeak \
    -t "${BAM_FILE}" \
    -f BAM \
    -g "${GENOME_PARAM}" \
    -n "${SAMPLE_NAME}" \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --qvalue 0.05 \
    --outdir "${SAMPLE_DIR}" \
    --call-summits 2>&1 | tee "${SAMPLE_DIR}/macs3.log"

# ===== 3. 结果统计 =====
echo ""
echo "[Step 3] Peak Statistics..."

NARROW_PEAK="${SAMPLE_DIR}/${SAMPLE_NAME}_peaks.narrowPeak"
SUMMIT_BED="${SAMPLE_DIR}/${SAMPLE_NAME}_summits.bed"

if [[ -f "$NARROW_PEAK" ]]; then
    peak_count=$(wc -l < "$NARROW_PEAK")
    echo "  ✓ Peak数量: ${peak_count}"

    # Peak宽度统计
    avg_width=$(awk '{sum+=$3-$2; count++} END {printf "%.2f", sum/count}' "$NARROW_PEAK")
    median_width=$(awk '{print $3-$2}' "$NARROW_PEAK" | sort -n | awk '{a[NR]=$1} END {if(NR%2==1) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2}')
    echo "  平均Peak宽度: ${avg_width} bp"
    echo "  中位数Peak宽度: ${median_width} bp"

    # 信号强度统计
    avg_signal=$(awk '{sum+=$7; count++} END {printf "%.2f", sum/count}' "$NARROW_PEAK")
    max_signal=$(awk '{print $7}' "$NARROW_PEAK" | sort -n | tail -1)
    echo "  平均信号强度: ${avg_signal}"
    echo "  最大信号强度: ${max_signal}"

    # Q-value统计
    median_qval=$(awk '{print $9}' "$NARROW_PEAK" | sort -n | awk '{a[NR]=$1} END {if(NR%2==1) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2}')
    echo "  中位数q-value: ${median_qval}"
else
    echo "  ✗ Peak文件未生成"
fi

if [[ -f "$SUMMIT_BED" ]]; then
    summit_count=$(wc -l < "$SUMMIT_BED")
    echo "  ✓ Summit数量: ${summit_count}"
fi

# ===== 4. 生成可视化 =====
echo ""
echo "[Step 4] Generating plots..."

if [[ -f "$NARROW_PEAK" ]]; then
    # 生成peak宽度分布图（需要Python）
    cat > "${SAMPLE_DIR}/plot_peak_width.py" << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt

peaks = pd.read_csv('${NARROW_PEAK}', sep='\t', header=None,
                    names=['chr', 'start', 'end', 'name', 'score', 'strand',
                           'signal', 'pval', 'qval', 'summit'])

peaks['width'] = peaks['end'] - peaks['start']

fig, axes = plt.subplots(2, 2, figsize=(12, 10))

# Peak宽度分布
axes[0,0].hist(peaks['width'], bins=50, edgecolor='black')
axes[0,0].set_xlabel('Peak Width (bp)')
axes[0,0].set_ylabel('Frequency')
axes[0,0].set_title(f'Peak Width Distribution\nMean: {peaks["width"].mean():.1f} bp')

# 信号强度分布
axes[0,1].hist(peaks['signal'], bins=50, edgecolor='black', color='orange')
axes[0,1].set_xlabel('Signal Value')
axes[0,1].set_ylabel('Frequency')
axes[0,1].set_title('Signal Distribution')

# Q-value分布
axes[1,0].hist(peaks['qval'], bins=50, edgecolor='black', color='red')
axes[1,0].set_xlabel('Q-value')
axes[1,0].set_ylabel('Frequency')
axes[1,0].set_title('Q-value Distribution')
axes[1,0].set_xscale('log')

# Peak score分布
axes[1,1].hist(peaks['score'], bins=50, edgecolor='black', color='green')
axes[1,1].set_xlabel('Peak Score')
axes[1,1].set_ylabel('Frequency')
axes[1,1].set_title('Peak Score Distribution')

plt.tight_layout()
plt.savefig('${SAMPLE_DIR}/peak_statistics.png', dpi=300)
print(f"Plot saved to: ${SAMPLE_DIR}/peak_statistics.png")
EOF

    python3 "${SAMPLE_DIR}/plot_peak_width.py" 2>/dev/null || \
        echo "  ⚠ Python可视化跳过（需要pandas/matplotlib）"
fi

# ===== 5. 生成总结报告 =====
echo ""
echo "[Step 5] Generating summary..."

cat > "${SAMPLE_DIR}/peak_calling_summary.txt" << EOF
========================================
ATAC-seq Peak Calling Summary
========================================
Sample: ${SAMPLE_NAME}
Date: $(date)
BAM file: ${BAM_FILE}
Genome: ${GENOME}

----------------------------------------
Input Statistics
----------------------------------------
Total reads: ${total_reads}
Mapped reads: ${mapped_reads} ($((mapped_reads*100/total_reads))%)

----------------------------------------
Peak Calling Results
----------------------------------------
Peak count: ${peak_count:-"N/A"}
Summit count: ${summit_count:-"N/A"}
Average peak width: ${avg_width:-"N/A"} bp
Median peak width: ${median_width:-"N/A"} bp
Average signal: ${avg_signal:-"N/A"}
Median q-value: ${median_qval:-"N/A"}

----------------------------------------
Output Files
----------------------------------------
- ${SAMPLE_NAME}_peaks.narrowPeak
- ${SAMPLE_NAME}_summits.bed
- ${SAMPLE_NAME}_peaks.xls
- peak_statistics.png
- macs3.log

========================================
EOF

cat "${SAMPLE_DIR}/peak_calling_summary.txt"

echo ""
echo "=========================================="
echo "✓ Peak Calling完成!"
echo "=========================================="
echo "结果目录: ${SAMPLE_DIR}"
echo "主要文件:"
echo "  - ${NARROW_PEAK}"
echo "  - ${SUMMIT_BED}"
echo "  - ${SAMPLE_DIR}/peak_calling_summary.txt"
echo "=========================================="
```

**使用方法:**
```bash
chmod +x complete_peak_calling.sh

# 双端数据（果蝇）
./complete_peak_calling.sh \
    EE_rep2 \
    results/3_aligned_Bowtie2/EE-rep2.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.bam

# 单端数据（小鼠）
GENOME=mm ./complete_peak_calling.sh \
    Mouse_sample \
    results/3_aligned_Bowtie2/Mouse.rmBlacklist.bam
```

### B. 参考资源

**MACS3文档:**
- [MACS3 GitHub](https://github.com/macs3-project/MACS)
- [MACS3 Manual](https://macs3-project.github.io/MACS/)

**ATAC-seq Peak Calling:**
- ENCODE ATAC-seq Guidelines
- [ATACseq Data Analysis Best Practices](https://www.encodeproject.org/atac-seq/)

**Peak质量控制:**
- [ChIPQC](https://bioconductor.org/packages/ChIPQC/)
- [ChIPSeeker](https://bioconductor.org/packages/ChIPseeker/)

---

**文档版本:** 1.0
**最后更新:** 2026-05-08
**适用于:** MACS3 ≥ 2.2.0, ATACseq_modular.sh ≥ 1.0
