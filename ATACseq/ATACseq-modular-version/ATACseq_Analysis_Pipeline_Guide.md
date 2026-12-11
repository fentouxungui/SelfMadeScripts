# ATAC-seq 分析流程完整指南

## 目录

- [1. 流程概述](#1-流程概述)
- [2. ATAC-seq原理简介](#2-atac-seq原理简介)
- [3. 分析步骤详解](#3-分析步骤详解)
- [4. 快速开始](#4-快速开始)
- [5. 参数说明](#5-参数说明)
- [6. 使用示例](#6-使用示例)
- [7. 输出文件说明](#7-输出文件说明)
- [8. 常见问题解答](#8-常见问题解答)
- [9. 最佳实践](#9-最佳实践)

---

## 1. 流程概述

### 1.1 脚本特点

本ATAC-seq分析流程是一个**模块化、自动化、高质量**的测序数据分析管道，具有以下特点：

- ✅ **模块化设计**: 代码分离为通用库和功能库，易于维护和扩展
- ✅ **完整错误处理**: 严格的错误检查机制，确保分析可靠性
- ✅ **智能日志系统**: 分级日志记录，便于问题追踪
- ✅ **双端/单端支持**: 自动适配PE和SE测序数据
- ✅ **ATAC-seq优化**: 保留生物学信号（默认不去除PCR重复）
- ✅ **质量控制全面**: 多层次QC，包括FastQC、MultiQC等
- ✅ **可追溯性**: 记录所有工具版本和参数设置
- ✅ **用户友好**: 交互模式、测试模式、详细帮助文档

### 1.2 支持的数据类型

| 数据类型 | 支持情况 | 说明 |
|---------|---------|------|
| 双端测序 (PE) | ✅ 完全支持 | 推荐使用，Read shifting仅支持PE |
| 单端测序 (SE) | ✅ 支持 | 自动跳过Read shifting步骤 |
| 不同物种 | ✅ 支持 | 通过自定义索引和注释文件 |

### 1.3 系统要求

**硬件要求:**
- CPU: 建议8核以上
- 内存: 建议32GB以上
- 磁盘: 根据数据量，建议100GB以上可用空间

**软件依赖:**
```bash
# 核心工具
fastqc >= 0.11.9
cutadapt >= 3.0
bowtie2 >= 2.4.0
samtools >= 1.10
picard >= 2.20
bedtools >= 2.29.0

# 分析工具
deepTools >= 3.5.0  # 用于BigWig生成和QC
multiqc >= 1.10     # 用于汇总报告

# 建议通过conda或bioconda安装
```

---

## 2. ATAC-seq原理简介

### 2.1 什么是ATAC-seq?

**ATAC-seq** (Assay for Transposase-Accessible Chromatin) 是一种用于研究染色质开放性的高通量测序技术。

**基本原理:**
1. 使用Tn5转座酶插入开放染色质区域
2. Tn5同时切断DNA并添加测序接头
3. 通过高通量测序识别开放染色质区域
4. 分析结果可用于确定调控元件位置（启动子、增强子等）

### 2.2 ATAC-seq数据分析的关键点

**为什么不去除PCR重复?**

与传统ChIP-seq不同，**ATAC-seq的PCR重复可能反映真实的生物学信号**：

- **Tn5插入偏好性**: Tn5转座酶对某些序列有偏好，导致这些区域更容易被捕获
- **真实信号**: 高重复度可能对应真正的开放染色质区域
- **国际共识**: ENCODE和NIH推荐**不去除PCR重复**用于ATAC-seq

**Read Shifting (Tn5偏移校正):**

- Tn5酶结合时会在DNA上留下印记
- 双端测序需要校正: +链向右移4bp，-链向左移5bp
- **仅适用于双端测序数据**
- 使用`alignmentSieve`工具实现

---

## 3. 分析步骤详解

本流程包含11个主要分析步骤：

### Step 1: FASTQ质量控制 (FastQC)

**目的:** 评估原始测序质量

**输入:** 原始FASTQ文件
**输出:** FastQC报告（HTML + ZIP）

**检查指标:**
- Per base sequence quality
- Per sequence quality scores
- Adapter content
- GC content

### Step 2: 去除接头序列 (Cutadapt)

**目的:** 去除测序接头和低质量序列

**参数:**
- Nextera转座酶接头（ATAC-seq标准）
- 最小读长: 25bp（可配置）
- 自动去除3'端低质量碱基

### Step 3: 序列比对 (Bowtie2)

**目的:** 将reads比对到参考基因组

**特点:**
- 敏感模式: `-very-sensitive`
- 自动检测双端/单端数据
- 输出排序后的BAM文件

### Step 4: 去除线粒体reads

**目的:** 过滤线粒体基因组reads（ATAC-seq中高丰度）

**为什么重要?**
- 线粒体DNA在ATAC-seq中占比较高（可达50%）
- 不代表核内染色质开放性
- 需要去除以避免干扰分析

**输出统计:**
- 原始reads数
- 线粒体reads数及比例
- 过滤后reads数

### Step 5: 去除PCR重复

**⚠️ 重要: 默认不执行!**

**原因:** 见2.2节说明

**可选参数:**
```bash
-r true  # 启用PCR重复去除（不推荐用于ATAC-seq）
```

**如果启用:**
- 使用Picard MarkDuplicates
- 保留单例reads

### Step 6: 过滤多重比对reads

**目的:** 去除低质量比对和多重定位reads

**过滤标准:**
- MAPQ ≥ 20（默认，可配置）
- 仅保留唯一比对的reads

**MAPQ阈值说明:**
- 20: 平衡选择（推荐）
- 30: 严格过滤（可能丢失有用信号）
- 10: 宽松过滤（保留更多reads）

### Step 7: 去除黑名单区域

**目的:** 过除ENCODE定义的假阳性区域

**黑名单区域包括:**
- 高度重复序列
- 比对伪影区域
- 已知的假阳性峰

### Step 8: 生成质量控制图表

**目的:** 评估样本间相关性和比对质量

**生成的图表:**
- **Fragment size分布** (仅双端数据)
  - 核小体周期性分析
  - 片段大小分布直方图
- **PCA图** (≥2个样本)
  - 样本间主成分分析
  - 检测批次效应
- **相关性分析** (≥3个样本)
  - Pearson/Spearman相关性
  - Scatter plot和Heatmap

**单样本特殊处理:**
- 自动跳过PCA分析（需要≥2个样本）
- 自动跳过相关性分析（需要≥3个样本）

### Step 9: Read Shifting (alignmentSieve)

**目的:** Tn5插入位点校正

**⚠️ 重要: 仅适用于双端数据!**

**校正规则:**
- +链 reads: 向右移4bp
- -链 reads: 向左移5bp

**输出统计:**
- 输入reads数
- 输出reads数
- 过滤reads数及百分比
- 统计文件: `alignmentSieve_filtering_stats.txt`

**单端数据行为:**
- 自动跳过此步骤
- 显示警告信息
- 继续使用未shifted的BAM文件

### Step 10: 生成BigWig文件

**目的:** 生成可视化信号文件

**归一化方法:**
- **RPKM**: Reads Per Kilobase per Million
- **BPM**: Bin Per Million

**双端数据特点:**
- 使用`--extendReads`参数
- 基于Read Shifting后的BAM文件
- 准确反映Tn5插入位点

**单端数据特点:**
- 使用原始BAM文件
- 不使用`--extendReads`

### Step 11: 生成MultiQC报告

**目的:** 汇总所有质量控制结果

**包含内容:**
- FastQC报告
- Cutadapt统计
- Bowtie2比对率
- Samtools统计
- deepTools统计

**输出:** `multiqc_report.html` - 一键查看所有QC指标

---

## 4. 快速开始

### 4.1 最简单的使用方法

**前提条件:**
1. 已激活conda环境（包含所有依赖工具）
2. FASTQ文件已组织成标准目录结构
3. 已准备好参考基因组索引

**运行命令:**

```bash
# 双端测序数据（果蝇dm6，使用默认参数）
./ATACseq_modular.sh -p true -f /path/to/fastq

# 单端测序数据
./ATACseq_modular.sh -p false -f /path/to/fastq
```

### 4.2 目录结构要求

**输入FASTQ目录结构:**

```
fastq/
├── Sample1/
│   ├── Sample1_R1_001.fastq.gz
│   └── Sample1_R2_001.fastq.gz  (双端)
├── Sample2/
│   ├── Sample2_R1_001.fastq.gz
│   └── Sample2_R2_001.fastq.gz
└── ...
```

或者单端数据:
```
fastq/
├── Sample1/
│   └── Sample1_R1_001.fastq.gz
├── Sample2/
│   └── Sample2_R1_001.fastq.gz
└── ...
```

**自动生成的元数据文件:**

脚本会自动创建`sample_fastq_meta.txt`:
```
SampleName	R1	R2
Sample1	/path/to/Sample1/Sample1_R1_001.fastq.gz	/path/to/Sample1/Sample1_R2_001.fastq.gz
Sample2	/path/to/Sample2/Sample2_R1_001.fastq.gz	/path/to/Sample2/Sample2_R2_001.fastq.gz
```

### 4.3 测试模式

在运行完整分析前，强烈建议使用测试模式验证设置:

```bash
# 测试模式（每个样本提取100,000行）
./ATACseq_modular.sh -p true -f /path/to/fastq -t true
```

**测试模式特点:**
- 快速验证流程设置（通常2-3分钟）
- 检查所有工具是否正常工作
- 验证参数配置是否正确
- 不影响原始数据

---

## 5. 参数说明

### 5.1 必需参数

虽然所有参数都有默认值，但**强烈建议明确指定**以下参数：

| 参数 | 说明 | 示例 | 默认值 |
|-----|------|------|--------|
| `-p` | 是否为双端数据 | `true` / `false` | `false` |
| `-f` | FASTQ文件目录 | `/data/fastq` | `fastq` |

### 5.2 可选参数

#### 5.2.1 基本参数

| 参数 | 说明 | 默认值 | 推荐设置 |
|-----|------|--------|---------|
| `-j` | 线程数 | `24` | 根据CPU核心数调整 |
| `-o` | 输出目录 | `results` | 任意路径 |
| `-m` | 最小读长 | `25` | `25-35` |

#### 5.2.2 参考基因组相关

| 参数 | 说明 | 示例 |
|-----|------|------|
| `-i` | bowtie2索引前缀 | `/data/index/bowtie2/mm10/mm10` |
| `-g` | 基因注释BED文件 | `/data/annotation/mm10.refGene.bed` |
| `-b` | 黑名单区域BED文件 | `/data/blacklist/mm10.blacklist.bed` |

**不同物种的默认配置:**

```bash
# 果蝇 (dm6) - 脚本默认
-i /home/xilab/reference/bowtie2_index/drosophlia/ucsc-dm6/dm6
-g /home/xilab/reference/Genome/Drosophlia/UCSC/dm6/dm6.refGene.bed
-b /data0/reference/encode-atac-seq-pipeline/dm6/dm6-blacklist.v2.bed

# 小鼠 (mm10)
-i /data0/reference/bowtie2_index/mm10/mm10
-g /data0/reference/UCSC/mm10/mm10.knownGene.bed
-b /data0/reference/encode-atac-seq-pipeline/mm10/mm10.blacklist.bed

# 人类 (hg38)
-i /data0/reference/bowtie2_index/hg38/hg38
-g /data0/reference/UCSC/hg38/hg38.knownGene.bed
-b /data0/reference/encode-atac-seq-pipeline/hg38/hg38.blacklist.bed
```

#### 5.2.3 高级过滤参数

| 参数 | 说明 | 默认值 | 说明 |
|-----|------|--------|------|
| `-r` | 去除PCR重复 | `false` | ⚠️ ATAC-seq推荐保持false |
| `-q` | MAPQ质量阈值 | `20` | 20=平衡, 30=严格 |
| `-fm` | 过滤多重比对reads | `true` | 推荐保持true |

**MAPQ阈值选择指南:**

| 阈值 | 过滤严格度 | 适用场景 | 保留reads比例 |
|-----|-----------|---------|-------------|
| 10 | 宽松 | 初步探索、样本量少 | ~95% |
| 20 | 平衡 ✅ | **标准分析** | ~85-90% |
| 30 | 严格 | 高质量数据、精确定位 | ~70-80% |

#### 5.2.4 运行模式参数

| 参数 | 说明 | 使用场景 |
|-----|------|---------|
| `-t` | 测试模式 | 验证流程设置，快速测试 |
| `--interactive` | 交互模式 | 删除旧目录前询问确认 |
| `--debug` | 调试模式 | 问题排查，详细日志 |

### 5.3 环境变量

| 变量 | 说明 | 可选值 | 默认值 |
|-----|------|--------|--------|
| `LOG_LEVEL` | 日志级别 | `0`=DEBUG, `1`=INFO, `2`=WARN, `3`=ERROR | `1` |

**使用示例:**

```bash
# 设置为DEBUG级别查看详细信息
LOG_LEVEL=0 ./ATACseq_modular.sh -p true

# 设置为WARN级别只显示警告和错误
LOG_LEVEL=2 ./ATACseq_modular.sh -p true
```

---

## 6. 使用示例

### 6.1 基础示例

#### 示例1: 果蝇双端ATAC-seq（标准分析）

```bash
./ATACseq_modular.sh \
    -p true \
    -f /data1/data_backup/GuoXingTing/ATACseq/2021.10.14_ATACseq_PE_Fly-Gut-EE-ProsIR \
    -j 24
```

**预期运行时间:** 根据数据量，通常1-4小时

#### 示例2: 小鼠单端ATAC-seq

```bash
./ATACseq_modular.sh \
    -p false \
    -f /data/fastq/mouse_atac \
    -i /data/index/mm10/mm10 \
    -g /data/annotation/mm10.refGene.bed \
    -b /data/blacklist/mm10.blacklist.bed \
    -j 32
```

### 6.2 高级示例

#### 示例3: 自定义MAPQ阈值和交互模式

```bash
./ATACseq_modular.sh \
    -p true \
    -f /data/fastq \
    -q 30 \
    -j 32 \
    --interactive
```

**特点:**
- 更严格的MAPQ过滤（≥30）
- 删除旧结果前询问用户

#### 示例4: 严格PCR重复去除（特殊情况）

```bash
./ATACseq_modular.sh \
    -p true \
    -f /data/fastq \
    -r true \
    -q 20
```

**⚠️ 注意:** 仅在特殊情况下使用（如比较不同处理方法）

#### 示例5: 测试模式 + 调试模式

```bash
# 快速验证设置
./ATACseq_modular.sh \
    -p true \
    -f /data/fastq \
    -t true \
    --debug
```

### 6.3 特殊场景示例

#### 示例6: 人类ATAC-seq（完整参数）

```bash
./ATACseq_modular.sh \
    -p true \
    -f /data/projectX/fastq \
    -o /data/projectX/results \
    -i /data/reference/bowtie2_index/hg38/hg38 \
    -g /data/reference/annotation/hg38.refGene.bed \
    -b /data/reference/blacklist/hg38.blacklist.bed \
    -m 30 \
    -q 20 \
    -j 48 \
    --interactive
```

#### 示例7: 批量分析脚本

```bash
#!/bin/bash
# 批量分析多个项目

PROJECTS=(
    "project1:/data/fastq/proj1"
    "project2:/data/fastq/proj2"
    "project3:/data/fastq/proj3"
)

for project in "${PROJECTS[@]}"; do
    IFS=: read -r name fastq_dir <<< "$project"
    echo "Processing $name..."

    ./ATACseq_modular.sh \
        -p true \
        -f "$fastq_dir" \
        -o "results/$name" \
        -j 24 \
        --interactive

    echo "$name completed!"
done
```

---

## 7. 输出文件说明

### 7.1 目录结构

```
results/
├── 1_initial_qc/              # Step 1: FastQC结果
├── 2_trimmed_output/          # Step 2: Cutadapt处理后的FASTQ
├── 3_aligned_Bowtie2/         # Step 3-9: 比对和过滤结果
│   ├── *.rmChrM.bam           # 去除线粒体后
│   ├── *.rmMulti.sorted.bam   # 过滤多重比对后
│   ├── *.rmBlacklist.bam      # 去除黑名单后（SE最终文件）
│   ├── *.Shifted.bam          # Read shifting后（PE最终文件）
│   └── alignmentSieve_filtering_stats.txt
├── 4_bw_Bowtie2/              # Step 10: BigWig文件
│   ├── Sample1.RPKM.bw
│   ├── Sample1.BPM.bw
│   └── ...
├── 5_multiQC/                 # Step 11: MultiQC报告
│   └── multiqc_report.html
└── sample_fastq_meta.txt      # 样本元数据文件
```

### 7.2 关键输出文件详解

#### 7.2.1 质量控制文件

**FastQC报告 (`1_initial_qc/`):**
- `*_fastqc.html`: 交互式质量报告
- `*_fastqc.zip`: 原始数据（可导入MultiQC）

**MultiQC报告 (`5_multiQC/multiqc_report.html`):**
- 汇总所有样本的QC指标
- 样本间比较
- 一键检查数据质量

#### 7.2.2 比对文件命名规则

文件后缀表示处理历史:

| 后缀 | 含义 | 对应步骤 |
|-----|------|---------|
| `.bam` | 原始比对文件 | Step 3 |
| `.rmChrM.bam` | 去除线粒体 | Step 4 |
| `.rmDup.bam` | 去除PCR重复 | Step 5 (可选) |
| `.rmMulti.sorted.bam` | 过滤多重比对 | Step 6 |
| `.rmBlacklist.bam` | 去除黑名单 | Step 7 (SE最终) |
| `.Shifted.bam` | Read shifting | Step 9 (PE最终) |

#### 7.2.3 统计文件

**比对统计 (`3_aligned_Bowtie2/*_stat.txt`):**
```
Sample: Sample1
Total reads: 50000000
Mapped reads: 45000000 (90.0%)
Mitochondrial reads: 5000000 (10.0%)
After mito filter: 40000000 (88.9%)
After MAPQ filter: 36000000 (90.0%)
Final reads: 35500000 (98.6%)
```

**Read Shifting统计 (`alignmentSieve_filtering_stats.txt`):**
```
Sample    Input_Reads    Output_Reads    Filtered_Reads    Filtered_Percent
Sample1   36000000       30500000        5500000           15.28%
Sample2   35500000       29000000        6500000           18.31%
```

#### 7.2.4 BigWig文件

**文件命名:**
- `SampleName.RPKM.bw`: RPKM归一化
- `SampleName.BPM.bw`: BPM归一化

**用途:**
- 在IGV、UCSC Genome Browser中可视化
- 计算信号强度
- 比较不同样本

**可视化建议:**
```bash
# IGV加载示例
igv
# File -> Load from File... -> 选择 SampleName.RPKM.bw
```

---

## 8. 常见问题解答

### 8.1 安装和环境问题

**Q1: 如何安装所有依赖工具?**

```bash
# 推荐使用conda创建独立环境
conda create -n atacseq \
    fastqc \
    cutadapt \
    bowtie2 \
    samtools \
    picard \
    bedtools \
    deeptools \
    multiqc \
    -c bioconda -c conda-forge

# 激活环境
conda activate atacseq
```

**Q2: 脚本报错"工具未找到"怎么办?**

```bash
# 检查工具是否安装
which fastqc cutadapt bowtie2 samtools picard bedtools bamCoverage multiqc

# 检查工具版本
fastqc --version
cutadapt --version
bowtie2 --version
samtools --version
multiqc --version
```

### 8.2 运行问题

**Q3: 内存不足怎么办?**

```bash
# 减少线程数（降低内存使用）
./ATACseq_modular.sh -p true -f /data/fastq -j 8

# 或者分批处理样本
```

**Q4: 分析速度很慢怎么办?**

```bash
# 增加线程数
./ATACseq_modular.sh -p true -f /data/fastq -j 48

# 检查是否在排序阶段卡住
# 这是正常现象，大样本排序需要时间
```

**Q5: 中途分析失败，如何从失败的步骤继续?**

目前脚本不支持断点续跑。建议：
1. 保留旧输出目录
2. 使用交互模式防止意外删除
3. 检查失败原因
4. 修复后重新运行

**Q6: 如何查看详细的调试信息?**

```bash
# 方法1: 使用--debug参数
./ATACseq_modular.sh -p true --debug

# 方法2: 设置LOG_LEVEL环境变量
LOG_LEVEL=0 ./ATACseq_modular.sh -p true
```

### 8.3 分析结果问题

**Q7: 为什么线粒体reads比例很高(>50%)?**

ATAC-seq中线粒体reads比例高是**正常现象**:
- 开放染色质包括线粒体DNA
- 通常在10-50%之间
- 超过50%可能提示核提取不纯
- 脚本会自动去除线粒体reads

**Q8: MAPQ过滤后剩余reads太少(<50%)怎么办?**

可能原因和解决方案:
1. **测序质量差**: 检查FastQC报告
2. **比对索引不匹配**: 确认参考基因组版本
3. **MAPQ阈值太严格**: 降低到10或15
4. **接头未去除**: 检查Cutadapt统计

**Q9: 为什么不去除PCR重复?**

见2.2节说明。简而言之:
- ATAC-seq的PCR重复可能反映真实信号
- Tn5转座酶有插入偏好性
- ENCODE和NIH推荐不去除
- 如需去除，使用`-r true`

**Q10: Read Shifting过滤了很多reads(>20%)正常吗?**

是的，这是正常现象:
- 双端测序需要配对正确
- Read Shifting会过滤不配对的reads
- 15-25%的过滤率是常见的
- 过高(>30%)可能提示文库质量问题

**Q11: 单端数据为什么跳过Read Shifting?**

因为:
- alignmentSieve工具仅支持双端数据
- 单端数据无法进行Tn5偏移校正
- 这是工具限制，不是数据问题
- 脚本会自动跳过并继续分析

**Q12: 如何解读Fragment size分布图?**

健康的ATAC-seq数据应显示:
- **<100bp**: 无核小体区域（NFR）峰值
- **~200bp**: 单个核小体
- **~400bp**: 双核小体
- **~600bp**: 三核小体
- 明显的周期性模式

如果看不到周期性:
- 可能是细胞核分离失败
- 或Tn5酶活性问题
- 或测序深度不足

### 8.4 输出文件问题

**Q13: MultiQC报告不包含某些模块?**

检查:
1. 对应步骤是否成功完成
2. 输出目录是否包含日志文件
3. MultiQC版本是否太旧

```bash
# 重新运行MultiQC
multiqc -f -o results/5_multiQC results/
```

**Q14: BigWig文件无法在IGV中显示?**

可能原因:
1. 文件路径包含特殊字符
2. 文件未完全生成
3. 基因组版本不匹配

解决方法:
```bash
# 检查文件完整性
ls -lh results/4_bw_Bowtie2/*.bw

# 使用bigWigSummary验证
bigWigInfo results/4_bw_Bowtie2/Sample1.RPKM.bw
```

**Q15: 如何统计最终用于分析的reads数?**

查看统计文件:
```bash
# 比对统计
cat results/3_aligned_Bowtie2/*_stat.txt

# Read Shifting统计（仅PE）
cat results/3_aligned_Bowtie2/alignmentSieve_filtering_stats.txt
```

---

## 9. 最佳实践

### 9.1 分析流程建议

#### 9.1.1 分析前准备

**1. 数据质量检查:**
```bash
# 在运行主流程前，先检查少量数据
./ATACseq_modular.sh -p true -f /data/fastq -t true
```

**2. 确认参考基因组:**
- 查阅文献确定基因组版本
- 下载对应的索引和注释文件
- 准备黑名单区域文件

**3. 检查数据结构:**
```bash
# 验证FASTQ目录结构
tree /data/fastq -L 2

# 检查文件完整性
zcat /data/fastq/Sample1/Sample1_R1_001.fastq.gz | head -n 4
```

#### 9.1.2 参数配置建议

**标准分析（推荐）:**
```bash
./ATACseq_modular.sh \
    -p true \
    -f /data/fastq \
    -q 20 \
    -j 24
```

**高质量数据（严格过滤）:**
```bash
./ATACseq_modular.sh \
    -p true \
    -f /data/fastq \
    -q 30 \
    -m 35 \
    -j 32
```

**探索性分析（宽松过滤）:**
```bash
./ATACseq_modular.sh \
    -p true \
    -f /data/fastq \
    -q 10 \
    -m 20 \
    -j 24
```

#### 9.1.3 批量分析建议

**项目管理:**
```bash
# 为每个项目创建独立目录
project/
├── scripts/
├── data/
│   └── fastq/
├── results/
└── logs/
```

**日志管理:**
```bash
# 保存所有运行日志
./ATACseq_modular.sh -p true -f /data/fastq 2>&1 | tee run_$(date +%Y%m%d).log
```

### 9.2 质量控制建议

#### 9.2.1 检查清单

**分析完成后，检查以下指标:**

| 指标 | 可接受范围 | 警告阈值 |
|-----|-----------|---------|
| 比对率 | >80% | <70% |
| 线粒体reads | <50% | >60% |
| MAPQ过滤保留率 | >70% | <50% |
| 最终reads数 | >20M | <10M |
| Fragment size周期性 | 明显 | 不清晰 |

#### 9.2.2 问题诊断流程

```
问题: 比对率低 (<70%)
  ├─ 检查FastQC: 接头污染?
  │   └─ 是 → 检查Cutadapt参数
  │   └─ 否 → 继续检查
  ├─ 检查物种: 索引匹配?
  │   └─ 否 → 使用正确索引
  │   └─ 是 → 继续检查
  ├─ 检查质量: 低质量reads?
  │   └─ 是 → 提高-m参数
  │   └─ 否 → 继续检查
  └─ 检查污染: 样本污染?
      └─ 是 → 考虑重新实验
```

### 9.3 结果解读建议

#### 9.3.1 MultiQC报告检查重点

**1. FastQC模块:**
- Per base sequence quality: 平均质量>30
- Adapter Content: 接头已去除
- Sequence Duplication Levels: 注意重复率

**2. Alignment模块:**
- Overall alignment rate: >80%
- Insert size distribution: 检查片段大小

**3. Samtools模块:**
- Mapping quality distribution: MAPQ≥20占多数

#### 9.3.2 结果验证

**与预期比较:**
1. 对照组vs实验组的peak数量
2. 已知标记基因的开放性
3. 与文献或公共数据比较

**下游分析准备:**
```bash
# 导出BED文件供peak calling使用
# 双端数据
bedtools bamtobed -i results/3_aligned_Bowtie2/Sample.Shifted.bam > Sample.bed

# 单端数据
bedtools bamtobed -i results/3_aligned_Bowtie2/Sample.rmBlacklist.bam > Sample.bed
```

### 9.4 数据管理建议

#### 9.4.1 存储策略

**保留文件:**
- ✅ 原始FASTQ文件
- ✅ 最终BAM文件（Shifted或rmBlacklist）
- ✅ BigWig文件
- ✅ 统计文件
- ✅ MultiQC报告
- ✅ 完整运行日志

**可删除文件:**
- ❌ 中间BAM文件（节省空间）
- ❌ 未压缩的临时FASTQ
- ❌ 索引文件（可重新生成）

**清理命令:**
```bash
# 删除中间文件（保留最终结果）
cd results/3_aligned_Bowtie2/
rm -f *.bam.bai
rm -f *.rmChrM.bam
rm -f *.rmMulti.sorted.bam
rm -f *.rmBlacklist.bam  # 如果有Shifted.bam

# 重新生成索引
samtools index *.Shifted.bam
```

#### 9.4.2 备份建议

**关键文件备份:**
```bash
# 创建备份目录
mkdir -p backup/$(date +%Y%m%d)

# 备份关键文件
cp -r results/3_aligned_Bowtie2/*.Shifted.bam backup/$(date +%Y%m%d)/
cp -r results/3_aligned_Bowtie2/*.Shifted.bam.bai backup/$(date +%Y%m%d)/
cp -r results/4_bw_Bowtie2 backup/$(date +%Y%m%d)/
cp -r results/5_multiQC backup/$(date +%Y%m%d)/
```

### 9.5 故障排除建议

#### 9.5.1 常见错误代码

| 退出码 | 含义 | 常见原因 |
|-------|------|---------|
| 1 | 一般错误 | 参数错误、文件不存在 |
| 123 |samtools/bamtools错误 | 文件格式问题、索引缺失 |
| 124 | 超时 | 运行时间过长（被timeout杀死） |

#### 9.5.2 获取帮助

**1. 查看日志:**
```bash
# 查看完整日志
tail -100 run_*.log

# 搜索错误信息
grep -i error run_*.log
```

**2. 检查工具版本:**
```bash
# 查看所有工具版本
fastqc --version
cutadapt --version
bowtie2 --version
samtools --version
picard --version
bedtools --version
bamCoverage --version
multiqc --version
```

**3. 验证数据完整性:**
```bash
# 检查FASTQ文件
zcat test.fastq.gz | wc -l  # 应该是4的倍数

# 检查BAM文件
samtools flagstat test.bam
samtools view -H test.bam
```

---

## 附录

### A. 参考资源

**ATAC-seq方法学:**
- Buenrostro JD, et al. Nat Methods. 2013
- Corces MR, et al. Nat Methods. 2017

**分析流程参考:**
- ENCODE ATAC-seq Pipeline
- ENCODE Consortium Nature. 2022

**工具文档:**
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [Cutadapt](https://cutadapt.readthedocs.io/)
- [Bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml)
- [deepTools](https://deeptools.readthedocs.io/)
- [MultiQC](https://multiqc.info/)

### B. 版本历史

| 版本 | 日期 | 主要更新 |
|-----|------|---------|
| 1.0 | 2025-05-08 | 初始版本，模块化重构 |
| 1.1 | 2025-05-08 | 添加交互模式 |
| 1.2 | 2025-05-08 | 单端数据支持优化 |
| 1.3 | 2025-05-08 | Read Shifting统计增强 |

### C. 联系方式

如有问题或建议，请联系:
- **脚本维护**: 实验室生物信息学团队
- **技术支持**: 创建Issue或Pull Request

---

**文档版本:** 1.0
**最后更新:** 2026-05-08
**适用于:** ATACseq_modular.sh v1.0+
