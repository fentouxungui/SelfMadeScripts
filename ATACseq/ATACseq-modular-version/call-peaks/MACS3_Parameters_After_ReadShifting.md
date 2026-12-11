# MACS3 Peak Calling参数配置指南
## 考虑alignmentSieve Read Shifting的影响

---

## 核心问题

**关键问题:** 如果在`ATACseq_modular.sh`中已经使用`alignmentSieve`做了Read Shifting，MACS3的`--shift`参数应该如何设置？

**简短答案:** 需要调整！使用`--shift 0`或不使用`--shift`参数，否则会导致**双重校正**。

---

## 详细解释

### 1. 两种Read Shifting的对比

#### 1.1 alignmentSieve（在ATACseq_modular.sh中执行）

**位置:** ATACseq_modular.sh Step 9

```bash
alignmentSieve \
    -b Sample.rmBlacklist.bam \
    -o Sample.Shifted.bam \
    --ATACshift \
    --numberOfProcessor 24
```

**做了什么:**
- ✅ 对BAM文件进行**物理修改**
- ✅ +链reads向右移4bp
- ✅ -链reads向左移5bp
- ✅ **生成新的BAM文件**（`Sample.Shifted.bam`）
- ✅ 这是精细的、逐read的校正

#### 1.2 MACS3的--shift参数

**位置:** MACS3 peak calling

```bash
macs3 callpeak \
    -t Sample.bam \
    --shift -100 \
    --extsize 200 \
    ...
```

**做了什么:**
- ✅ 在peak calling算法中进行**数学偏移**
- ✅ 所有reads统一向左移100bp
- ✅ 不修改BAM文件本身
- ✅ 这是简化的、全局的偏移

### 2. 问题：双重校正

#### 错误示例（❌ 不要这样做！）

```bash
# 错误：使用alignmentSieve的Shifted BAM，但MACS3仍使用--shift -100
macs3 callpeak \
    -t Sample.Shifted.bam \
    --shift -100 \
    --extsize 200 \
    ...
```

**问题分析:**
1. `alignmentSieve`已经将reads校正到正确位置（+4/-5bp）
2. MACS3的`--shift -100`又将这些reads向左移100bp
3. **结果:** Reads被移动了约-100bp的位置（相对于原始位置）
4. **后果:** Peak位置不准确，可能错过真正的开放区域

**示意图:**
```
原始Tn5切割位点:
  正链:  ----|-->     (切割点)
  负链:  <--|----     (切割点)

alignmentSieve校正后（正确）:
  正链:  ---->  |     (右移4bp)
  负链:  |  <----     (左移5bp)

MACS3再使用--shift -100（错误！）:
  正链:  |  ---->     (又左移了100bp)
  负链:  <----  |     (又左移了100bp)

结果: Peak中心偏离正确位置！
```

---

## 正确的参数配置

### 方案1: Shifted BAM + shift 0（推荐⭐）

**适用:** 使用`ATACseq_modular.sh`输出的`*.Shifted.bam`

```bash
macs3 callpeak \
    -t Sample.Shifted.bam \
    -f BAM \
    -g dm \
    -n Sample \
    --keep-dup all \
    --nomodel \
    --shift 0 \              # ⭐ 关键：使用0
    --extsize 200 \
    --qvalue 0.05 \
    --call-summits
```

**优点:**
- ✅ 利用了alignmentSieve的精细校正
- ✅ 避免双重校正
- ✅ Peak位置最准确

**参数说明:**
- `--shift 0`: 因为BAM已经shifted，MACS3不再进行shift
- `--extsize 200`: 仍需要，设置peak预期宽度
- `--nomodel`: 不使用MACS的模型构建

### 方案2: 未Shifted BAM + shift -100（回退方案）

**适用:** 使用`*.rmBlacklist.bam`（单端或跳过了Step 9）

```bash
macs3 callpeak \
    -t Sample.rmBlacklist.bam \
    -f BAM \
    -g dm \
    -n Sample \
    --keep-dup all \
    --nomodel \
    --shift -100 \            # 使用传统的-100
    --extsize 200 \
    --qvalue 0.05 \
    --call-summits
```

**优点:**
- ✅ 传统的ATAC-seq分析方法
- ✅ 不依赖alignmentSieve

**缺点:**
- ❌ 没有利用精细的read shifting
- ❌ 简化的-100 shift不如alignmentSieve准确

### 方案3: 不使用--shift参数（让MACS3决定）

```bash
macs3 callpeak \
    -t Sample.Shifted.bam \
    -f BAM \
    -g dm \
    -n Sample \
    --keep-dup all \
    --extsize 200 \            # 保留extsize
    --qvalue 0.05 \
    --call-summits
```

**说明:**
- 不使用`--nomodel`和`--shift`
- MACS3会尝试自动检测（但不保证准确）
- 结果可能不一致

---

## 快速参考表

| BAM文件类型 | alignmentSieve | MACS3 --shift | MACS3 --nomodel | 推荐度 |
|------------|---------------|---------------|-----------------|--------|
| `*.Shifted.bam` | ✅ 已执行 | `--shift 0` | ✅ 使用 | ⭐⭐⭐ 强烈推荐 |
| `*.Shifted.bam` | ✅ 已执行 | 不使用 | 不使用 | ⭐⭐ 可行 |
| `*.rmBlacklist.bam` | ❌ 未执行 | `--shift -100` | ✅ 使用 | ⭐⭐ 回退方案 |
| `*.rmBlacklist.bam` | ❌ 未执行 | 不使用 | 不使用 | ⭐ 不推荐 |

---

## 实际使用建议

### 对于ATACseq_modular.sh的输出

#### 双端测序数据（PE）

```bash
# ✅ 正确：使用Shifted BAM
macs3 callpeak \
    -t results/3_aligned_Bowtie2/EE-rep2.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.Shifted.bam \
    -f BAM \
    -g dm \
    -n EE_rep2 \
    --keep-dup all \
    --nomodel \
    --shift 0 \
    --extsize 200 \
    --qvalue 0.05 \
    --call-summits
```

#### 单端测序数据（SE）

```bash
# ✅ 正确：使用rmBlacklist BAM（未Shifted）
macs3 callpeak \
    -t results/3_aligned_Bowtie2/EE-rep2.rmChrM.rmDup.rmMulti.sorted.rmBlacklist.bam \
    -f BAM \
    -g dm \
    -n EE_rep2 \
    --keep-dup all \
    --nomodel \
    --shift -100 \
    --extsize 200 \
    --qvalue 0.05 \
    --call-summits
```

### 使用自动检测脚本

最简单的方法是使用我提供的自动检测脚本：

```bash
# 脚本会自动检测BAM类型并设置正确的参数
chmod +x callpeaks_post_readshift.sh

# 双端数据
./callpeaks_post_readshift.sh \
    EE_rep2 \
    results/3_aligned_Bowtie2/EE-rep2.Shifted.bam \
    dm

# 单端数据
./callpeaks_post_readshift.sh \
    Sample1 \
    results/3_aligned_Bowtie2/Sample1.rmBlacklist.bam \
    mm
```

**脚本特点:**
- ✅ 自动检测BAM是否Shifted
- ✅ 自动设置正确的MACS3参数
- ✅ 完整的质量控制
- ✅ 生成统计报告和可视化

---

## 参数对比总结

### 关键差异

| 参数 | 使用Shifted BAM | 使用未Shifted BAM |
|-----|----------------|-------------------|
| 输入BAM | `*.Shifted.bam` | `*.rmBlacklist.bam` |
| `--shift` | `0` | `-100` |
| `--nomodel` | 使用 | 使用 |
| `--extsize` | `200` | `200` |
| 校正精度 | 精细（±4/5bp） | 粗略（-100bp） |
| Peak准确性 | ⭐⭐⭐⭐⭐ | ⭐⭐⭐ |

### extsize参数的影响

**`--extsize`设置的目的:**
- 设置fragment/dNPS的预期大小
- 影响peak的宽度和检测灵敏度
- **与--shift无关，无论BAM是否Shifted都需要设置**

**推荐值:**
- `150`: 适合fragment size较小的情况
- `200`: **标准值**，适用于大多数ATAC-seq
- `250`: 适合fragment size较大的情况

**验证方法:**
```bash
# 查看fragment size分布
bamPEFragmentSize \
    -b Sample.Shifted.bam \
    --histogram fragment_size.png

# 根据主要分布调整extsize
# <100bp为主: extsize 150
# ~200bp为主: extsize 200 (推荐)
# >300bp为主: extsize 250-300
```

---

## 常见问题

### Q1: 为什么alignmentSieve的shift和MACS3的shift会冲突？

**A:** 因为它们都在做"read shifting"，但方式和精度不同：
- **alignmentSieve**: 精细的、逐read的校正（+4/-5bp）
- **MACS3 --shift**: 全局的、简化的偏移（-100bp）

如果都使用，相当于把reads移动了两次，导致位置错误。

### Q2: 我可以不使用alignmentSieve吗？

**A:** 可以，但不推荐。alignmentSieve的优势：
- ✅ 精确的Tn5位点校正
- ✅ 生成过滤统计
- ✅ 适用于下游分析

如果跳过，可以使用传统方法：
```bash
# 使用rmBlacklist BAM + MACS3 shift
macs3 callpeak -t Sample.rmBlacklist.bam --shift -100 ...
```

### Q3: 如何验证我的peak calling是否正确？

**A:** 检查以下几点：

1. **Peak数量**
   ```bash
   wc -l Sample_peaks.narrowPeak
   # 果蝇: 5,000-50,000
   # 人类: 20,000-100,000
   ```

2. **Peak宽度**
   ```bash
   awk '{print $3-$2}' Sample_peaks.narrowPeak | sort -n | \
       awk '{sum+=$1; count++} END {print "平均:", sum/count}'
   # 应该在200-400bp之间
   ```

3. **TSS富集**
   ```r
   # 使用ChIPseeker检查TSS富集
   library(ChIPseeker)
   peak <- readPeakFile("Sample_peaks.narrowPeak")
   peak_anno <- annotatePeak(peak, tssRegion=c(-3000, 3000))
   plotDistToTSS(peak_anno)
   # 应该看到明显的TSS富集
   ```

### Q4: 如果我使用了错误的参数会怎样？

**A:** 可能出现以下情况：

| 错误配置 | 症状 | 后果 |
|---------|------|------|
| Shifted BAM + `--shift -100` | Peak位置偏移，TSS富集减弱 | Peak不准确 |
| 任何BAM + `--extsize 50` | Peak太窄，数量过多 | 假阳性增加 |
| 任何BAM + `--extsize 500` | Peak太宽，数量过少 | 假阴性增加 |

### Q5: 我需要重新运行ATACseq_modular.sh吗？

**A:** 不需要！如果已经运行过`ATACseq_modular.sh`：

```bash
# 双端数据：直接使用输出的Shifted BAM
macs3 callpeak \
    -t results/3_aligned_Bowtie2/Sample.Shifted.bam \
    --shift 0 \
    --extsize 200 \
    ...

# 单端数据：使用rmBlacklist BAM
macs3 callpeak \
    -t results/3_aligned_Bowtie2/Sample.rmBlacklist.bam \
    --shift -100 \
    --extsize 200 \
    ...
```

---

## 总结与建议

### 最佳实践（推荐流程）

```bash
# 1. 运行ATACseq_modular.sh（已包含Read Shifting）
./ATACseq_modular.sh -p true -f /data/fastq -j 24

# 2. 使用自动检测脚本进行Peak Calling
chmod +x callpeaks_post_readshift.sh

# 双端数据
./callpeaks_post_readshift.sh \
    Sample_name \
    results/3_aligned_Bowtie2/Sample.Shifted.bam \
    dm

# 3. 查看结果
cat peak_results/Sample_name/peak_calling_summary.txt
```

### 关键要点

1. ✅ **alignmentSieve和MACS3的shift会冲突**
2. ✅ **Shifted BAM: 使用`--shift 0`**
3. ✅ **未Shifted BAM: 使用`--shift -100`**
4. ✅ **`--extsize`始终需要，与BAM类型无关**
5. ✅ **推荐使用自动检测脚本**

### 参数速查表

```bash
# Shifted BAM（ATACseq_modular.sh输出）
--shift 0 --nomodel --extsize 200

# 未Shifted BAM（单端或跳过Step 9）
--shift -100 --nomodel --extsize 200

# 让MACS3决定（不推荐）
# 不使用--shift和--nomodel
```

---

**文档版本:** 1.0
**最后更新:** 2026-05-08
**适用于:** MACS3 ≥ 2.2.0, ATACseq_modular.sh ≥ 1.3
