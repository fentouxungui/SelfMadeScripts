#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# zhangyongchao@nibs.ac.cn (Converted to Python)
# NIBS
# arrange the fastq database: 
# 1. renaming the fastq files to a unified format;
# 2. generate the md5sum file for each directory containing the fastq files.

import os
import sys
import re
import argparse
from pathlib import Path

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="整理 FASTQ 数据库：重命名非标准命名的 fastq 文件。",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("-p", "--path", action="store", default="./", type=str,
                        help="请输入您要整理的数据目录！")
    parser.add_argument("-e", "--escaped-dirs", action="store", default="scRNAseq,SpatialRNAseq", type=str,
                        help="需要跳过的子数据目录，此路径下的 fastq 文件名将不会被修改！[默认: scRNAseq,SpatialRNAseq]\n"
                             "标准目录格式为：/data1/data_backup/CheMinhua/RNAseq/2023.08.07_RNAseq_PE_Fly-Gut-esg-Brat-IR-And-OE/BratIR-Rep1/\n")
    parser.add_argument("-r", "--run", action="store_true", default=False,
                        help="执行重命名")
    parser.add_argument("-v", "--verbose", action="store_true", default=False,
                        help="输出更多信息 [默认不输出]")
    return parser.parse_args()

def trans_name(filename, standard_pattern):
    # 1. fq.gz to fastq.gz
    tmp = re.sub(r'fq\.gz$', 'fastq.gz', filename)
    # 2. .clean.fastq.gz to .fastq.gz
    tmp = re.sub(r'\.clean\.fastq\.gz$', '.fastq.gz', tmp)
    
    if re.match(standard_pattern, tmp):
        return tmp

    # 3. [._]1[._]fastq.gz to _R1.fastq.gz
    tmp = re.sub(r'[\._]([12])[\._]fastq\.gz$', r'_R\1.fastq.gz', tmp)
    if re.match(standard_pattern, tmp): return tmp

    # 4. [_.]R1[_.]fastq.gz to _R1_001.fastq.gz
    tmp = re.sub(r'[\._](I1|I2|R1|R2)[\._]fastq\.gz$', r'_\1_001.fastq.gz', tmp)
    if re.match(standard_pattern, tmp): return tmp

    # 5. _L001_R1_001.fastq.gz to _S1_L001_R1_001.fastq.gz
    tmp = re.sub(r'_(L00[1-8])_(I1|I2|R1|R2)_(00[1-8])\.fastq\.gz$', r'_S1_\1_\2_\3.fastq.gz', tmp)
    if re.match(standard_pattern, tmp): return tmp

    # 6. _S1_R1_001.fastq.gz to _S1_L001_R1_001.fastq.gz (注意原R代码这里多了一个方括号且格式略有瑕疵，这里修复为标准正则)
    tmp = re.sub(r'_(S[1-9]\d*)_(I1|I2|R1|R2)_(00[1-8])\.fastq\.gz$', r'_\1_L001_\2_\3.fastq.gz', tmp)
    if re.match(standard_pattern, tmp): return tmp

    # 7. _R1_001.fastq.gz to _S1_L001_R1_001.fastq.gz
    tmp = re.sub(r'_(I1|I2|R1|R2)_(00[1-8])\.fastq\.gz$', r'_S1_L001_\1_\2.fastq.gz', tmp)
    if re.match(standard_pattern, tmp): return tmp

    # 8. .fastq.gz to _S1_L001_R1_001.fastq.gz
    tmp = re.sub(r'\.fastq\.gz$', '_S1_L001_R1_001.fastq.gz', tmp)
    
    if re.match(standard_pattern, tmp):
        return tmp
    else:
        return ""

def main():
    opt = parse_arguments()
    
    # 检查工作路径
    if opt.path == "./":
        print("检测消息：工作路径为默认路径，即当前目录!", file=sys.stderr)
    else:
        print(f"注意：工作路径为 {opt.path} !", file=sys.stderr)
        if not os.path.isdir(opt.path):
            print("检测消息：工作路径不存在!", file=sys.stderr)

    # 递归查找所有 fastq 文件
    base_path = Path(opt.path)
    fastq_files = []
    # 匹配 *.fq.gz 和 *.fastq.gz
    for p in base_path.rglob('*'):
        if p.is_file() and (p.name.endswith('.fq.gz') or p.name.endswith('.fastq.gz')):
            fastq_files.append(p)

    if not fastq_files:
        sys.exit("检测消息：错误！未发现以 fq.gz 或 fastq.gz 结尾的文件！")

    print(f"检测消息：共发现 {len(fastq_files)} 个样本以 fq.gz 或 fastq.gz 结尾！", file=sys.stderr)

    # 标准格式正则表达式
    format_standard = r"^.*_S\d+_L00[1-8]_(I1|I2|R1|R2)_00[1-8]\.fastq\.gz$"

    # 排除指定的目录
    escaped_dirs = [d.strip() for d in opt.escaped_dirs.split(',')]
    
    filtered_files = []
    escaped_count = 0
    unique_escaped_dirs = set()

    for f_path in fastq_files:
        # 获取祖父目录的名称，对应 R 中的 dirname(dirname(res$path))
        # 例如: path/to/scRNAseq/sample_dir/file.fq.gz -> 祖父目录是 scRNAseq
        try:
            grandfather_dir = f_path.parent.parent.name
        except IndexError:
            grandfather_dir = ""

        if grandfather_dir in escaped_dirs:
            escaped_count += 1
            unique_escaped_dirs.add(str(base_path / grandfather_dir))
        else:
            filtered_files.append(f_path)

    for ed in unique_escaped_dirs:
        print(f"检测消息：被跳过的目录 {ed}", file=sys.stderr)
    
    if escaped_count > 0:
        print(f"检测消息：总共 {escaped_count} 个 fastq 文件被跳过！", file=sys.stderr)
        print(f"检测消息：最终 {len(filtered_files)} 个样本用于本次分析！", file=sys.stderr)

    # 判定是否为标准格式并尝试解析
    non_standard_files = []
    solved_files = []  # 存储 (旧路径, 旧文件名, 新文件名)
    unsolved_files = [] # 存储 无法解析的文件名

    for f_path in filtered_files:
        filename = f_path.name
        is_standard = bool(re.match(format_standard, filename))
        
        if not is_standard:
            non_standard_files.append(f_path)
            new_name = trans_name(filename, format_standard)
            if new_name:
                solved_files.append((f_path, filename, new_name))
            else:
                unsolved_files.append(filename)

    print(f"检测消息：共发现 {len(non_standard_files)} 个非标准格式的 fastq 样本名！", file=sys.stderr)

    if opt.verbose:
        for f_path in non_standard_files:
            print(f">>> {f_path}", file=sys.stderr)

    if len(non_standard_files) == 0:
        sys.exit("检测消息：所有文件均为标准格式！")

    print(f"检测消息：可以被解析的文件名有 {len(solved_files)} 个！", file=sys.stderr)
    print("检测消息：请手动检查以下重命名是否正确！\n", file=sys.stderr)
    for _, old_n, new_n in solved_files:
        print(f"{old_n} >>>\n{new_n}\n", file=sys.stderr)

    print(f"检测消息：不可以被解析的文件名有 {len(unsolved_files)} 个！", file=sys.stderr)
    if unsolved_files:
        print(unsolved_files, file=sys.stderr)

    # 执行重命名
    if opt.run:
        rename_count = 0
        for old_path, _, new_n in solved_files:
            new_path = old_path.with_name(new_n)
            try:
                old_path.rename(new_path)
                rename_count += 1
            except Exception as e:
                print(f"重命名失败: {old_path} -> {new_path}, 错误: {e}", file=sys.stderr)
        print(f"执行消息：共计 {rename_count} 个文件名被修改！")

    print("代码运行完毕！")

if __name__ == "__main__":
    main()
