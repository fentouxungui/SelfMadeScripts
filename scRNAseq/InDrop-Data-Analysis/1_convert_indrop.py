import sys
import gzip

# 处理 fastq 或 fastq.gz
def process_fastq(input_file):
    with gzip.open(input_file, 'rt') if input_file.endswith('.gz') else open(input_file, 'r') as f:
        # 创建两个输出文件
        out1 = open('pseudo_R1.fastq', 'w')
        out2 = open('pseudo_R2.fastq', 'w')
        
        while True:
            line1 = f.readline() # ID
            line2 = f.readline() # Seq
            line3 = f.readline() # +
            line4 = f.readline() # Qual
            if not line1: break
            
            # 从 ID 中提取信息: CELL_TCATTTCA-GTATGAGT:UMI_AGACAA
            # 目标结构: CB = TCATTTCA + GTATGAGT (16bp), UMI = AGACAA (6bp)
            header = line1.strip()
            parts = header.split(':')
            cb = parts[7].replace('CELL_', '').replace('-', '')
            umi = parts[8].replace('UMI_', '')
            
            # 写入 R1 (CB + UMI)
            out1.write(f"{header}\n{cb}{umi}\n+\n{'I' * len(cb+umi)}\n")
            
            # 写入 R2 (cDNA 序列)
            out2.write(f"{header}\n{line2.strip()}\n+\n{line4.strip()}\n")
            
        out1.close()
        out2.close()

process_fastq(sys.argv[1])
