# run

## 多样本循环运行

```
# 确保在正确的 conda 环境中
conda activate /home/xilab/software/miniconda-envs/bioinfo

# 赋予执行权限
chmod +x run_simpleaf_batch.sh

# 后台运行并将日志输出
nohup ./run_simpleaf_batch.sh > simpleaf_batch.log 2>&1 &

# 实时查看运行进度
tail -f simpleaf_batch.log

```

