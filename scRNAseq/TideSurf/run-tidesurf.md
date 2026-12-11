# run tidesurf

## 多样本循环运行

```
# 确保在正确的 conda 环境中
conda activate bioinfo

# 赋予执行权限
chmod +x run_tidesurf_batch.sh

# 后台运行并将日志输出到 tidesurf_batch.log
nohup ./run_tidesurf_batch.sh > tidesurf_batch.log 2>&1 &

# 实时查看运行进度
tail -f tidesurf_batch.log

```

## 批量运行脚本

```
conda activate bioinfo
chmod +x run_tidesurf_parallel.sh
nohup ./run_tidesurf_parallel.sh > main_parallel.log 2>&1 &
```



输入文件是cellranger outputs

平均每个样本要跑4小时，可能更长时间~
