#!/bin/sh
# 运行一个脚本并把用时记到 tno2/notes/runtime.csv。用法: ./timed.sh starsub.py 59
cd "$(dirname "$0")"; L=../notes/runtime.csv; [ -f $L ] || echo "开始时间,命令,墙钟秒,退出码" > $L
A=$(date +%s); B=$(date "+%Y-%m-%d %H:%M:%S"); ../.venv/bin/python "$@"; R=$?
C=""; for x in "$@"; do C="$C $(basename -- "$x")"; done
echo "$B,${C# },$(( $(date +%s) - A )),$R" >> $L; exit $R
