#!/bin/sh
# 等 make_blind.py 做完，九个数据文件齐了才启动盲搜
cd "$(dirname "$0")"; D="$HOME/Projects/tno2-blind/data"
while pgrep -f "make_blind.py /" >/dev/null; do sleep 5; done
[ "$(ls $D/*.npz $D/*_wcs.fits $D/*_gaia.fits | wc -l)" -eq 9 ] || { echo "数据不齐，没有启动"; ls -la $D; tail -5 ../data/blind.log; exit 1; }
./run_blind.sh claude-opus-5-5; tail -2 ../data/blind/run.log
