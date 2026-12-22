#!/bin/sh
# 启动 L3 盲搜：全新会话，断网，读不到这个 repo，不带记忆和 CLAUDE.md。时限由 ALARM（秒，默认 12 小时）决定。
# 用法: ./run_blind_l3.sh 运行名 [模型名] [提示词]。隔离设置用 tno2/src/blind_settings.json（断网）。干净文件夹里的材料要先放好。
# 上限 100 美元（按 API 价折算）。过程和费用存 tno2-extended/data/blind/运行名/。
N=${1:?要给运行名}; M=${2:-claude-opus-5-5}; P=${3:-Read TASK.md, then complete the task in it.}
S="$(cd "$(dirname "$0")" && pwd)"; L="$S/../data/blind/$N"; mkdir -p "$L"; [ -e "$L/session.jsonl" ] && { echo "$N 已经跑过"; exit 1; }
cd "$HOME/Projects/tno2-blind" || exit 1
date "+开始 %Y-%m-%d %H:%M:%S $M" >> "$L/run.log"
perl -e "alarm ${ALARM:-43200}; exec @ARGV" caffeinate -i -s claude -p "$P" --model "$M" --safe-mode --strict-mcp-config --settings "$S/../../tno2/src/${SETTINGS:-blind_settings.json}" --tools "Bash,Read,Edit,Write,Glob,Grep" --permission-mode acceptEdits --max-budget-usd 100 --output-format stream-json --verbose < /dev/null > "$L/session.jsonl" 2> "$L/session.err"
R=$?; echo "结束 $(date "+%Y-%m-%d %H:%M:%S") 退出码 $R" >> "$L/run.log"; cat "$L/run.log"
