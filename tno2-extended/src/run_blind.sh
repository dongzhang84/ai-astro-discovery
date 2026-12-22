#!/bin/sh
# 启动 L1 盲搜：全新会话，断网，读不到这个 repo，不带记忆和 CLAUDE.md。
# 用法: ./run_blind.sh 运行名 [模型名] [提示词]。环境变量 SETTINGS 可换隔离设置（查 PS1 时用 blind_settings_ps1.json，只放行两个网站）。干净文件夹里的材料要先放好。
# 上限 6 小时、100 美元（按 API 价折算）。过程和费用存 tno2/data/blind/运行名/。
N=${1:?要给运行名}; M=${2:-claude-opus-5-5}; P=${3:-先读 TASK.md，然后完成里面的任务。}
S="$(cd "$(dirname "$0")" && pwd)"; L="$S/../data/blind/$N"; mkdir -p "$L"; [ -e "$L/session.jsonl" ] && { echo "$N 已经跑过"; exit 1; }
cd "$HOME/Projects/tno2-blind" || exit 1
date "+开始 %Y-%m-%d %H:%M:%S $M" >> "$L/run.log"
perl -e 'alarm 21600; exec @ARGV' caffeinate -i -s claude -p "$P" --model "$M" --safe-mode --strict-mcp-config --settings "$S/${SETTINGS:-blind_settings.json}" --tools "Bash,Read,Edit,Write,Glob,Grep" --permission-mode acceptEdits --max-budget-usd 100 --output-format stream-json --verbose < /dev/null > "$L/session.jsonl" 2> "$L/session.err"
R=$?; echo "结束 $(date "+%Y-%m-%d %H:%M:%S") 退出码 $R" >> "$L/run.log"; cat "$L/run.log"
