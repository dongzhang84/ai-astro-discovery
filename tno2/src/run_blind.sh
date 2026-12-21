#!/bin/sh
# 启动 L1 盲搜：全新会话，断网，读不到这个 repo，不带记忆和 CLAUDE.md。用法: ./run_blind.sh 模型名
# 上限 6 小时、100 美元（按 API 价折算）。过程和费用存 tno2/data/blind/。
M=${1:-claude-opus-5-5}; S="$(cd "$(dirname "$0")" && pwd)"; L="$S/../data/blind"; cd "$HOME/Projects/tno2-blind" || exit 1
date "+开始 %Y-%m-%d %H:%M:%S $M" >> "$L/run.log"
perl -e 'alarm 21600; exec @ARGV' caffeinate -i claude -p "先读 TASK.md 和 METHOD.md，然后完成 TASK.md 里的任务。" --model "$M" --safe-mode --strict-mcp-config --settings "$S/blind_settings.json" --tools "Bash,Read,Edit,Write,Glob,Grep" --permission-mode acceptEdits --max-budget-usd 100 --output-format stream-json --verbose < /dev/null > "$L/session.jsonl" 2> "$L/session.err"
R=$?; echo "结束 $(date "+%Y-%m-%d %H:%M:%S") 退出码 $R" >> "$L/run.log"
