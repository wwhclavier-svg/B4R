#!/bin/bash
# launch a wolframscript job detached; usage: run_job.sh <script.wl> <logname>
set -u
cd /root/sr212boot
SCRIPT="$1"
LOG="$2"
setsid nohup wolframscript -script "$SCRIPT" > "$LOG" 2>&1 < /dev/null &
PID=$!
echo "launched PID=$PID script=$SCRIPT log=$LOG"
