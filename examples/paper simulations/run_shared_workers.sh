#!/bin/bash
# Usage: run_shared_workers.sh <tasks.rds> <output folder> <asc|desc> <workers> <seconds between starts> [owners W]
here="$(cd "$(dirname "$0")" && pwd)"; logs="$2/logs"; mkdir -p "$2" "$logs"
for i in $(seq 1 "$4"); do
  nohup Rscript "$here/run_tasks_shared.R" "$1" "$2" "$3" "${6:-0}" "$logs/shared_$(date +%s)_$i.log" > /dev/null 2>&1 &
  [ "$i" -lt "$4" ] && sleep "$5"
done
echo "started $4 shared workers ($3)"
