#!/bin/bash
# Usage: run_workers.sh <tasks.rds> <output folder> <number of workers> [log folder]
# Starts the workers in the background; each skips tasks whose result file exists.
here="$(cd "$(dirname "$0")" && pwd)"; logs="${4:-$2/logs}"; mkdir -p "$2" "$logs"
for i in $(seq 0 $(($3 - 1))); do nohup Rscript "$here/run_tasks.R" "$1" "$2" "$i" "$3" > "$logs/worker_$i.log" 2>&1 & done
echo "started $3 workers"
